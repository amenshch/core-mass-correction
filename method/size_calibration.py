#!/usr/bin/env python3
"""
size_calibration.py -- calibration of the half-mass diameters of cores measured
by getsf in Herschel images, from radiative transfer models of Bonnor-Ebert
spheres.

Purpose
-------
D is the diameter of the circle on the sky that contains half of the core mass.
It is defined for the true, unconvolved surface density of the core without its
background.  The diameter of the sphere that contains half of the mass is
d = 1.34 D, within 5% for all models.

Method
------
1. The emission of every model core (without its envelope) at 160, 250, and
   350 um is computed from its density profile and from the temperatures of the
   relation T(Sigma_A) for the radiation field G0 (laws_refit.txt), and
   convolved with the beams.
2. The quantities that getsf measures are determined on these profiles: the
   half-maximum width, the peak, the total flux in the footprint, and the
   footprint radius.  The background is the intensity at the footprint edge.
3. The errors of getsf (measured / true quantity) are taken from cores injected
   into the simulated star-forming region (ERROR_RUNS) and applied to the
   models.  Each model receives the errors and the relative footprint sizes of
   three injected cores, chosen at random.
4. ln D is fitted as a smooth function of the logarithms of these quantities by
   Gaussian process regression, separately for the bands 250+350 um and
   160+250+350 um.
The result is written into one file, which core_sizes.py applies to catalogs.

Selection of sources
--------------------
In every band used, a source must satisfy all selection criteria recommended in
the header of the getsf catalogs: |GOODM| > 1, |SIGNM| > 1, FXP_BST / FXP_ERR > 2,
FXT_BST / FXT_ERR > 2, AFWHM / BFWHM < 2, and FOOA / AFWHM > 1.15.  The catalogs
contain also the measurements of sources that are not detected in a band; they
are unreliable and not used.

Assumptions
-----------
- The density ratios of the cores (center to edge) are below --max-ratio (50).
  D of more concentrated cores is underestimated by a factor of about 2 with
  any method, because getsf measures only their central peaks.
- The background intensities are not used: in observed clouds they contain
  material that the models do not have.
- The angular sizes of the models are computed for --distance.

Usage
-----
    python3 size_calibration.py --g0 33 --out ../data/grid/size_calibration_g33.npz
    python3 size_calibration.py --test
The second command only tests the method on the injection runs, each one with
the errors of the other runs and without its own models in the calibration.
It uses the temperatures of the radiative transfer models (G0 = 10).
"""
import argparse
import gzip
import os
import sys

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import i0e

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(REPO, 'hicorrect')]
import hicorrect                                    # noqa: E402
from getsf_columns import GetsfTable                # noqa: E402

GRID_TABLE = REPO + '/data/grid/bes_grid_final3.txt'
PROFILES = REPO + '/data/grid/profiles_final3_260908.txt.gz'
LAWS = REPO + '/latex/hicorrect/laws_refit.txt'
INJ = REPO + '/data/injections/'
ERROR_RUNS = [      # truth table, catalog folder: cores injected into the simulated region
    (INJ + '261130_simsky_s3001_a2/simsky6.inj_s3001_truth.txt', INJ + '261130_simsky_s3001_a2/getsf_hicorrected'),
    (INJ + '261227_simsky_s3002_small/simsky6.small_s3002_truth.txt', INJ + '261227_simsky_s3002_small/getsf_hicorrected')]
TEST_RUNS = [       # cores injected into the observed Aquila sub-field, used only for tests
    (INJ + '261128_hires_s2030/getsf_hicorrected/inj_cmf1.00_n600_s2030_truth.txt', INJ + '261128_hires_s2030/getsf_hicorrected')]

BANDS = (160, 250, 350)
BEAM = {160: 13.5, 250: 18.2, 350: 24.9}            # half-maximum widths (arcsec)
SUFFIX = ('02', '04', '05')                         # numbers of these bands in the getsf catalogs
NQ = 4                                              # width, peak, total flux, footprint radius
SETS = {'250+350': tuple(range(NQ, 3 * NQ)), '160+250+350': tuple(range(3 * NQ))}
NX = 260                                            # points of the convolved profiles
FOOT_LEVEL = 0.01                                   # model footprint: core intensity at 1% of its peak
MATCH_PIX = 5.0                                     # largest distance of a source from an injected core
MIN_SNR = 2.0                                       # S/N of peak and total flux of a measurable source
MAX_ELONGATION = 2.0                                # largest AFWHM / BFWHM of a measurable source
MIN_FOOTPRINT = 1.15                                # smallest FOOA / AFWHM of a measurable source
WIDTH_RANGE = (13.8, 84.0)                          # convolved widths (13.5") of the models used (arcsec)
MIN_CONTRAST = 0.3                                  # peak surface density of the core / envelope
AU_CM = 1.495978707e13
MODEL_DISTANCE = 260.0                              # pc, of the radii (arcsec) in the file PROFILES
ARCSEC = np.pi / 648000.0


# ------------------------------------------------------------------- models
def read_grid(path):
    """Outer radii (AU) and center-to-edge density ratios of the models, by (i, j, k)."""
    names, out = None, {}
    for line in open(path):
        f = line.split()
        if f[:1] == ['ID']:
            names = f
        elif f and f[0].isdigit():
            v = dict(zip(names, f))
            out[int(v['i']), int(v['j']), int(v['k'])] = (float(v['R_out_AU']), float(v['contr_rho']))
    return out


def read_profiles(path):
    """Shells of all models: radius (AU), relative width, density (cm^-3), temperature (K)."""
    prof, key = {}, None
    for line in gzip.open(path, 'rt'):
        if line.startswith('### NODE'):
            f = dict(x.split('=') for x in line.split()[2:] if '=' in x)
            key = (int(f['i']), int(f['j']), int(f['k']))
            prof[key] = []
        elif key and line.strip() and line[0] not in '#!':
            f = line.split()
            prof[key].append([float(f[c]) for c in (5, 2, 7, 11)])
    return {k: np.array(v) * [MODEL_DISTANCE, 1, 1, 1] for k, v in prof.items() if v}      # arcsec -> AU


def relation(g0):
    """Parameters T_min, T_0, Sigma_star, gamma of the relation T(Sigma_A), interpolated in log G0."""
    rows = np.array([[float(v) for v in line.split()] for line in open(LAWS) if line.strip() and line[0] != '#'])
    if not rows[0, 0] <= g0 <= rows[-1, 0]:
        raise SystemExit('G0 must be between %g and %g' % (rows[0, 0], rows[-1, 0]))
    x = np.log(rows[:, 0])
    return [np.exp(np.interp(np.log(g0), x, np.log(rows[:, c]))) for c in (1, 2, 3, 4)]


def attenuating_column(edges, density, scale):
    """Effective attenuating surface density (cm^-2) at the shell centers; scale: cm per unit of the edges."""
    mu = (np.arange(48) + 0.5) / 48
    radius = 0.5 * (edges[1:] + edges[:-1])
    out = np.empty(len(radius))
    for i, r in enumerate(radius):
        b, z = r * np.sqrt(1 - mu ** 2), r * mu
        half = np.sqrt(np.maximum(edges ** 2 - b[:, None] ** 2, 0))
        outward = ((np.maximum(half[:, 1:], z[:, None]) - np.maximum(half[:, :-1], z[:, None])) * density).sum(1) * scale
        chord = ((half[:, 1:] - half[:, :-1]) * density).sum(1) * scale
        column = np.r_[outward, 2 * chord - outward]
        out[i] = -np.log(np.exp(-hicorrect.KAPHEAT * column).mean()) / hicorrect.KAPHEAT
    return out


def half_width(x, p, level=0.5):
    """Full width of the profile p(x) at a fraction of its central value, by linear interpolation."""
    below = np.flatnonzero(p < level * p[0])
    if not p[0] > 0 or not len(below):
        return np.nan
    j = below[0]
    return 2 * (x[j - 1] + (p[j - 1] - level * p[0]) / (p[j - 1] - p[j]) * (x[j] - x[j - 1]))


class Models:
    """Convolved intensity profiles of the model cores and their true half-mass diameters.
    g0 None: temperatures of the radiative transfer models."""

    def __init__(self, g0, distance):
        grid, shells = read_grid(GRID_TABLE), read_profiles(PROFILES)
        law = None if g0 is None else relation(g0)
        self.keys = sorted(shells)
        self.index = {k: n for n, k in enumerate(self.keys)}
        n = len(self.keys)
        self.prof = np.zeros((n, 3, NX))
        self.xmax, self.foot = np.zeros((n, 3)), np.zeros((n, 3))
        self.D, self.width, self.contrast = np.zeros(n), np.zeros(n), np.zeros(n)
        self.ratio = np.array([grid[k][1] for k in self.keys])
        scale = AU_CM * distance                    # cm per arcsec
        for q, k in enumerate(self.keys):
            r, dr, dens, temp = shells[k].T
            r, rout = r / distance, grid[k][0] / distance
            low, high = np.maximum(r * (1 - 0.5 * dr), 0), r * (1 + 0.5 * dr)
            edges = np.r_[0, 0.5 * (high[:-1] + low[1:]), high[-1]]
            j = np.argmin(abs(edges - rout))
            edges[j] = rout
            if law is not None:
                column = attenuating_column(edges, dens, scale)
                temp = law[0] + (law[1] - law[0]) * (1 + column / law[2]) ** (-law[3])
            # rings of the core on the sky, and the lengths of the lines of sight in the shells
            be = np.linspace(0, 1, 161) ** 1.3 * rout
            b = 0.5 * (be[1:] + be[:-1])
            area = np.pi * (be[1:] ** 2 - be[:-1] ** 2)
            half = np.sqrt(np.maximum(edges[:j + 1] ** 2 - b[:, None] ** 2, 0))
            chord = 2 * (half[:, 1:] - half[:, :-1])
            sigma = chord @ dens[:j] * scale
            mass = np.cumsum(sigma * area)
            self.D[q] = 2 * np.sqrt(np.interp(0.5 * mass[-1], np.r_[0, mass], be ** 2))
            for w, band in enumerate(BANDS):
                self.xmax[q, w] = rout + 1.6 * BEAM[band]
                x = np.linspace(0, self.xmax[q, w], NX)
                emission = hicorrect.planck(temp[:j], band) * hicorrect.cnu(band) * dens[:j] * scale
                kernel = self.kernel(x, b, area, BEAM[band])
                self.prof[q, w] = kernel @ (chord @ emission)
                p = self.prof[q, w]
                self.foot[q, w] = x[min(np.flatnonzero(p >= FOOT_LEVEL * p.max())[-1] + 1, NX - 1)]
                if band == 160:                     # surface density at 13.5"
                    s = kernel @ sigma
                    self.width[q] = half_width(x, s)
                    self.contrast[q] = s[0]
            envelope = 2 * np.sum((edges[j + 1:] - edges[j:-1]) * dens[j:]) * scale
            self.contrast[q] = self.contrast[q] / envelope if envelope > 0 else np.inf

    @staticmethod
    def kernel(x, b, area, beam):
        s2 = (beam / 2.3548200450309493) ** 2
        return np.exp(-(x[:, None] - b) ** 2 / (2 * s2)) * i0e(x[:, None] * b / s2) / (2 * np.pi * s2) * area

    def quantities(self, n, w, radius):
        """ln of the width, peak, and total flux of model n in band w, for a footprint of the given radius (arcsec),
        above the value of the core profile at the edge of the footprint, and ln of the radius."""
        x = np.linspace(0, self.xmax[n, w], NX)
        p = self.prof[n, w] - np.interp(radius, x, self.prof[n, w], right=0)
        inside = np.where(x <= radius, p, 0) * x
        flux = 2 * np.pi * np.sum(0.5 * (inside[1:] + inside[:-1]) * np.diff(x)) * ARCSEC ** 2 * 1e6
        with np.errstate(all='ignore'):
            return np.log([half_width(x, p), p[0], flux, radius])

    def selection(self, max_ratio, exclude=()):
        ok = ((self.ratio < max_ratio) & (self.contrast > MIN_CONTRAST) & (self.width >= WIDTH_RANGE[0])
              & (self.width <= WIDTH_RANGE[1]))
        ok[list(exclude)] = False
        return np.flatnonzero(ok)


# ------------------------------------------------------------------ catalogs
class Catalog:
    """Quantities of all sources of a getsf extraction (files *.sources.ok.cat and *.sources.ok.add.cat)."""

    def __init__(self, folder_or_file):
        path = folder_or_file
        if os.path.isdir(path):
            found = [f for f in sorted(os.listdir(path)) if f.endswith('.sources.ok.cat')]
            if len(found) != 1:
                raise SystemExit('%d catalogs *.sources.ok.cat in %s, one expected' % (len(found), path))
            path = os.path.join(path, found[0])
        self.path, self.table = path, GetsfTable(path)
        added = GetsfTable(path[:-len('.cat')] + '.add.cat')
        self.x, self.y = self.col('XCO_P'), self.col('YCO_P')
        f = np.full((self.table.nrows, 3 * NQ), np.nan)
        for w, s in enumerate(SUFFIX):
            with np.errstate(all='ignore'):
                f[:, NQ * w:NQ * w + NQ] = np.log(np.c_[
                    np.sqrt(self.col('AFWHM' + s) * self.col('BFWHM' + s)), self.col('PEAK_SRC' + s, added),
                    self.col('FXT_BST' + s), 0.5 * np.sqrt(self.col('FOOA' + s) * self.col('FOOB' + s))])
                f[~self.measurable(s), NQ * w:NQ * w + NQ] = np.nan
        f[~np.isfinite(f)] = np.nan
        self.q = f

    def col(self, name, table=None):
        table = table or self.table
        v = np.asarray(table.col(name), float)
        return v if len(v) == table.nrows else v.reshape(table.nrows, -1)[:, 0]

    def signal(self, s, snr=MIN_SNR):
        """Sources with sufficient S/N of the peak and total flux in band s, detected in this band or not."""
        with np.errstate(all='ignore'):
            return ((self.col('FXP_BST' + s) / self.col('FXP_ERR' + s) > snr)
                    & (self.col('FXT_BST' + s) / self.col('FXT_ERR' + s) > snr))

    def detected(self, s, snr=MIN_SNR):
        """Sources detected in band s: goodness and monochromatic significance above 1, and sufficient S/N."""
        return self.signal(s, snr) & (abs(self.col('GOODM' + s)) > 1) & (abs(self.col('SIGNM' + s)) > 1)

    def measurable(self, s, snr=MIN_SNR):
        """Sources with reliable measurements in band s: all selection criteria recommended in the catalog header."""
        with np.errstate(all='ignore'):
            return (self.detected(s, snr) & (self.col('AFWHM' + s) / self.col('BFWHM' + s) < MAX_ELONGATION)
                    & (self.col('FOOA' + s) / self.col('AFWHM' + s) > MIN_FOOTPRINT))


class Injection:
    """Injected cores of one run: their models, the quantities measured by getsf, and their errors."""

    def __init__(self, truth, folder, models):
        rows = [line.split() for line in open(truth) if line.strip() and line[0] != '#']
        self.name = os.path.basename(os.path.dirname(truth.replace('/getsf_hicorrected', '')))
        self.n = np.array([models.index[int(r[1][1:3]), int(r[1][4:6]), int(r[1][7:9])] for r in rows])
        x, y = (np.array([float(r[c]) for r in rows]) for c in (2, 3))
        cat = Catalog(folder)
        d = np.hypot(x[:, None] - cat.x, y[:, None] - cat.y)
        self.q = np.where((d.min(1) < MATCH_PIX)[:, None], cat.q[d.argmin(1)], np.nan)
        self.err, self.rel = np.full_like(self.q, np.nan), np.full((len(rows), 3), np.nan)
        for i, n in enumerate(self.n):
            for w in range(3):
                radius = np.exp(self.q[i, NQ * w + 3])
                if np.isfinite(radius):
                    self.err[i, NQ * w:NQ * w + NQ] = self.q[i, NQ * w:NQ * w + NQ] - models.quantities(n, w, radius)
                    self.rel[i, w] = radius / models.foot[n, w]


# ---------------------------------------------------------------- regression
class Regression:
    """Gaussian process regression with a squared exponential kernel and one length scale per quantity."""

    def __init__(self, x, y, max_fit=450):
        self.mean, self.std = x.mean(0), x.std(0) + 1e-9
        self.x, self.offset = (x - self.mean) / self.std, y.mean()
        dy = y - self.offset
        sub = np.random.default_rng(0).permutation(len(y))[:max_fit]
        xs, ys = self.x[sub], dy[sub]
        d2 = (xs[:, None, :] - xs[None]) ** 2

        def cost(q):
            q = np.clip(q, -7, 7)
            k = (np.exp(2 * q[-2]) * np.exp(-0.5 * (d2 @ np.exp(-2 * q[:-2])))
                 + (np.exp(2 * q[-1]) + 1e-8) * np.eye(len(ys)))
            try:
                c = cho_factor(k, lower=True)
            except Exception:
                return 1e10
            return 0.5 * ys @ cho_solve(c, ys) + np.log(np.diag(c[0])).sum()

        start = np.r_[np.full(x.shape[1], 0.7), 0.0, -2.0]
        self.par = np.clip(minimize(cost, start, method='L-BFGS-B', options=dict(maxiter=25)).x, -7, 7)
        k = predict_kernel(self.x, self.x, self.par) + (np.exp(2 * self.par[-1]) + 1e-8) * np.eye(len(y))
        self.weights = cho_solve(cho_factor(k, lower=True), dy)

    def __call__(self, x):
        return self.offset + predict_kernel((x - self.mean) / self.std, self.x, self.par) @ self.weights


def predict_kernel(a, b, par):
    a, b = a * np.exp(-par[:-2]), b * np.exp(-par[:-2])
    d = (a ** 2).sum(1)[:, None] + (b ** 2).sum(1) - 2 * a @ b.T
    return np.exp(2 * par[-2]) * np.exp(-0.5 * np.maximum(d, 0))


def training_set(models, pool, err, rel, repeat=3, seed=1):
    """Quantities of the models of the pool with the errors and relative footprints of randomly chosen injected cores."""
    rng = np.random.default_rng(seed)
    out = {}
    for name, cols in SETS.items():
        donors = np.flatnonzero(np.isfinite(err[:, cols]).all(1))
        nodes = np.tile(pool, repeat)
        x = np.full((len(nodes), 3 * NQ), np.nan)
        for q, n in enumerate(nodes):
            i = rng.choice(donors)
            for w in sorted({c // NQ for c in cols}):
                x[q, NQ * w:NQ * w + NQ] = models.quantities(n, w, rel[i, w] * models.foot[n, w])
            e = err[i].copy()
            e[NQ - 1::NQ] = 0                       # the footprint radii already contain the choice of getsf
            x[q] += e
        good = np.isfinite(x[:, cols]).all(1)
        out[name] = (x[good][:, cols], np.log(models.D[nodes[good]]))
    return out


# --------------------------------------------------------------------- main
def report(name, ratio):
    v = ratio[np.isfinite(ratio)]
    print('    %-34s %4d   %.2f (%.2f-%.2f)   %3.0f%%'
          % (name, len(v), *np.percentile(v, [50, 16, 84]), 100 * np.mean(abs(v - 1) < 0.2)))


def test(args):
    models = Models(None, args.distance)
    runs = [Injection(t, f, models) for t, f in ERROR_RUNS]
    tests = [Injection(t, f, models) for t, f in TEST_RUNS]
    print('Derived / true D: number of cores, median (16th-84th percentiles), fraction within 20%%;'
          ' density ratios < %g' % args.max_ratio)
    for run in runs + tests:
        others = [r for r in runs if r is not run]
        err, rel = np.concatenate([r.err for r in others]), np.concatenate([r.rel for r in others])
        ok = np.concatenate([models.ratio[r.n] for r in others]) < args.max_ratio
        sets = training_set(models, models.selection(args.max_ratio, np.unique(run.n)), err[ok], rel[ok])
        low = models.ratio[run.n] < args.max_ratio
        print('  %s: %d injected cores, %d with such density ratios' % (run.name, len(low), low.sum()))
        for name, cols in SETS.items():
            x = run.q[:, cols]
            good = np.isfinite(x).all(1) & low
            d = np.full(len(low), np.nan)
            d[good] = np.exp(Regression(*sets[name])(x[good])) / models.D[run.n[good]]
            report(name + ' um', d)
        simple = np.sqrt(np.maximum(np.exp(2 * run.q[:, NQ]) - BEAM[250] ** 2, 0)) / 1.22 / models.D[run.n]
        report('simple formula, 250 um', np.where(low, simple, np.nan))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--g0', type=float, help='radiation field (Habing units) of the cloud')
    ap.add_argument('--distance', type=float, default=260.0, help='distance of the cloud in pc (default 260)')
    ap.add_argument('--max-ratio', type=float, default=50.0, help='largest center-to-edge density ratio (default 50)')
    ap.add_argument('--out', help='output file (.npz)')
    ap.add_argument('--test', action='store_true', help='test the method on the injection runs')
    args = ap.parse_args()
    if args.test:
        return test(args)
    if args.g0 is None or not args.out:
        ap.error('--g0 and --out are required (or --test)')
    base = Models(None, 260.0)                      # the injected models, at the distance of the injections
    runs = [Injection(t, f, base) for t, f in ERROR_RUNS]
    ok = np.concatenate([base.ratio[r.n] for r in runs]) < args.max_ratio
    models = Models(args.g0, args.distance)
    pool = models.selection(args.max_ratio)
    sets = training_set(models, pool, np.concatenate([r.err for r in runs])[ok],
                        np.concatenate([r.rel for r in runs])[ok])
    out = dict(g0=args.g0, distance=args.distance, max_ratio=args.max_ratio, names=np.array(list(SETS)))
    for name, (x, y) in sets.items():
        g = Regression(x, y)
        low, high = np.percentile(x, [0.5, 99.5], axis=0)
        for key, v in dict(cols=SETS[name], mean=g.mean, std=g.std, x=g.x, offset=g.offset, par=g.par,
                           weights=g.weights, low=low, high=high).items():
            out['%s:%s' % (name, key)] = np.asarray(v)
        print('%s um: %d calibration points from %d models' % (name, len(y), len(pool)))
    np.savez(args.out, **out)
    print('calibration for G0 = %g, %g pc, density ratios < %g written: %s'
          % (args.g0, args.distance, args.max_ratio, args.out))


if __name__ == '__main__':
    main()
