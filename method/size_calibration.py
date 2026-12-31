#!/usr/bin/env python3
"""
size_calibration.py -- calibration of the half-mass diameters of cores measured
by getsf in Herschel images, from models of Bonnor-Ebert spheres and denser
cores.

Purpose
-------
D is the diameter of the circle on the sky that contains half of the core mass.
It is defined for the true, unconvolved surface density of the core without its
background. The diameter of the sphere that contains half of the mass is
d = 1.34 D, within 5% for all models.

Quantities used
---------------
    W250C, P250C, F250C   half-maximum width, peak, and total flux at 250 um, in
                          the image convolved to the resolution of 350 um
                          (24.9 arcsec), in the footprints of 350 um
    W350, P350, F350      the same at 350 um
    R350                  footprint radius at 350 um
    W250, R250            half-maximum width and footprint radius at 250 um in the
                          original image (18.2 arcsec), from the getsf catalog
The first six are measured by core_masses.py. They are consistent: the ratios of
fluxes and peaks give correct colors. The width in the original 250 um image
adds the information on small cores, which is lost at 24.9 arcsec.

Method
------
1. The emission of every model core (without its embedding cloud) is computed
   from its density profile and from the temperatures of the relation T(Sigma_A)
   for the radiation field G0 (laws_refit.txt), and convolved with the beams.
   The densities of the Bonnor-Ebert spheres are multiplied by 1, 2, 4, and 8,
   and the additional shielding by the cloud is 0, 5e21, and 1e22 cm^-2, because
   real cores may be denser and colder than Bonnor-Ebert spheres.
2. The quantities above are determined on these profiles. The background is the
   intensity at the footprint edge.
3. The errors of the measurements (measured / true quantity) are taken from the
   cores of five injection runs (file INJECTIONS: two in the simulated
   star-forming region and three in the observed images of Aquila) and applied
   to the models. Each model receives the errors and the relative footprint
   sizes of one injected core, chosen at random, with equal weights of the runs.
4. ln D is fitted as a smooth function of the logarithms of these quantities by
   Gaussian process regression. The result is divided by a constant, the mean
   of the medians of derived / true D in the five runs, each one calibrated
   without its own errors and models.
The result is written into one file, which core_sizes.py applies to catalogs.

Selection of sources
--------------------
In every band used, a source must satisfy all selection criteria recommended in
the header of the getsf catalogs: |GOODM| > 1, |SIGNM| > 1, FXP_BST / FXP_ERR > 2,
FXT_BST / FXT_ERR > 2, AFWHM / BFWHM < 2, and FOOA / AFWHM > 1.15. The catalogs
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
    python3 size_calibration.py --test [--g0 33]
Both commands test the method on the five injection runs; the second one writes
no file. They take a few minutes.
"""
import argparse
import gzip
import multiprocessing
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
INJECTIONS = REPO + '/data/grid/size_injections.npz'     # measured quantities and errors of injected cores

BANDS = (160, 250, 350)
BEAM = {160: 13.5, 250: 18.2, 350: 24.9}            # half-maximum widths (arcsec)
SUFFIX = ('02', '04', '05')                         # numbers of these bands in the getsf catalogs
NQ = 4                                              # width, peak, total flux, footprint radius
QUANTITIES = ('W250C', 'P250C', 'F250C', 'W350', 'P350', 'F350', 'R350', 'W250', 'R250')     # used by the calibration
DENSITY_FACTORS = (1.0, 2.0, 4.0, 8.0)              # density of the model core / density of the Bonnor-Ebert sphere
SHIELDING = (0.0, 5e21, 1e22)                       # additional shielding by the cloud (cm^-2)
NTRAIN = 2400                                       # calibration points
NX = 260                                            # points of the convolved profiles
FOOT_LEVEL = 0.01                                   # model footprint: core intensity at 1% of its peak
MIN_SNR = 2.0                                       # S/N of peak and total flux of a measurable source
MAX_ELONGATION = 2.0                                # largest AFWHM / BFWHM of a measurable source
MIN_FOOTPRINT = 1.15                                # smallest FOOA / AFWHM of a measurable source
WIDTH_RANGE = (13.8, 84.0)                          # convolved widths (13.5") of the models used (arcsec)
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


def quantities(prof, xmax, radius):
    """ln of the width, peak, and total flux of a profile in a footprint of the given radius (arcsec), above the value of
    the profile at the edge of the footprint, and ln of the radius."""
    x = np.linspace(0, xmax, NX)
    p = prof - np.interp(radius, x, prof, right=0)
    inside = np.where(x <= radius, p, 0) * x
    flux = 2 * np.pi * np.sum(0.5 * (inside[1:] + inside[:-1]) * np.diff(x)) * ARCSEC ** 2 * 1e6
    with np.errstate(all='ignore'):
        return np.log([half_width(x, p), p[0], flux, radius])


INPUT = {}                                          # grid, shells, and relation, filled by Models


def one_model(job):
    """Half-mass diameter (arcsec), width at 13.5 arcsec, and convolved profiles of one model core."""
    key, factor, shielding, distance = job
    r, dr, dens, _ = INPUT['shells'][key].T
    r, rout, law = r / distance, INPUT['grid'][key][0] / distance, INPUT['law']
    low, high = np.maximum(r * (1 - 0.5 * dr), 0), r * (1 + 0.5 * dr)
    edges = np.r_[0, 0.5 * (high[:-1] + low[1:]), high[-1]]
    j = np.argmin(abs(edges - rout))
    edges[j] = rout
    dens = np.where(np.arange(len(dens)) < j, factor * dens, dens)
    scale = AU_CM * distance                        # cm per arcsec
    with np.errstate(divide='ignore'):              # infinite in the densest centers: temperature = T_min
        column = attenuating_column(edges, dens, scale) + shielding
    temp = law[0] + (law[1] - law[0]) * (1 + column / law[2]) ** (-law[3])
    # rings of the core on the sky, and the lengths of the lines of sight in the shells
    be = np.linspace(0, 1, 161) ** 1.3 * rout
    b, area = 0.5 * (be[1:] + be[:-1]), np.pi * (be[1:] ** 2 - be[:-1] ** 2)
    half = np.sqrt(np.maximum(edges[:j + 1] ** 2 - b[:, None] ** 2, 0))
    lines = 2 * (half[:, 1:] - half[:, :-1]) * dens[:j] * scale
    mass = np.cumsum(lines.sum(1) * area)
    diameter = 2 * np.sqrt(np.interp(0.5 * mass[-1], np.r_[0, mass], be ** 2))
    x = np.linspace(0, rout + 1.6 * BEAM[160], NX)
    width = half_width(x, Models.kernel(x, b, area, BEAM[160]) @ lines.sum(1))
    prof, xmax, foot = np.zeros((3, NX), np.float32), np.zeros(3), np.zeros(3)
    for w, (band, beam) in enumerate(Models.IMAGES):
        xmax[w] = rout + 1.6 * beam
        x = np.linspace(0, xmax[w], NX)
        emission = lines @ (hicorrect.planck(temp[:j], band) * hicorrect.cnu(band))
        p = Models.kernel(x, b, area, beam) @ emission
        prof[w] = p
        foot[w] = x[min(np.flatnonzero(p >= FOOT_LEVEL * p.max())[-1] + 1, NX - 1)]
    return diameter, width, prof, xmax, foot


class Models:
    """Convolved intensity profiles of the model cores and their true half-mass diameters."""

    IMAGES = ((250, BEAM[350]), (350, BEAM[350]), (250, BEAM[250]))        # wavelength (um) and resolution (arcsec)

    def __init__(self, g0, distance, max_ratio):
        INPUT.update(grid=read_grid(GRID_TABLE), shells=read_profiles(PROFILES), law=relation(g0))
        keys = [k for k in sorted(INPUT['shells']) if INPUT['grid'][k][1] < max_ratio]
        jobs = [(k, f, s, distance) for s in SHIELDING for f in DENSITY_FACTORS for k in keys]
        if 'fork' in multiprocessing.get_all_start_methods():
            with multiprocessing.get_context('fork').Pool() as pool:
                out = pool.map(one_model, jobs, chunksize=50)
        else:
            out = [one_model(j) for j in jobs]
        width = np.array([o[1] for o in out])
        ok = np.flatnonzero((width >= WIDTH_RANGE[0]) & (width <= WIDTH_RANGE[1]))
        self.key = np.array([jobs[n][0] for n in ok])
        self.D, self.prof, self.xmax, self.foot = (np.array([out[n][c] for n in ok]) for c in (0, 2, 3, 4))

    @staticmethod
    def kernel(x, b, area, beam):
        s2 = (beam / 2.3548200450309493) ** 2
        return np.exp(-(x[:, None] - b) ** 2 / (2 * s2)) * i0e(x[:, None] * b / s2) / (2 * np.pi * s2) * area

    def quantities(self, n, rel350, rel250):
        """ln of the QUANTITIES of model n; the footprint radii are given relative to those of the model."""
        r350, r250 = rel350 * self.foot[n, 1], rel250 * self.foot[n, 2]
        a, b, c = (quantities(self.prof[n, w].astype(float), self.xmax[n, w], r)
                   for w, r in ((0, r350), (1, r350), (2, r250)))
        return np.r_[a[:3], b[:3], b[3], c[0], c[3]]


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


class Injections:
    """Cores of the injection runs that are measurable at 250 and 350 um: measured quantities (ln), their errors, relative
    footprint radii, true half-mass diameters (arcsec), density ratios, and numbers of the models in the grid."""

    def __init__(self, max_ratio):
        with np.load(INJECTIONS) as f:
            ok = f['ratio'] < max_ratio
            self.run, self.key, self.D, self.q, self.err, self.rel = (
                f[k][ok] for k in ('run', 'key', 'D', 'q', 'err', 'rel'))
            self.names = [str(n) for n in f['names']]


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


def calibrate(models, inj, exclude=None, seed=7):
    """Regression of ln D and the calibration points, with the errors of all injection runs except one."""
    rng = np.random.default_rng(seed)
    pool = np.arange(len(models.D))
    if exclude is not None:                         # neither the errors nor the density profiles of the tested run
        used = set(map(tuple, inj.key[inj.run == exclude]))
        pool = np.array([n for n in pool if tuple(models.key[n]) not in used])
    donors = [np.flatnonzero(inj.run == r) for r in range(len(inj.names)) if r != exclude]
    nodes = rng.choice(pool, NTRAIN, replace=len(pool) < NTRAIN)
    x = np.empty((len(nodes), len(QUANTITIES)))
    for i, n in enumerate(nodes):
        e = rng.choice(donors[rng.integers(len(donors))])
        x[i] = models.quantities(n, *inj.rel[e]) + inj.err[e]
    ok = np.isfinite(x).all(1)
    return Regression(x[ok], np.log(models.D[nodes[ok]])), x[ok]


# --------------------------------------------------------------------- main
def report(name, ratio):
    print('    %-34s %4d   %.2f (%.2f-%.2f)   %3.0f%%'
          % (name, len(ratio), *np.percentile(ratio, [50, 16, 84]), 100 * np.mean(abs(ratio - 1) < 0.2)))


def test(models, inj):
    """Derived / true D of the injected cores, each run with the errors of the others; returns the constant."""
    ratio = [np.exp(calibrate(models, inj, r)[0](inj.q[inj.run == r])) / inj.D[inj.run == r]
             for r in range(len(inj.names))]
    median = np.array([np.median(v) for v in ratio])
    print('Derived / true D: number of cores, median (16th-84th percentiles), fraction within 20%;')
    print('each run calibrated and divided by the constant without its own cores')
    final = [v / np.delete(median, r).mean() for r, v in enumerate(ratio)]
    for name, v in zip(inj.names, final):
        report(name, v)
    report('all runs', np.concatenate(final))
    report('runs in the images of Aquila', np.concatenate([v for n, v in zip(inj.names, final) if 'Aquila' in n]))
    print('medians before the division: %s; constant %.3f' % (', '.join('%.2f' % m for m in median), median.mean()))
    return median.mean()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--g0', type=float, default=33.0, help='radiation field (Habing units) of the cloud (default 33)')
    ap.add_argument('--distance', type=float, default=260.0, help='distance of the cloud in pc (default 260)')
    ap.add_argument('--max-ratio', type=float, default=50.0, help='largest center-to-edge density ratio (default 50)')
    ap.add_argument('--out', help='output file (.npz)')
    ap.add_argument('--test', action='store_true', help='only test the method on the injection runs')
    args = ap.parse_args()
    if not args.test and not args.out:
        ap.error('--out is required (or --test)')
    models, inj = Models(args.g0, args.distance, args.max_ratio), Injections(args.max_ratio)
    print('%d models, %d injected cores' % (len(models.D), len(inj.D)), flush=True)
    constant = test(models, inj)
    if args.test:
        return
    g, x = calibrate(models, inj)
    low, high = np.percentile(x, [0.5, 99.5], axis=0)
    np.savez(args.out, g0=args.g0, distance=args.distance, max_ratio=args.max_ratio, names=np.array(QUANTITIES),
             constant=constant, mean=g.mean, std=g.std, x=g.x, offset=g.offset, par=g.par, weights=g.weights,
             low=low, high=high)
    print('calibration for G0 = %g, %g pc, density ratios < %g written: %s'
          % (args.g0, args.distance, args.max_ratio, args.out))


if __name__ == '__main__':
    main()
