#!/usr/bin/env python3
"""
inject_dense_cores.py -- inject model cores that are denser and colder than the
Bonnor-Ebert spheres of the model grid into the observed waveband images of a
star-forming region. Every injected core imitates a real starless source in its
fluxes, color, and widths.

Purpose
-------
The real starless sources of Aquila are colder than the injected Bonnor-Ebert
spheres with the same brightness, and they resemble cores that are 2 to 8 times
denser. The injection run made with this program shows how accurate the masses
and sizes derived for such cores are, and which of the measured quantities give
the correct masses.

Models
------
The density profiles are those of the grid (GRID_TABLE, PROFILES in
method/size_calibration.py), and every core is computed for all combinations of
  - DENSITY_FACTORS: the density of the core (inside its outer radius) is
    multiplied by this factor, and so is its mass; the density of the embedding
    cloud is not changed;
  - SHIELDING: an additional effective attenuating surface density (cm^-2) of
    the surrounding cloud, which lowers the temperatures.
The temperatures follow from the relation T(Sigma_A) of the surface density
correction paper for the radiation field G0. The emission is optically thin.
The images contain the core alone, without the embedding cloud, and are
convolved with Gaussian beams. Images of the radiative transfer models are not
needed. The factors above 1 do not describe cores in hydrostatic equilibrium;
they only sample a wider range of masses at given sizes.

The profiles of all models are computed once (a few minutes) and saved in the
file MODEL_FILE in the current directory. Later runs read this file; it is
computed again if the parameters of the models have changed.

Imitation of real sources
-------------------------
Random positions are tried, as in inject_simsky.py. At each position a real
starless source of AVOID_CATALOG is drawn (measurable at 250 and 350 um, not
detected at 70 um, elongation below 2 at 13.5"), whose background surface
density agrees with that of the position within MATCH_WINDOW (a factor). The
quantities that getsf would measure for every model in the footprints of this
source are compared with the measured ones. The misfit is the sum of the
squared differences of the natural logarithms divided by the tolerances:
    half-maximum widths at 250 and 350 um       0.10
    peak intensities at 250 and 350 um          0.15
    total flux at 350 um                        0.15
    ratio of the total fluxes at 250 and 350 um 0.05
    peak intensity at 160 um, where measurable  0.80
One of the models with misfits up to MATCH_RANGE above the smallest one is
chosen at random, so that models with different masses but similar images are
all injected. A position is skipped if no misfit is below MATCH_MAX.

Outputs (current directory), as in inject_simsky.py:
    <OUT_PREFIX>.<band>.<res>.fits          waveband images with injected cores
    <OUT_PREFIX>.surfdens.r13p5.fits        surface density of the field plus that of the cores
    <OUT_PREFIX>_s<seed>_truth.txt          truth table
    <OUT_PREFIX>.src.surfdens.r13p5.fits    surface density of the injected cores alone
    <OUT_PREFIX>.src.<band>.<res>.fits      injected cores alone at 160-500 um
    <OUT_PREFIX>.foots.surfdens.r13p5.fits  true footprints of the cores at 13.5"
The last three are check images, not to be used for the extraction. A true
footprint extends to 1% of the peak surface density of the core at 13.5"; its
pixels contain the number of the core in the truth table.

The program can be used from any folder: size_calibration.py and hicorrect.py
are taken from the repository, whose path is REPO in the configuration.

Usage:
    python3 inject_dense_cores.py [--config inject_config_aquila_dense] [--dryrun]
                                  [--check-images] [--processes N]
With --dryrun only the truth table and a summary are written; with
--check-images only the truth table and the check images.
"""
import argparse
import importlib
import multiprocessing
import os
import shutil
import sys

import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))


def configuration():
    """Module of the configuration named in the command line (needed before the other imports, for the path REPO)."""
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument('--config', default='inject_config_aquila_dense')
    return importlib.import_module(p.parse_known_args()[0].config)


def repository():
    """Path of the repository: the parent folder of this file if it is the repository, otherwise REPO of the configuration."""
    path = os.path.dirname(HERE)
    if not os.path.exists(os.path.join(path, 'method', 'size_calibration.py')):
        path = configuration().REPO
    if not os.path.exists(os.path.join(path, 'method', 'size_calibration.py')):
        raise SystemExit('method/size_calibration.py not found in %s: check REPO in the configuration' % path)
    return path


sys.path.insert(0, HERE)
REPOSITORY = repository()
sys.path.insert(1, os.path.join(REPOSITORY, 'method'))
sys.path.append(os.path.join(REPOSITORY, 'inject'))
import size_calibration as SC                                                                # noqa: E402
from inject_simsky import BEAM, INJECTED, PIX, RES, disk_means, real_sources, write_fits     # noqa: E402

BEAM_SD = 13.5                                       # beam of the surface density image (arcsec)
TOLERANCE = dict(width=0.10, peak=0.15, flux=0.15, color=0.05, peak160=0.80)
FOOT_LEVEL = 0.01                                    # edge of the true footprint, fraction of the peak
MU_H2_GRAMS = 2.8 * 1.66053906660e-24
MSUN = 1.98847e33
M_SHELLS, M_GRID, M_LAW = {}, {}, []                 # model input, filled by prepare()


# ------------------------------------------------------------------- models
def prepare(g0):
    """Read the density profiles, the parameters of the grid, and the relation T(Sigma_A)."""
    if not M_SHELLS:
        M_SHELLS.update(SC.read_profiles(SC.PROFILES))
        M_GRID.update(SC.read_grid(SC.GRID_TABLE))
    M_LAW[:] = SC.relation(g0)


def core(key, factor, shielding, distance):
    """Rings of a core on the sky: radii and areas (arcsec, arcsec^2), surface density (cm^-2), lengths of the lines of
    sight through its shells times their densities (cm^-2), temperatures (K) of the shells, and outer radius (arcsec)."""
    r, dr, dens, _ = M_SHELLS[key].T
    r, rout = r / distance, M_GRID[key][0] / distance
    low, high = np.maximum(r * (1 - 0.5 * dr), 0), r * (1 + 0.5 * dr)
    edges = np.r_[0, 0.5 * (high[:-1] + low[1:]), high[-1]]
    j = np.argmin(abs(edges - rout))
    edges[j] = rout
    dens = np.where(np.arange(len(dens)) < j, factor * dens, dens)
    scale = SC.AU_CM * distance
    with np.errstate(divide='ignore'):               # infinite in the densest centers: temperature = T_min
        column = SC.attenuating_column(edges, dens, scale) + shielding
    temp = M_LAW[0] + (M_LAW[1] - M_LAW[0]) * (1 + column / M_LAW[2]) ** (-M_LAW[3])
    be = np.linspace(0, 1, 161) ** 1.3 * rout
    b, area = 0.5 * (be[1:] + be[:-1]), np.pi * (be[1:] ** 2 - be[:-1] ** 2)
    half = np.sqrt(np.maximum(edges[:j + 1] ** 2 - b[:, None] ** 2, 0))
    lines = 2 * (half[:, 1:] - half[:, :-1]) * dens[:j] * scale
    return b, area, lines.sum(1), lines, temp[:j], rout


def emission(lines, temp, band):
    """Intensities of the rings (MJy/sr)."""
    return lines @ (SC.hicorrect.planck(temp, int(band)) * SC.hicorrect.cnu(int(band)))


def convolved(x, b, area, values, beam):
    return SC.Models.kernel(x, b, area, beam) @ values


def compute(job):
    """Convolved profiles at 160, 250, 350 um and basic parameters of one model."""
    key, factor, shielding, g0, distance = job
    if not M_LAW:
        prepare(g0)
    b, area, sigma, lines, temp, rout = core(key, factor, shielding, distance)
    prof, xmax = np.zeros((3, SC.NX), np.float32), np.zeros(3)
    for w, band in enumerate(SC.BANDS):
        xmax[w] = rout + 1.6 * BEAM[str(band)]
        prof[w] = convolved(np.linspace(0, xmax[w], SC.NX), b, area, emission(lines, temp, band), BEAM[str(band)])
    x = np.linspace(0, rout + 1.6 * BEAM_SD, SC.NX)
    s = convolved(x, b, area, sigma, BEAM_SD)
    cm2 = (distance * SC.AU_CM) ** 2                 # cm^2 per arcsec^2
    mass = np.cumsum(sigma * area)
    half = 2 * np.sqrt(np.interp(0.5 * mass[-1], np.r_[0, mass], np.r_[0, np.cumsum(area)] / np.pi))
    weights = (lines * area[:, None]).sum(0)
    return prof, xmax, (mass[-1] * cm2 * MU_H2_GRAMS / MSUN, rout, SC.half_width(x, s), s[0], half,
                        (weights * temp).sum() / weights.sum())


def all_models(cfg, processes):
    """Profiles and parameters of all models, from MODEL_FILE or computed."""
    prepare(cfg.G0)
    keys = [k for k in sorted(M_SHELLS)
            if cfg.DENSITY_RATIO_RANGE[0] <= M_GRID[k][1] <= cfg.DENSITY_RATIO_RANGE[1]]
    sets = [(f, s) for s in cfg.SHIELDING for f in cfg.DENSITY_FACTORS]
    jobs = [(k, f, s, cfg.G0, cfg.DISTANCE_PC) for f, s in sets for k in keys]
    label = repr((cfg.G0, cfg.DISTANCE_PC, sets, tuple(cfg.DENSITY_RATIO_RANGE), len(keys), SC.NX, BEAM_SD))
    if os.path.exists(cfg.MODEL_FILE):
        with np.load(cfg.MODEL_FILE) as f:
            if str(f['label']) == label:
                print('models read from %s' % cfg.MODEL_FILE)
                return {k: f[k] for k in f.files if k != 'label'}
    print('computing %d models (%d density profiles, density factors %s, additional shielding %s cm^-2) ...'
          % (len(jobs), len(keys), ', '.join('%g' % v for v in cfg.DENSITY_FACTORS),
             ', '.join('%g' % v for v in cfg.SHIELDING)), flush=True)
    with multiprocessing.Pool(processes) as pool:
        out = pool.map(compute, jobs, chunksize=50)
    m = dict(key=np.array([j[0] for j in jobs]), factor=np.array([j[1] for j in jobs]),
             shielding=np.array([j[2] for j in jobs]), ratio=np.array([M_GRID[j[0]][1] for j in jobs]),
             prof=np.array([o[0] for o in out]), xmax=np.array([o[1] for o in out]))
    for c, name in enumerate(('mass', 'rout', 'width', 'peak', 'half_mass', 'temp')):
        m[name] = np.array([o[2][c] for o in out])
    np.savez(cfg.MODEL_FILE, label=label, **m)
    print('models written to %s' % cfg.MODEL_FILE)
    return m


def measured(m, w, radius):
    """Width, peak, and total flux of all models in band w, measured in a footprint of the given radius (arcsec) above
    the intensity at its edge, as SC.Models.quantities (not the logarithms)."""
    prof, xmax = m['prof'][:, w].astype(float), m['xmax'][:, w]
    step = xmax / (SC.NX - 1)
    x = np.arange(SC.NX) * step[:, None]
    pos = radius / step
    i = np.minimum(pos.astype(int), SC.NX - 2)
    row = np.arange(len(prof))
    edge = prof[row, i] + (pos - i) * (prof[row, i + 1] - prof[row, i])
    p = prof - np.where(radius < xmax, edge, 0)[:, None]
    inside = np.where(x <= radius, p, 0) * x
    flux = 2 * np.pi * step * (0.5 * (inside[:, 1:] + inside[:, :-1])).sum(1) * SC.ARCSEC ** 2 * 1e6
    below = p < 0.5 * p[:, :1]
    j = np.maximum(below.argmax(1), 1)
    a, c = p[row, j - 1], p[row, j]
    with np.errstate(all='ignore'):
        width = np.where(below.any(1) & (p[:, 0] > 0), 2 * step * (j - 1 + (a - 0.5 * p[:, 0]) / (a - c)), np.nan)
    return width, p[:, 0], flux


# ------------------------------------------------------------- real sources
def starless_sources(cfg):
    """Numbers, backgrounds, and measured quantities (width, peak, total flux, footprint radius) of the real sources."""
    cat = SC.Catalog(cfg.AVOID_CATALOG)
    added = SC.GetsfTable(cat.path[:-len('.cat')] + '.add.cat')
    with np.errstate(all='ignore'):
        ok = (np.isfinite(cat.q[:, SC.NQ:]).all(1) & ~cat.measurable('01')
              & (cat.col('AFWHM03') / cat.col('BFWHM03') < 2))
    return cat.col('NO').astype(int)[ok], cat.col('PEAK_BGF03', added)[ok], np.exp(cat.q[ok]).reshape(-1, 3, SC.NQ)


def misfit(m, q):
    """Differences of all models from one real source; models with very different peaks at 250 um are not considered."""
    central = m['prof'][:, 1, 0]                     # before subtraction of the intensity at the footprint edge
    use = np.flatnonzero((central > 0.6 * q[1, 1]) & (central < 5 * q[1, 1]))
    m = {k: m[k][use] for k in ('prof', 'xmax')}
    d, t, flux = np.zeros(len(use)), TOLERANCE, {}
    with np.errstate(all='ignore'):
        for w in (1, 2):
            width, peak, flux[w] = measured(m, w, q[w, 3])
            d += (np.log(width / q[w, 0]) / t['width']) ** 2 + (np.log(peak / q[w, 1]) / t['peak']) ** 2
        d += (np.log(flux[2] / q[2, 2]) / t['flux']) ** 2
        d += (np.log(flux[1] / flux[2] / (q[1, 2] / q[2, 2])) / t['color']) ** 2
        if np.isfinite(q[0]).all():
            d += (np.log(measured(m, 0, q[0, 3])[1] / q[0, 1]) / t['peak160']) ** 2
    out = np.full(len(central), np.inf)
    out[use] = np.where(np.isfinite(d), d, np.inf)
    return out


# ---------------------------------------------------------------- injection
def stamp(cfg, m, n, band):
    """Image of model n: surface density (band 'SD', cm^-2) or intensity (MJy/sr), with 3-arcsec pixels."""
    b, area, sigma, lines, temp, rout = core(tuple(int(v) for v in m['key'][n]), m['factor'][n], m['shielding'][n],
                                             cfg.DISTANCE_PC)
    beam = BEAM_SD if band == 'SD' else BEAM[band]
    xmax = rout + 2 * beam
    x = np.linspace(0, xmax, 600)
    p = convolved(x, b, area, sigma if band == 'SD' else emission(lines, temp, band), beam)
    h = int(np.ceil(xmax / PIX))
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    return np.interp(np.hypot(xx, yy) * PIX, x, p, right=0)


def add(img, s, y, x):
    """Add the image s of a core to img at the pixel (y, x), cut at the edges of img."""
    h = (s.shape[0] - 1) // 2
    y0, y1, x0, x1 = max(y - h, 0), min(y + h + 1, img.shape[0]), max(x - h, 0), min(x + h + 1, img.shape[1])
    part = (slice(y0, y1), slice(x0, x1))
    img[part] += s[y0 - y + h:y1 - y + h, x0 - x + h:x1 - x + h]


def place(cfg, m, sigma, rng):
    """Positions and models of the injected cores; list of (model, y, x, local surface density, source number, misfit)."""
    ny, nx = sigma.shape
    local = disk_means(sigma, [30.0])[0]             # background averaged over a radius of 30"
    number, back, q = starless_sources(cfg)
    fits_all = [np.where((m['width'] >= cfg.FWHM_RANGE[0]) & (m['width'] <= cfg.FWHM_RANGE[1]), misfit(m, v), np.inf)
                for v in q]
    best = np.array([v.min() for v in fits_all])
    edges = np.array(cfg.SIGMA_BINS)
    print('%d real starless sources measurable at 250 and 350 um; with a misfit below %g:' % (len(number), cfg.MATCH_MAX))
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (back >= lo) & (back < hi)
        print('    background %.2g-%.2g cm^-2: %d of %d' % (lo, hi, (best[s] < cfg.MATCH_MAX).sum(), s.sum()))
    real = real_sources(cfg)
    margin = int(round(cfg.EDGE_MARGIN_ARCSEC / PIX))
    quota = np.ceil(cfg.N_CORES / (len(edges) - 1))
    count, uses, placed, tries = np.zeros(len(edges) - 1, int), np.zeros(len(m['mass']), int), [], 0
    while len(placed) < cfg.N_CORES and tries < cfg.MAX_TRIES:
        tries += 1
        y, x = int(rng.integers(margin, ny - margin)), int(rng.integers(margin, nx - margin))
        here = local[y, x]
        k = np.digitize(here, edges) - 1
        if not np.isfinite(here) or not 0 <= k < len(count) or count[k] >= quota:
            continue
        if placed:
            d = np.hypot([p[1] - y for p in placed], [p[2] - x for p in placed]) * PIX
            if d.min() < cfg.MIN_SEP_ARCSEC:
                continue
        gap = ((np.hypot(real[0] - x, real[1] - y) / cfg.AVOID_FACTOR - real[2]) * PIX).min()
        if gap < cfg.FWHM_RANGE[0]:
            continue
        near = np.flatnonzero((abs(np.log(back / here)) <= np.log(cfg.MATCH_WINDOW)) & (best < cfg.MATCH_MAX))
        if not len(near):
            continue
        s = rng.choice(near)
        good = (fits_all[s] <= min(best[s] + cfg.MATCH_RANGE, cfg.MATCH_MAX)) & (uses < cfg.MAX_USES) & (m['width'] <= gap)
        if placed:                                   # distances from the cores placed before, as in inject_simsky.py
            good &= m['width'] <= (d - m['width'][[p[0] for p in placed]]).min()
        if not good.any():
            continue
        n = rng.choice(np.flatnonzero(good))
        placed.append((n, y, x, here, number[s], fits_all[s][n]))
        uses[n] += 1
        count[k] += 1
    print('placed %d cores after %d tries' % (len(placed), tries))
    return placed


def write_truth(cfg, m, placed):
    out = '%s_s%d_truth.txt' % (cfg.OUT_PREFIX, cfg.RANDOM_SEED)
    with open(out, 'w') as f:
        f.write('# Injection truth table of inject_dense_cores.py, field %s, seed=%d, G0=%g, %d cores\n'
                % (os.path.basename(os.path.dirname(cfg.TRUE_SIGMA_PATH)), cfg.RANDOM_SEED, cfg.G0, len(placed)))
        f.write('# x_pix, y_pix: 1-based; local_Sigma: mean surface density of the field within 30" (cm^-2); SD_core: peak surface\n'
                '# density of the core at 13.5" (cm^-2); T_mean: mass-averaged temperature (K); rho_mean: mean density (g cm^-3);\n'
                '# M: true mass of the core (Msun), factor * M_BE; R: outer radius (arcsec); FWHM_SD: half-maximum width at 13.5"\n'
                '# (arcsec); peak_ratio: SD_core / local_Sigma; D: diameter containing half of the mass (arcsec); factor: density\n'
                '# relative to the model of the grid; shielding: additional attenuating surface density (cm^-2); c: density ratio\n'
                '# from the center to the edge; source: number of the imitated real source; misfit: see inject_dense_cores.py\n')
        f.write('# id  model      x_pix  y_pix  local_Sigma  SD_core    T_mean  rho_mean   M         R        FWHM_SD  scale'
                '  peak_ratio  r_loc_as  D       factor  shielding  c        source  misfit\n#' + '-' * 170 + '\n')
        for num, (n, y, x, s, src, d) in enumerate(placed, 1):
            rho = m['mass'][n] * MSUN / (4 / 3 * np.pi * (m['rout'][n] * cfg.DISTANCE_PC * SC.AU_CM) ** 3)
            f.write('  %03d  i%02dj%02dk%02d  %5d  %5d    %.3e    %.3e  %5.2f   %.3e  %8.4f  %7.2f  %6.2f   1      %7.3f'
                    '       30.0     %6.2f  %4.1f    %.2e   %7.2f  %5d   %6.2f\n'
                    % (num, *m['key'][n], x + 1, y + 1, s, m['peak'][n], m['temp'][n], rho, m['mass'][n], m['rout'][n],
                       m['width'][n], m['peak'][n] / s, m['half_mass'][n], m['factor'][n], m['shielding'][n],
                       m['ratio'][n], src, d))
    return out


def summary(cfg, m, placed):
    n = np.array([p[0] for p in placed])
    s = np.array([p[3] for p in placed])
    text = lambda v: '%.3g (%.3g-%.3g)' % tuple(np.percentile(v, [50, 16, 84]))
    print('Median (16th-84th percentiles) of the injected cores')
    print('  background (cm^-2)        n   true mass (Msun)     density factor   T (K)              width 13.5" (arcsec)  peak ratio')
    for lo, hi in zip(cfg.SIGMA_BINS[:-1], cfg.SIGMA_BINS[1:]):
        g = (s >= lo) & (s < hi)
        if g.any():
            k = n[g]
            print('  %.2g-%-8.2g %12d   %-20s %-16s %-18s %-21s %s'
                  % (lo, hi, g.sum(), text(m['mass'][k]), text(m['factor'][k]), text(m['temp'][k]), text(m['width'][k]),
                     text(m['peak'][k] / s[g])))
    print('  cores per density factor: ' + ', '.join('%g: %d' % (f, (m['factor'][n] == f).sum()) for f in cfg.DENSITY_FACTORS))
    print('  cores per additional shielding: ' + ', '.join('%g: %d' % (f, (m['shielding'][n] == f).sum()) for f in cfg.SHIELDING))
    print('  cores above 1 Msun: %d; median misfit %.2f' % ((m['mass'][n] > 1).sum(), np.median([p[5] for p in placed])))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--config', default='inject_config_aquila_dense')
    ap.add_argument('--dryrun', action='store_true', help='write only the truth table and a summary')
    ap.add_argument('--check-images', action='store_true', help='write only the truth table and the check images')
    ap.add_argument('--processes', type=int, default=None, help='number of parallel processes (default: all)')
    a = ap.parse_args()
    cfg = importlib.import_module(a.config)
    m = all_models(cfg, a.processes)
    sigma, sigma_header = fits.getdata(cfg.TRUE_SIGMA_PATH, header=True)
    sigma = np.where(sigma > 0, sigma, np.nan).astype(float)
    placed = place(cfg, m, sigma, np.random.default_rng(cfg.RANDOM_SEED))
    if not placed:
        raise SystemExit('nothing placed')
    print('truth table written: ' + write_truth(cfg, m, placed))
    summary(cfg, m, placed)
    if a.dryrun:
        return

    note = 'inject_dense_cores.py: %d cores (seed %d)' % (len(placed), cfg.RANDOM_SEED)
    alone, foots, highest = (np.zeros(sigma.shape) for _ in range(3))
    for num, (n, y, x, *_) in enumerate(placed, 1):
        s = stamp(cfg, m, n, 'SD')
        add(alone, s, y, x)
        one = np.zeros(sigma.shape)
        add(one, s, y, x)
        mine = (one > FOOT_LEVEL * s.max()) & (one > highest)
        foots[mine], highest[mine] = num, one[mine]
    for name, data, unit in (('src', alone, None), ('foots', foots, 'core number')):
        h = sigma_header.copy()
        h['HISTORY'] = note + ', ' + ('cores alone' if unit is None else 'true footprints')
        if unit:
            h['BUNIT'] = unit
        write_fits('%s.%s.surfdens.r13p5.fits' % (cfg.OUT_PREFIX, name), data, h)
    if not a.check_images:
        sigma_header['HISTORY'] = note
        write_fits('%s.surfdens.r13p5.fits' % cfg.OUT_PREFIX, np.nan_to_num(sigma) + np.where(sigma > 0, alone, 0),
                   sigma_header)
    for b, path in cfg.FIELD_PATHS.items():
        img, header = fits.getdata(path, header=True)
        img = img.astype(float)
        cores = np.zeros(img.shape)
        if b in INJECTED:
            for n, y, x, *_ in placed:
                add(cores, stamp(cfg, m, n, b), y, x)
            h = header.copy()
            h['HISTORY'] = note + ', cores alone'
            write_fits('%s.src.%s.%s.fits' % (cfg.OUT_PREFIX, b, RES[b]), cores, h)
        if a.check_images:
            continue
        out = '%s.%s.%s.fits' % (cfg.OUT_PREFIX, b, RES[b])
        header['HISTORY'] = note if b in INJECTED else 'inject_dense_cores.py: copy, no cores injected'
        write_fits(out, np.where(np.isfinite(img) & (img != 0), img + cores, img), header)     # blank pixels are kept
        mask = path[:-len('.fits')] + '.omask.fits'
        if cfg.COPY_MASKS:
            shutil.copyfile(mask, out[:-len('.fits')] + '.omask.fits')
        print('  %s um: %s' % (b, 'cores injected' if b in INJECTED else 'copied, no cores injected'))
    print('%s written with prefix %s' % ('check images' if a.check_images else 'images', cfg.OUT_PREFIX))


if __name__ == '__main__':
    main()
