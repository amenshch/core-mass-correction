#!/usr/bin/env python3
"""
background_kriging.py -- background estimators under extracted cores, scored
against the true background in the simulated star-forming region.

For every injected core matched to a getsf source with a corrected mass, the
quantity to estimate is B_in, the mean true surface density of the field
(cloud and filaments, without cores) inside the getsf footprint of radius
r_f = sqrt(FOOA FOOB)/2.  The estimators use only the hicorrected surface
density image that getsf extracted from, outside the footprint (in a ring
r_f to r_f + W, W = max(30", r_f)), with the footprints of all other
extracted sources masked:
    getsf      the background surface density of the pipeline;
    ring       the median of the ring;
    plane      a least-squares plane fitted to the ring, averaged over the footprint;
    quadratic  a least-squares quadratic surface, likewise;
    krige      ordinary block kriging of the footprint mean with a power-law
               variogram gamma(d) = n + c d^alpha, fitted to the image itself;
    krige-log  the same on log Sigma (multiplicative fluctuations), exponentiated.
The image is in hicorrected units, which differ slightly from the true ones
(the hicorrected background is 0.96-0.99 of the true one in the median), so each
estimator is also scored after division by its own median ratio (scatter only).
The background error is converted into a mass error, and the surface density
mass FXT_ALT03 is recomputed with each estimator in place of getsf's background.

Usage:
    python3 tests/background_kriging.py [--runs ...] [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np
from astropy.io import fits

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'method'))
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402

PIX, DIST, MATCH = 3.0, 260.0, 5.0
PIXCM = PIX * DIST * 1.495979e13
MPIX = PIXCM ** 2 * 2.8 * 1.6735575e-24 / 1.98847e33
NRING, NBLOCK = 300, 150
OUT = []


def say(s=''):
    OUT.append(s)
    print(s, flush=True)


def fit_variogram(img, mask, rng, npairs=400000, dmax=60):
    """Empirical semivariogram of img over unmasked pixels (distances in
    pixels), fitted with gamma = n + c d^alpha by a grid over alpha."""
    yy, xx = np.nonzero(~mask & np.isfinite(img))
    i = rng.integers(0, len(yy), npairs)
    ang = rng.uniform(0, 2 * np.pi, npairs)
    d = rng.uniform(1, dmax, npairs)
    y2 = np.round(yy[i] + d * np.sin(ang)).astype(int)
    x2 = np.round(xx[i] + d * np.cos(ang)).astype(int)
    ok = (y2 >= 0) & (y2 < img.shape[0]) & (x2 >= 0) & (x2 < img.shape[1])
    ok[ok] &= ~mask[y2[ok], x2[ok]] & np.isfinite(img[y2[ok], x2[ok]])
    dd = np.hypot(y2[ok] - yy[i][ok], x2[ok] - xx[i][ok])
    g = 0.5 * (img[y2[ok], x2[ok]] - img[yy[i][ok], xx[i][ok]]) ** 2
    edges = np.linspace(1, dmax, 25)
    k = np.digitize(dd, edges)
    dc = np.array([dd[k == j].mean() for j in range(1, len(edges)) if (k == j).sum() > 50])
    gc = np.array([g[k == j].mean() for j in range(1, len(edges)) if (k == j).sum() > 50])
    best = None
    for al in np.linspace(0.3, 1.99, 60):
        A = np.column_stack([np.ones_like(dc), dc ** al])
        coef, *_ = np.linalg.lstsq(A, gc, rcond=None)
        if coef[0] < 0 or coef[1] <= 0:
            continue
        res = np.sum((A @ coef - gc) ** 2 / gc ** 2)
        if best is None or res < best[0]:
            best = (res, coef[0], coef[1], al)
    return best[1], best[2], best[3]


def gamma(d, v):
    n, c, al = v
    return np.where(d > 0, n + c * d ** al, 0.0)


def block_krige(px, py, pz, bx, by, v):
    """Ordinary kriging of the mean over the block points (bx, by) from data
    (px, py, pz) with the semivariogram v; returns the estimate."""
    D = np.hypot(px[:, None] - px[None, :], py[:, None] - py[None, :])
    n = len(px)
    A = np.ones((n + 1, n + 1)); A[:n, :n] = gamma(D, v); A[n, n] = 0.0
    g0 = gamma(np.hypot(px[:, None] - bx[None, :], py[:, None] - by[None, :]), v).mean(1)
    b = np.append(g0, 1.0)
    w = np.linalg.solve(A, b)[:n]
    return float(w @ pz)


def surface(px, py, pz, bx, by, order):
    cols = lambda x, y: ([np.ones_like(x), x, y] if order == 1 else
                         [np.ones_like(x), x, y, x * x, x * y, y * y])
    coef, *_ = np.linalg.lstsq(np.column_stack(cols(px, py)), pz, rcond=None)
    return float(np.mean(np.column_stack(cols(bx, by)) @ coef))


def score(name, est, truth):
    r = est / truth
    g = np.isfinite(r) & (r > 0)
    lr = np.log10(r[g])
    say('    %-10s B/B_true median %6.3f  10th %6.3f  90th %6.3f  scatter %6.4f'
        '  (normalized: 10th %6.3f, 90th %6.3f)'
        % (name, np.median(r[g]), *np.percentile(r[g], [10, 90]), 10 ** lr.std(),
           *np.percentile(r[g] / np.median(r[g]), [10, 90])))


def mstats(name, m):
    g = np.isfinite(m) & (m > 0)
    lr = np.log10(m[g])
    say('    %-10s M_SD/M_BE n %3d  median %6.3f  10th %6.3f  90th %6.3f  scatter %5.2f'
        '  within 2x %3.0f%%  median|log| %.3f'
        % (name, g.sum(), np.median(m[g]), *np.percentile(m[g], [10, 90]), 10 ** lr.std(),
           100 * np.mean((m[g] > 0.5) & (m[g] < 2)), np.median(np.abs(lr))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', nargs='+', default=['261130_simsky_s3001_a2', '261130_simsky_s3001_b'])
    ap.add_argument('--field', default=os.path.join(paths.INJECTION_DIR, '261129_simsky',
                                                    'simsky6.w40.surfdens.r13p5.fits'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    rng = np.random.default_rng(7)
    field = fits.getdata(a.field).astype(float)
    ny, nx = field.shape
    YY, XX = np.mgrid[:ny, :nx]
    for run in a.runs:
        d0 = os.path.join(paths.INJECTION_DIR, run)
        dd = os.path.join(d0, 'getsf_hicorrected')
        img = fits.getdata(os.path.join(dd, 'hi.surface.density.r13p5.correct.fits')).astype(float)
        cats = [os.path.join(dd, 'Aquila.s.sources.ok.cat'), os.path.join(dd, 'Aquila.s.sources.ok.add.cat')]
        tab, _ = mc.correct_cloud(cats, DIST)
        t = GetsfTable(cats[0])
        cc = lambda n: np.asarray(t.col(n), float).reshape(t.nrows, -1)[:, 0]
        idx = {int(n): i for i, n in enumerate(cc('NO'))}
        xs, ys = cc('XCO_P') - 1, cc('YCO_P') - 1
        rfa = np.sqrt(cc('FOOA03') * cc('FOOB03')) / 2 / PIX
        msd = cc('FXT_ALT03')
        # mask of all footprints
        allmask = np.zeros(field.shape, bool)
        for x, y, r in zip(xs, ys, rfa):
            if np.isfinite(r) and r > 0:
                h = int(r) + 2
                y0, y1, x0, x1 = max(0, int(y) - h), min(ny, int(y) + h + 2), max(0, int(x) - h), min(nx, int(x) + h + 2)
                allmask[y0:y1, x0:x1] |= np.hypot(XX[y0:y1, x0:x1] - x, YY[y0:y1, x0:x1] - y) <= r
        v_lin = fit_variogram(img, allmask, rng)
        v_log = fit_variogram(np.log(np.clip(img, 1e18, None)), allmask, rng)
        say('\n%s, hicorrected image: variogram n + c d^alpha (d in pixels): linear alpha %.2f,'
            ' nugget/c %.3g;  log alpha %.2f' % (run, v_lin[2], v_lin[0] / v_lin[1], v_log[2]))
        tr = [l.split() for l in open(glob.glob(os.path.join(d0, '*_truth.txt'))[0]) if l.strip() and l[0] != '#']
        tx = np.array([float(f[2]) for f in tr]) - 1; ty = np.array([float(f[3]) for f in tr]) - 1
        mbe = np.array([float(f[8]) for f in tr])
        R = {k: [] for k in ('true', 'getsf', 'ring', 'plane', 'quadratic', 'krige', 'krige-log', 'mbe', 'msd', 'npix')}
        for i, no in enumerate(tab['NO']):
            j = idx.get(int(no))
            if j is None:
                continue
            dist = np.hypot(tx - xs[j], ty - ys[j]); k = int(np.argmin(dist))
            if dist[k] >= MATCH:
                continue
            rf = rfa[j]
            W = max(30.0 / PIX, rf)
            h = int(np.ceil(rf + W + 2))
            y0, y1, x0, x1 = max(0, int(ys[j]) - h), min(ny, int(ys[j]) + h + 2), max(0, int(xs[j]) - h), min(nx, int(xs[j]) + h + 2)
            sx, sy = XX[y0:y1, x0:x1], YY[y0:y1, x0:x1]
            r = np.hypot(sx - xs[j], sy - ys[j])
            inn = r <= rf
            # other sources masked; the core's own footprint is the hole
            own = np.zeros(allmask.shape, bool)[y0:y1, x0:x1]
            other = allmask[y0:y1, x0:x1] & ~inn
            ring = (r > rf) & (r <= rf + W) & ~other & np.isfinite(img[y0:y1, x0:x1])
            if inn.sum() < 3 or ring.sum() < 20:
                continue
            zs = img[y0:y1, x0:x1]
            px, py, pz = sx[ring].astype(float), sy[ring].astype(float), zs[ring]
            if len(px) > NRING:
                s = rng.choice(len(px), NRING, replace=False); px, py, pz = px[s], py[s], pz[s]
            bx, by = sx[inn].astype(float), sy[inn].astype(float)
            if len(bx) > NBLOCK:
                s = rng.choice(len(bx), NBLOCK, replace=False); bx, by = bx[s], by[s]
            R['true'].append(np.mean(field[y0:y1, x0:x1][inn]))
            R['getsf'].append(tab['sigma'][i])
            R['ring'].append(np.median(pz))
            R['plane'].append(surface(px, py, pz, bx, by, 1))
            R['quadratic'].append(surface(px, py, pz, bx, by, 2))
            R['krige'].append(block_krige(px, py, pz, bx, by, v_lin))
            R['krige-log'].append(np.exp(block_krige(px, py, np.log(np.clip(pz, 1e18, None)), bx, by, v_log)))
            R['mbe'].append(mbe[k]); R['msd'].append(msd[j]); R['npix'].append(inn.sum())
        R = {k: np.array(v) for k, v in R.items()}
        say('  %d cores; background estimators against the true mean inside the footprint:' % len(R['true']))
        for nm in ('getsf', 'ring', 'plane', 'quadratic', 'krige', 'krige-log'):
            score(nm, R[nm], R['true'])
        say('  surface density mass with each background in place of getsf\'s'
            ' (M_SD + (B_getsf - B) x footprint):')
        for nm in ('getsf', 'ring', 'plane', 'quadratic', 'krige', 'krige-log'):
            m = R['msd'] + (R['getsf'] - R[nm]) * R['npix'] * MPIX
            mstats(nm, m / R['mbe'])
        mstats('true bg', (R['msd'] + (R['getsf'] - R['true'] * np.median(R['getsf'] / R['true']))
                           * R['npix'] * MPIX) / R['mbe'])
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
