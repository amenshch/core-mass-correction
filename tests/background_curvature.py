#!/usr/bin/env python3
"""
background_curvature.py -- how much of the mass error of the injected cores
comes from the shape (convexity or concavity) of the true background under
each core, in the simulated star-forming region whose true surface density
without cores is known.

For every injected core matched to a getsf source with a corrected mass, with
the footprint radius r_f = sqrt(FOOA FOOB)/2 of the 13.5" surface density band:
    B_in    mean true surface density of the field (cloud and filaments,
            no cores) inside the footprint;
    B_edge  mean true surface density in the ring r_f to r_f + 2 pixels, the
            level that a background interpolated across the footprint has at
            its center (for a planar background they are equal);
    dG      = (B_in - B_getsf) summed over the footprint, as a mass: the error of
            the background that getsf actually subtracted (B_getsf, the
            background surface density of the pipeline), for comparison;
    dM      = (B_in - B_edge) summed over the footprint, as a mass: the mass
            a background interpolated from the footprint edge leaves in (dM > 0,
            convex background, mass overestimated) or removes (dM < 0, concave).
The masses are compared with the true masses M_BE: the mass integrated in the
hicorrected surface density image (FXT_ALT03), and the masses of the pipeline.

Usage:
    python3 tests/background_curvature.py [--runs 261130_simsky_s3001_a2 261130_simsky_s3001_b] [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np
from astropy.io import fits
from scipy.stats import spearmanr

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'method'))
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402

PIX = 3.0
DIST = 260.0
MATCH = 5.0
# mass (Msun) of one pixel of surface density 1 cm^-2: (3" at 260 pc)^2 x 2.8 m_H
PIXCM = PIX * DIST * 1.495979e13
MPIX = PIXCM ** 2 * 2.8 * 1.6735575e-24 / 1.98847e33
OUT = []


def say(s=''):
    OUT.append(s)
    print(s, flush=True)


def stats(r):
    g = np.isfinite(r) & (r > 0)
    lr = np.log10(r[g])
    return ('n %4d  median %6.3f  10th %6.3f  90th %6.3f  scatter %5.2f  within 2x %4.0f%%'
            % (g.sum(), np.median(r[g]), *np.percentile(r[g], [10, 90]), 10 ** lr.std(),
               100 * np.mean((r[g] > 0.5) & (r[g] < 2))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', nargs='+', default=['261130_simsky_s3001_a2', '261130_simsky_s3001_b'])
    ap.add_argument('--field', default=os.path.join(paths.INJECTION_DIR, '261129_simsky',
                                                    'simsky6.w40.surfdens.r13p5.fits'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    field = fits.getdata(a.field).astype(float)
    ny, nx = field.shape
    yy, xx = np.mgrid[:ny, :nx]
    say('True field %s: median %.3g cm^-2; one pixel of 1e21 cm^-2 = %.3g Msun'
        % (os.path.basename(a.field), np.nanmedian(field), 1e21 * MPIX))
    for run in a.runs:
        d0 = os.path.join(paths.INJECTION_DIR, run)
        tr = [l.split() for l in open(glob.glob(os.path.join(d0, '*_truth.txt'))[0])
              if l.strip() and l[0] != '#']
        tx = np.array([float(f[2]) for f in tr]); ty = np.array([float(f[3]) for f in tr])
        mbe = np.array([float(f[8]) for f in tr]); ratio = np.array([float(f[12]) for f in tr])
        for ex in ('getsf_uncorrected', 'getsf_hicorrected'):
            dd = os.path.join(d0, ex)
            cats = [os.path.join(dd, 'Aquila.s.sources.ok.cat'), os.path.join(dd, 'Aquila.s.sources.ok.add.cat')]
            if not all(os.path.exists(c) for c in cats):
                continue
            tab, _ = mc.correct_cloud(cats, DIST)
            t = GetsfTable(cats[0])
            cc = lambda n: np.asarray(t.col(n), float).reshape(t.nrows, -1)[:, 0]
            idx = {int(n): i for i, n in enumerate(cc('NO'))}
            xs, ys = cc('XCO_P'), cc('YCO_P')
            fa, fb, msd = cc('FOOA03'), cc('FOOB03'), cc('FXT_ALT03')
            rows = []
            for i, no in enumerate(tab['NO']):
                j = idx.get(int(no))
                if j is None:
                    continue
                dist = np.hypot(tx - xs[j], ty - ys[j]); k = int(np.argmin(dist))
                if dist[k] >= MATCH:
                    continue
                rf = np.sqrt(fa[j] * fb[j]) / 2 / PIX              # footprint radius, pixels
                cx, cy = xs[j] - 1, ys[j] - 1                       # 0-based
                h = int(np.ceil(rf + 3))
                y0, y1 = max(0, int(cy) - h), min(ny, int(cy) + h + 2)
                x0, x1 = max(0, int(cx) - h), min(nx, int(cx) + h + 2)
                sub = field[y0:y1, x0:x1]
                r = np.hypot(xx[y0:y1, x0:x1] - cx, yy[y0:y1, x0:x1] - cy)
                inn = r <= rf
                ring = (r > rf) & (r <= rf + 2)
                if inn.sum() < 3 or ring.sum() < 8:
                    continue
                b_in, b_edge = np.nanmean(sub[inn]), np.nanmean(sub[ring])
                dm = (b_in - b_edge) * inn.sum() * MPIX
                dg = (b_in - tab['sigma'][i]) * inn.sum() * MPIX     # getsf background error as a mass
                rows.append((mbe[k], msd[j], tab['M_init'][i], tab['M_corr'][i], dm, b_in, b_edge,
                             ratio[k], rf * PIX, dg))
            R = np.array(rows)
            M, Msd, Mi, M4, dM = R[:, 0], R[:, 1], R[:, 2], R[:, 3], R[:, 4]
            say('\n%s, %s: %d cores with a corrected mass' % (run, ex.replace('getsf_', ''), len(R)))
            say('  footprint radius (arcsec): median %.1f;  true background inside / at the edge:'
                ' median %.3f (10th %.3f, 90th %.3f)' % (np.median(R[:, 8]), np.median(R[:, 5] / R[:, 6]),
                                                       *np.percentile(R[:, 5] / R[:, 6], [10, 90])))
            say('  background-shape mass dM / M_BE: median %+.3f, 10th %+.3f, 90th %+.3f;'
                ' |dM| > 20%% of M_BE for %.0f%% of the cores'
                % (np.median(dM / M), *np.percentile(dM / M, [10, 90]), 100 * np.mean(np.abs(dM / M) > 0.2)))
            for nm, m in (('surface density mass', Msd), ('reported M_INIT', Mi), ('four observables', M4)):
                lr = np.log10(m / M)
                ok = np.isfinite(lr)
                rho = spearmanr(lr[ok], (dM / M)[ok])[0]
                say('  %-22s / M_BE: %s' % (nm, stats(m / M)))
                say('  %-22s rank correlation of log(M/M_BE) with dM/M_BE: %+.2f' % ('', rho))
            dG = R[:, 9]
            say('  getsf background error as a mass dG = (B_in - B_getsf) x footprint, / M_BE: median %+.3f,'
                ' 10th %+.3f, 90th %+.3f; |dG| > 20%% of M_BE for %.0f%%'
                % (np.median(dG / M), *np.percentile(dG / M, [10, 90]), 100 * np.mean(np.abs(dG / M) > 0.2)))
            lr = np.log10(Msd / M); ok = np.isfinite(lr)
            say('  rank correlation of log(M_SD/M_BE) with dG/M_BE: %+.2f' % spearmanr(lr[ok], (dG / M)[ok])[0])
            say('  surface density mass with dG removed / M_BE: %s' % stats((Msd - dG) / M))
            # removing the background-shape error from the surface density mass
            corr = (Msd - dM) / M
            say('  surface density mass with dM removed / M_BE: %s' % stats(corr))
            for lo, hi in ((0.5, 1), (1, 2), (2, 3.01)):
                m = (R[:, 7] >= lo) & (R[:, 7] < hi)
                say('    peak ratio %3.1f-%-4.1f n %3d: |dM|/M_BE median %.3f;  M_SD/M_BE scatter %.2f -> %.2f'
                    ' with dM removed' % (lo, hi, m.sum(), np.median(np.abs(dM[m] / M[m])),
                                          10 ** np.log10((Msd / M)[m][(Msd / M)[m] > 0]).std(),
                                          10 ** np.log10(corr[m][corr[m] > 0]).std()))
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
