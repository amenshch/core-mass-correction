#!/usr/bin/env python3
"""
size_deconv_v7.py -- the size tests of chat 14 (size_deconv.py, size_inversion.py)
repeated with pipeline version 7, the opacity-corrected grid tables (260908),
and the injections into the simulated star-forming region, extracted with
uncorrected and hicorrected hires surface densities.

True sizes of a grid node (bes_grid_final3.txt):
    h      half-maximum width of the volume density profile (axis FWHM_pc),
    R_BE   truncation radius of the Bonnor-Ebert sphere,
both in arcseconds at the grid distance of 260 pc.

Estimators, all from observed quantities on the 13.5" surface density band
(Sigma, zeta, phi, footprint radius r_as, measured width w):
    w, undeconvolved;  Gaussian deconvolution sqrt(w^2 - O^2);
    grid inversion (LocalLinear on log Sigma, zeta, phi, r_as, w), validated by
    withholding one node at a time; for R_BE also r_as, w/2 and half the
    Gaussian-deconvolved width.
Ratios estimate/truth are summarized overall and in bins of the resolvedness
w/O.

Usage:
    python3 tests/size_deconv_v7.py [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'method'))
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402

lg = np.log10
BEAM, DIST, MATCH = 13.5, 260.0, 5.0
SC = 206264.806 / mc.GRID_DISTANCE_PC
RUNS = [('261129_simsky_s3001', 'strong noise'), ('261130_simsky_s3001_a2', 'realistic noise')]
EXTR = ['getsf_uncorrected', 'getsf_hicorrected']
RBINS = [(1.0, 1.3), (1.3, 2.0), (2.0, 4.0), (4.0, 1e9)]
OUT = []


def say(s=''):
    OUT.append(s)
    print(s, flush=True)


def read_grid(p):
    rows = [l.split() for l in open(p) if l.strip()]
    c = {n: i for i, n in enumerate(rows[0])}
    out = {}
    for r in rows[1:]:
        d = {}
        for n, i in c.items():
            try:
                d[n] = float(r[i])
            except ValueError:
                d[n] = np.nan
        out[(int(r[c['i']]), int(r[c['j']]), int(r[c['k']]))] = d
    return out


def q(label, ratio):
    g = np.isfinite(ratio) & (ratio > 0)
    if g.sum() < 5:
        say('     %-38s too few (%d)' % (label, g.sum()))
        return
    lr = lg(ratio[g])
    say('     %-38s n=%5d  median %6.3f  scatter %5.2f  within 1.5x %3.0f%%  typical error %6.3f dex'
        % (label, int(g.sum()), np.median(ratio[g]), 10 ** lr.std(),
           100 * np.mean((ratio[g] > 1 / 1.5) & (ratio[g] < 1.5)), np.median(np.abs(lr))))


def report(w, est_h, h_true, est_r, r_true, r_as):
    dec = np.sqrt(np.clip(w ** 2 - BEAM ** 2, 0, None))
    say('   volume density width h (true median %.1f"):' % np.median(h_true))
    q('measured width, undeconvolved', w / h_true)
    q('Gaussian deconvolution', dec / h_true)
    q('grid inversion', est_h / h_true)
    say('   truncation radius R_BE (true median %.1f"):' % np.median(r_true))
    q('footprint radius', r_as / r_true)
    q('half the measured width', 0.5 * w / r_true)
    q('half the Gaussian-deconvolved width', 0.5 * dec / r_true)
    q('grid inversion', est_r / r_true)
    say('   by resolvedness w/O (h: Gaussian deconvolution | grid inversion):')
    R = w / BEAM
    for lo, hi in RBINS:
        m = (R >= lo) & (R < hi)
        if m.sum() < 5:
            continue
        rd, rg = dec[m] / h_true[m], est_h[m] / h_true[m]
        f = lambda r: '%6.3f %6.3f dex' % (np.median(r[r > 0]) if (r > 0).any() else np.nan,
                                           np.median(np.abs(lg(r[r > 0]))) if (r > 0).any() else np.nan)
        say('     %4.1f-%-5s n=%5d  Gaussian %s | grid %s'
            % (lo, ('%.1f' % hi) if hi < 1e8 else 'inf', m.sum(), f(rd), f(rg)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    S = mc.build_recovery_samples(paths.GRID_CATALOG, paths.GRID_RECTAB)
    ok = np.isfinite(S['rbe_pc']) & (S['rbe_pc'] > 0)
    w = S['w_sd'][ok]; phi = S['cfoot'][ok]; r_as = phi * w / 2.0
    node = np.asarray(S['node'])[ok]
    key = node[:, 0] * 100000 + node[:, 1] * 1000 + node[:, 2]
    G3 = read_grid(os.path.join(paths.REPO, 'data', 'grid', 'bes_grid_final3.txt'))
    h_true = np.array([G3[tuple(n)]['FWHM_pc'] * SC if tuple(n) in G3 else np.nan for n in node])
    r_true = S['rbe_pc'][ok] * SC
    X = np.column_stack([lg(S['sig'][ok]), lg(S['conc'][ok]), lg(phi), lg(r_as), lg(w)])
    g = np.all(np.isfinite(X), axis=1) & np.isfinite(h_true) & (h_true > 0)
    X, key, h_true, r_true, w, r_as = X[g], key[g], h_true[g], r_true[g], w[g], r_as[g]
    say('Grid (opacity-corrected tables): %d samples on %d nodes; true h median %.1f", R_BE median %.1f"'
        % (len(key), len(np.unique(key)), np.median(h_true), np.median(r_true)))
    ph = np.full(len(key), np.nan); pr = np.full(len(key), np.nan)
    for k in np.unique(key):
        o = key == k
        ph[o] = mc.LocalLinear(X[~o], lg(h_true[~o]))(X[o])
        pr[o] = mc.LocalLinear(X[~o], lg(r_true[~o]))(X[o])
    say('\n1. Grid test, one node withheld at a time')
    report(w, 10 ** ph, h_true, 10 ** pr, r_true, r_as)

    est_h = mc.LocalLinear(X, lg(h_true)); est_r = mc.LocalLinear(X, lg(r_true))
    say('\n2. Injections into the simulated star-forming region (getsf extractions)')
    for run, desc in RUNS:
        d0 = os.path.join(paths.INJECTION_DIR, run)
        trp = glob.glob(os.path.join(d0, '*_truth.txt'))
        if not trp:
            continue
        tr = []
        for ln in open(trp[0]):
            if ln.strip() and ln.lstrip()[0] != '#':
                f = ln.split(); tg = f[1]
                tr.append((float(f[2]), float(f[3]), (int(tg[1:3]), int(tg[4:6]), int(tg[7:9])), float(f[9])))
        tx = np.array([t[0] for t in tr]); ty = np.array([t[1] for t in tr])
        for ex in EXTR:
            d = os.path.join(d0, ex)
            cats = [os.path.join(d, 'Aquila.s.sources.ok.cat'), os.path.join(d, 'Aquila.s.sources.ok.add.cat')]
            if not all(os.path.exists(c) for c in cats):
                continue
            tab, _ = mc.correct_cloud(cats, DIST)
            t = GetsfTable(cats[0])
            cc = lambda n: np.asarray(t.col(n), float).reshape(t.nrows, -1)[:, 0]
            idx = {int(n): i for i, n in enumerate(cc('NO'))}
            xs, ys, aSD = cc('XCO_P'), cc('YCO_P'), cc('AFWHM03')
            rows = []
            for i, no in enumerate(tab['NO']):
                j = idx.get(int(no))
                if j is None:
                    continue
                dd = np.hypot(tx - xs[j], ty - ys[j]); k = int(np.argmin(dd))
                if dd[k] >= MATCH or tr[k][2] not in G3:
                    continue
                gg = G3[tr[k][2]]
                rows.append((tab['sigma'][i], tab['conc'][i], tab['rfoot'][i], tab['foot_as'][i], aSD[j],
                             gg['FWHM_pc'] * SC, tr[k][3]))
            D = np.array(rows)
            Q = np.column_stack([lg(D[:, 0]), lg(D[:, 1]), lg(D[:, 2]), lg(D[:, 3]), lg(D[:, 4])])
            v = np.all(np.isfinite(Q), axis=1) & (D[:, 5] > 0)
            Q, D = Q[v], D[v]
            say('\n  %s (%s), %s: %d sources' % (run, desc, ex.replace('getsf_', ''), len(D)))
            report(D[:, 4], 10 ** est_h(Q), D[:, 5], 10 ** est_r(Q), D[:, 6], D[:, 3])
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
