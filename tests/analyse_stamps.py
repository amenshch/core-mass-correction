#!/usr/bin/env python3
"""
analyse_stamps.py -- analysis of the getsf extractions of grid models in their
own stamps (grid/getsf_stamps.py): the observables measured by getsf on the
13.5" surface density (uncorrected and hicorrected) against those of the grid
recovery tables and the true model properties.

For every node with harvested catalogs, the source of the stamp is the one with
the highest PEAK_SRC; its observables (as in the pipeline, band 01):
    Sigma  = PEAK_BGF               background surface density at the peak
    zeta   = PEAK_SRC / (FXT_BST / A), A = pi FOOA FOOB / 4
    phi    = sqrt(FOOA FOOB) / sqrt(AFWHM BFWHM)
    theta  = sqrt(FOOA FOOB) / 2     footprint radius (arcsec)
    w      = sqrt(AFWHM BFWHM)       measured width (arcsec)
    M_SD   = FXT_ALT                 mass in the surface density image (Msun)
The grid recovery tables tabulate each node at a series of trial footprint radii
phi w / 2; the sample whose radius is closest to theta is compared.
Truth: M_BE, SD_emb (catalog), the volume density half-maximum width h
(FWHM_pc of bes_grid_final3.txt), and the half-maximum width H of the true
unconvolved surface density (true_sizes_final3.txt).

Usage:
    python3 tests/analyse_stamps.py [--dir data/grid/stamps_pilot] [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'method'))
sys.path.insert(0, os.path.join(_here, '..', 'inject'))
sys.path.insert(0, _here)
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402
from inject_simsky import read_catalog                 # noqa: E402
from size_deconv_v7 import read_grid                   # noqa: E402

BEAM = 13.5
SC = 206264.806 / 260.0
OUT = []


def say(s=''):
    OUT.append(s)
    print(s, flush=True)


def st(label, r):
    r = np.asarray(r, float)
    g = np.isfinite(r) & (r > 0)
    if g.sum() < 3:
        say('    %-34s too few (%d)' % (label, g.sum()))
        return
    lr = np.log10(r[g])
    say('    %-34s n %3d  median %6.3f  10th %6.3f  90th %6.3f  scatter %5.2f  median|log| %.3f'
        % (label, g.sum(), np.median(r[g]), *np.percentile(r[g], [10, 90]), 10 ** lr.std(),
           np.median(np.abs(lr))))


def stamp_row(path):
    try:
        t = GetsfTable(path + '.ok.cat')
    except ValueError:                       # catalog without sources
        return None
    a = GetsfTable(path + '.ok.add.cat') if os.path.exists(path + '.ok.add.cat') else None
    col = lambda tb, n: np.asarray(tb.col(n), float).reshape(tb.nrows, -1)[:, 0]
    get = lambda n: col(a, n) if (a is not None and n in a.names) else col(t, n)
    if t.nrows == 0:
        return None
    ps = get('PEAK_SRC01')
    i = int(np.nanargmax(ps))
    fa, fb, aw, bw = col(t, 'FOOA01')[i], col(t, 'FOOB01')[i], col(t, 'AFWHM01')[i], col(t, 'BFWHM01')[i]
    A = np.pi * fa * fb / 4
    return dict(n=t.nrows, Sigma=get('PEAK_BGF01')[i], zeta=ps[i] / (col(t, 'FXT_BST01')[i] / A),
                phi=np.sqrt(fa * fb) / np.sqrt(aw * bw), theta=np.sqrt(fa * fb) / 2, w=np.sqrt(aw * bw),
                msd=col(t, 'FXT_ALT01')[i])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=os.path.join(paths.REPO, 'data', 'grid', 'stamps_pilot'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    cat = read_catalog(paths.GRID_CATALOG)
    ci = {t: i for i, t in enumerate(cat['tag'])}
    G3 = read_grid(os.path.join(paths.REPO, 'data', 'grid', 'bes_grid_final3.txt'))
    TS = {}
    for l in open(os.path.join(paths.REPO, 'data', 'grid', 'true_sizes_final3.txt')):
        if l.strip() and l[0] != '#':
            f = l.split(); TS[(int(f[0]), int(f[1]), int(f[2]))] = (float(f[3]), int(f[8]))
    S = mc.build_recovery_samples(paths.GRID_CATALOG, paths.GRID_RECTAB)
    nd = np.asarray(S['node'])
    gx = {k: np.asarray(S[k], float) for k in ('sig', 'conc', 'cfoot', 'w_sd', 'mrec')}
    gr = gx['cfoot'] * gx['w_sd'] / 2

    tags = sorted(set(os.path.basename(p).split('_r')[0] for p in glob.glob(os.path.join(a.dir, '*.ok.cat'))))
    sk = os.path.join(a.dir, 'skipped_faint.txt')
    nskip = sum(1 for l in open(sk) if l.strip()) if os.path.exists(sk) else 0
    say('Stamp extractions in %s: %d nodes harvested, %d skipped as too faint' % (a.dir, len(tags), nskip))
    rows = {'uncorrected': [], 'hicorrected': []}
    nodet = {'uncorrected': [], 'hicorrected': []}
    for tg in tags:
        i, j, k = (int(v) for v in tg.split('_'))
        key = 'i%02dj%02dk%02d' % (i, j, k)
        c = ci[key]
        m = (nd[:, 0] == i) & (nd[:, 1] == j) & (nd[:, 2] == k)
        for ver in rows:
            p = os.path.join(a.dir, '%s_r1_%s' % (tg, ver))
            if not os.path.exists(p + '.ok.cat'):
                continue
            s = stamp_row(p)
            if s is None:
                nodet[ver].append(tg); continue
            g = None
            if m.any():
                jj = np.where(m)[0][np.argmin(np.abs(gr[m] - s['theta']))]
                g = {kk: v[jj] for kk, v in gx.items()}; g['r'] = gr[jj]
            h = G3[(i, j, k)]['FWHM_pc'] * SC if (i, j, k) in G3 else np.nan
            rows[ver].append(dict(tag=tg, s=s, g=g, mbe=cat['M_BE'][c], sde=cat['SD_emb'][c],
                                  rbe=cat['R_BE_as'][c], fwm=cat['FWHMSDbsl'][c], h=h,
                                  H=TS.get((i, j, k), (np.nan, 0))[0], X=None))
    for ver, R in rows.items():
        say('\n%s: %d nodes with a source; %d without any source %s'
            % (ver, len(R), len(nodet[ver]), ' '.join(nodet[ver])))
        if not R:
            continue
        say('  sources per stamp: median %d, max %d' % (np.median([r['s']['n'] for r in R]),
                                                        max(r['s']['n'] for r in R)))
        q = lambda f: np.array([f(r) for r in R], float)
        say('  getsf in the stamp / grid recovery tables (sample with the closest footprint radius):')
        st('background Sigma / grid', q(lambda r: r['s']['Sigma'] / r['g']['sig'] if r['g'] else np.nan))
        st('concentration zeta / grid', q(lambda r: r['s']['zeta'] / r['g']['conc'] if r['g'] else np.nan))
        st('footprint factor phi / grid', q(lambda r: r['s']['phi'] / r['g']['cfoot'] if r['g'] else np.nan))
        st('width w / grid', q(lambda r: r['s']['w'] / r['g']['w_sd'] if r['g'] else np.nan))
        st('footprint radius / closest grid r', q(lambda r: r['s']['theta'] / r['g']['r'] if r['g'] else np.nan))
        say('  getsf in the stamp against the truth:')
        st('background Sigma / SD_emb', q(lambda r: r['s']['Sigma'] / r['sde']))
        st('width w / FWHMSDbsl (true, 13.5")', q(lambda r: r['s']['w'] / r['fwm']))
        st('footprint radius / R_BE', q(lambda r: r['s']['theta'] / r['rbe']))
        st('surface density mass / M_BE', q(lambda r: r['s']['msd'] / r['mbe']))
        st('width w / h (volume density)', q(lambda r: r['s']['w'] / r['h']))
        st('Gaussian deconvolution / h', q(lambda r: np.sqrt(max(r['s']['w'] ** 2 - BEAM ** 2, 0)) / r['h']))
    # pairwise
    U = {r['tag']: r for r in rows['uncorrected']}; H = {r['tag']: r for r in rows['hicorrected']}
    both = sorted(set(U) & set(H))
    if both:
        say('\nNodes with a source in both versions: %d; hicorrected / uncorrected:' % len(both))
        for nm in ('Sigma', 'zeta', 'phi', 'theta', 'w', 'msd'):
            st(nm, np.array([H[t]['s'][nm] / U[t]['s'][nm] for t in both]))
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
