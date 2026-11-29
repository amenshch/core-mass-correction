#!/usr/bin/env python3
"""
diagnose_injection_hires.py -- diagnostics of the injection test of the surface
density correction (companion of analyse_injection_hires.py).

Three questions are addressed for each of the two extractions (uncorrected
and hicorrected 13.5 arcsec surface density band):

  1. Detection.  Which injected cores are detected (an extracted source within
     MATCH_PIX pixels)?  The detected fraction is tabulated in bins of the true
     mass M_BE, of the true peak ratio (peak excess surface density of the model
     divided by the local surface density of the real field where it was
     placed), of that local surface density, of the true size FWHM_SD, and of
     the distance to the nearest other injected core and to the nearest real
     source of the sub-field extraction.

  2. Selection.  For detected cores without a corrected mass, which criterion
     of the pipeline (source_mask) rejected them?

  3. Mass error.  For cores with a corrected mass, the Spearman rank
     correlations of log(M_corr/M_BE) with the ratios of measured to true
     quantities (size, background surface density) and with the true values.

Usage:
    python3 tests/diagnose_injection_hires.py [--dir data/injections/261128_hires_s2030] [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np
from scipy.stats import spearmanr

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'method'))
sys.path.insert(0, _here)
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402
from analyse_injection_hires import read_truth, col    # noqa: E402

DIST = 260.0
MATCH_PIX = 5.0
PIX_AS = 3.0
RUNS = [('uncorrected', 'getsf_uncorrected'), ('hicorrected', 'getsf_hicorrected')]
OUT = []


def say(s=''):
    OUT.append(s)
    print(s)


def grid_peak_exc():
    """Peak excess surface density (cm^-2) of each grid node, keyed by iXXjYYkZZ."""
    out = {}
    for ln in open(os.path.join(paths.REPO, 'data', 'grid', 'bes_grid_final3.txt')):
        f = ln.split()
        if not f or not f[0].isdigit():
            continue
        out['i%02dj%02dk%02d' % (int(f[1]), int(f[2]), int(f[3]))] = float(f[10])
    return out


def nearest(xa, ya, xb, yb, same=False):
    d = np.hypot(xa[:, None] - xb[None, :], ya[:, None] - yb[None, :])
    if same:
        np.fill_diagonal(d, np.inf)
    return d.min(1), d.argmin(1)


def frac_table(name, v, det, edges, fmt):
    say('  detected fraction versus %s' % name)
    say('    %-22s %6s %6s %9s' % ('bin', 'cores', 'found', 'fraction'))
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (v >= lo) & (v < hi)
        if m.sum():
            say('    %-22s %6d %6d %8.0f%%' % ((fmt % lo) + ' - ' + (fmt % hi), m.sum(),
                                            det[m].sum(), 100 * det[m].mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=os.path.join(paths.INJECTION_DIR, '261128_hires_s2030'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    truth = read_truth(glob.glob(os.path.join(a.dir, '*', '*_truth.txt'))[0])
    pk = grid_peak_exc()
    tx = np.array([r['x'] for r in truth]); ty = np.array([r['y'] for r in truth])
    mbe = np.array([r['mbe'] for r in truth]); lsig = np.array([r['sigma'] for r in truth])
    fw = np.array([r['fwhm'] for r in truth])
    ratio = np.array([pk.get(r['tag'], np.nan) for r in truth]) / lsig
    dinj, _ = nearest(tx, ty, tx, ty, same=True)
    sub = GetsfTable(os.path.join(paths.SUBFIELD_DIR, 'hicorrected', 'Aquila.s.sources.ok.cat'))
    sx, sy = col(sub, 'XCO_P'), col(sub, 'YCO_P')
    dreal, _ = nearest(tx, ty, sx, sy)
    say('Diagnostics of the injection test: %s' % a.dir)
    say('%d injected cores; %d real sources in the hicorrected sub-field extraction'
        % (len(truth), len(sx)))
    say('true peak ratio = peak excess surface density of the model / local surface density'
        ' of the real field at its position (%d nodes without a value)' % np.isnan(ratio).sum())

    for label, subdir in RUNS:
        cats = [os.path.join(a.dir, subdir, 'Aquila.s.sources.ok.cat'),
                os.path.join(a.dir, subdir, 'Aquila.s.sources.ok.add.cat')]
        t = GetsfTable(cats[0])
        x, y, no = col(t, 'XCO_P'), col(t, 'YCO_P'), col(t, 'NO').astype(int)
        dsrc, jsrc = nearest(tx, ty, x, y)
        det = dsrc < MATCH_PIX
        # real sources re-extracted: extracted sources within MATCH_PIX of a sub-field source
        dre, _ = nearest(x, y, sx, sy)
        say('')
        say('=' * 78)
        say('%s: %d extracted sources; %d coincide with real sub-field sources;'
            ' %d detected injected cores' % (label, len(x), (dre < MATCH_PIX).sum(), det.sum()))
        say('=' * 78)
        say('1. Detection')
        frac_table('true mass M_BE (Msun)', mbe, det, [0, 0.1, 0.3, 1, 3, 10, 100], '%g')
        frac_table('true peak ratio', ratio, det, [0, 0.1, 0.2, 0.5, 1, 2, 5, 1e3], '%g')
        frac_table('local surface density (cm^-2)', lsig, det, [0, 5e21, 1e22, 2e22, 4e22, 8e22, 1e24], '%.0e')
        frac_table('true size FWHM_SD (arcsec)', fw, det, [0, 20, 30, 40, 50, 80], '%g')
        frac_table('distance to nearest other injected core (arcsec)', dinj * PIX_AS, det,
                   [0, 30, 45, 60, 90, 1e4], '%g')
        frac_table('distance to nearest real source (arcsec)', dreal * PIX_AS, det,
                   [0, 30, 45, 60, 90, 1e4], '%g')

        say('2. Selection of detected cores by the pipeline (source_mask)')
        mc.load_getsf._dist = DIST
        g = mc.load_getsf(cats)
        k = {int(n): i for i, n in enumerate(g['NO'])}
        idx = np.array([k.get(int(no[jsrc[j]]), -1) for j in np.where(det)[0]])
        idx = idx[idx >= 0]
        tests = [('mass > 0', g['mass'][idx] > 0), ('background > 0', g['Nbg'][idx] > 0),
                 ('peak > 0', g['peak'][idx] > 0),
                 ('concentration finite > 0', np.isfinite(g['conc'][idx]) & (g['conc'][idx] > 0)),
                 ('footprint factor finite > 0', np.isfinite(g['rfoot'][idx]) & (g['rfoot'][idx] > 0)),
                 ('SED QUALITY ok', np.asarray(g['quality'])[idx] == 'ok')]
        say('    %d detected cores in the catalog; %d pass all criteria'
            % (len(idx), np.all([m for _, m in tests], 0).sum()))
        for nm, m in tests:
            say('    fails %-28s %4d' % (nm, (~m).sum()))
        q = np.asarray(g['quality'])[idx]
        u, c = np.unique(q, return_counts=True)
        say('    QUALITY values: ' + ', '.join('%s %d' % z for z in zip(u, c)))

        say('3. Mass error of cores with a corrected mass: Spearman rank correlation of'
            ' log10(M_corr/M_BE) (four observables)')
        tab, _ = mc.correct_cloud(cats, DIST)
        tno = {int(n): i for i, n in enumerate(tab['NO'])}
        aw = {int(n): v for n, v in zip(no, col(t, 'AFWHM03'))}
        rows = []
        for j in np.where(det)[0]:
            n = int(no[jsrc[j]])
            if n in tno:
                i = tno[n]
                rows.append([tab['M_corr'][i] / mbe[j], tab['M_init'][i] / mbe[j],
                             aw[n] / fw[j], tab['sigma'][i] / truth[j]['sd_emb'],
                             tab['sigma'][i] / lsig[j], mbe[j], ratio[j], fw[j], tab['rfoot'][i]])
        R = np.array(rows)
        lr = np.log10(R[:, 0])
        names = ['M_init/M_BE', 'measured/true size', 'measured background/SD_emb',
                 'measured background/local surface density', 'true mass M_BE',
                 'true peak ratio', 'true size FWHM_SD', 'footprint factor']
        for c, nm in enumerate(names, start=1):
            ok = np.isfinite(R[:, c]) & (R[:, c] > 0)
            rho, p = spearmanr(lr[ok], R[ok, c])
            say('    %-44s median %7.3g   rho %+.2f  p %.2g' % (nm, np.median(R[ok, c]), rho, p))
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
