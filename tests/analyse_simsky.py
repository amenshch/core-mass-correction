#!/usr/bin/env python3
"""
analyse_simsky.py -- analysis of the injection test in the simulated star-forming
region (inject_simsky.py), for the extractions available among
getsf_uncorrected and getsf_hicorrected.

For each extraction:
  1. Detection: the fraction of injected cores with an extracted source within
     MATCH_PIX pixels, against the true mass, the true peak ratio, the true local
     background, and the true size.
  2. Selection: which criterion of the pipeline rejects the detected cores.
  3. Masses: the ratio of the mass integrated in the surface density image
     (FXT_ALT03, all detected cores) to the true mass M_BE; the masses of SED fits
     to the four bands 160-500 um and to the three SPIRE bands 250-500 um only
     (all detected cores, fitted as in the pipeline); and the ratios of the reported mass and of the masses corrected by
     pipeline version 7 (three and four observables) to the true mass M_BE and to
     the reported mass M_SED4bsl of the noiseless isolated model, and the measured
     background against the true local background.
  4. The Spearman rank correlations of log10(M_corr/M_BE) with the measured and
     true properties.
If both extractions exist, the cores with a corrected mass in both are compared
pairwise.

Usage:
    python3 tests/analyse_simsky.py [--dir data/injections/261129_simsky_s3001] [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np
from scipy.stats import spearmanr, wilcoxon

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, '..', 'method'))
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402

DIST = 260.0
MATCH_PIX = 5.0
RUNS = [('uncorrected', 'getsf_uncorrected'), ('hicorrected', 'getsf_hicorrected')]
OUT = []


def say(s=''):
    OUT.append(s)
    print(s)


def read_truth(path):
    names = ['id', 'tag', 'x', 'y', 'sigma', 'sd_emb', 'T', 'rho', 'mbe', 'rbe', 'fwhm',
             'scale', 'ratio', 'rloc', 'msed']
    out = []
    for ln in open(path):
        if not ln.strip() or ln.lstrip()[0] == '#':
            continue
        f = ln.split()
        r = dict(zip(names, f))
        for k in names:
            if k != 'tag':
                r[k] = float(r[k])
        out.append(r)
    return out


def col(t, name):
    v = np.asarray(t.col(name), float)
    return v if len(v) == t.nrows else v.reshape(t.nrows, -1)[:, 0]


def frac_table(name, v, det, edges, fmt):
    say('  detected fraction versus %s' % name)
    say('    %-24s %6s %6s %9s' % ('bin', 'cores', 'found', 'fraction'))
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (v >= lo) & (v < hi)
        if m.sum():
            say('    %-24s %6d %6d %8.0f%%' % ((fmt % lo) + ' - ' + (fmt % hi), m.sum(),
                                            det[m].sum(), 100 * det[m].mean()))


def stats(r):
    g = np.isfinite(r) & (r > 0)
    lr = np.log10(r[g])
    return ('n %4d  median %6.3f  10th %6.3f  90th %6.3f  scatter %5.2f  within 2x %4.0f%%  median|log| %.3f'
            % (g.sum(), np.median(r[g]), *np.percentile(r[g], [10, 90]), 10 ** lr.std(),
               100 * np.mean((r[g] > 0.5) & (r[g] < 2)), np.median(np.abs(lr))))


def analyse(run_dir, label, T):
    cats = [os.path.join(run_dir, 'Aquila.s.sources.ok.cat')]
    add = os.path.join(run_dir, 'Aquila.s.sources.ok.add.cat')
    if os.path.exists(add):
        cats.append(add)
    t = GetsfTable(cats[0])
    x, y, no = col(t, 'XCO_P'), col(t, 'YCO_P'), col(t, 'NO').astype(int)
    tx = np.array([r['x'] for r in T]); ty = np.array([r['y'] for r in T])
    d = np.hypot(tx[:, None] - x[None, :], ty[:, None] - y[None, :])
    jsrc = d.argmin(1); dmin = d.min(1)
    det = dmin < MATCH_PIX
    dsrc = d.min(0)
    say('=' * 78)
    say('%s: %d extracted sources, %d of them within %g pixels of an injected core;'
        ' %d of %d injected cores detected'
        % (label, len(x), (dsrc < MATCH_PIX).sum(), MATCH_PIX, det.sum(), len(T)))
    say('=' * 78)
    say('1. Detection')
    g = lambda k: np.array([r[k] for r in T])
    frac_table('true mass M_BE (Msun)', g('mbe'), det, [0.1, 0.3, 1, 3, 10, 40], '%g')
    frac_table('true peak ratio', g('ratio'), det, [0.5, 0.7, 1, 1.5, 2, 3.01], '%g')
    frac_table('true local background (cm^-2)', g('sigma'), det, [0, 3e21, 1e22, 2e22, 1e23], '%.0e')
    frac_table('true size FWHM_SD (arcsec)', g('fwhm'), det, [15, 20, 30, 40, 60, 80], '%g')

    say('2. Selection of the detected cores by the pipeline (source_mask)')
    mc.load_getsf._dist = DIST
    G = mc.load_getsf(cats)
    k = {int(n): i for i, n in enumerate(G['NO'])}
    idx = np.array([k.get(int(no[jsrc[j]]), -1) for j in np.where(det)[0]])
    idx = idx[idx >= 0]
    tests = [('mass > 0', G['mass'][idx] > 0), ('background > 0', G['Nbg'][idx] > 0),
             ('peak > 0', G['peak'][idx] > 0),
             ('concentration finite > 0', np.isfinite(G['conc'][idx]) & (G['conc'][idx] > 0)),
             ('footprint factor finite > 0', np.isfinite(G['rfoot'][idx]) & (G['rfoot'][idx] > 0)),
             ('SED QUALITY ok', np.asarray(G['quality'])[idx] == 'ok')]
    say('    %d detected cores in the catalog; %d pass all criteria'
        % (len(idx), np.all([m for _, m in tests], 0).sum()))
    for nm, m in tests:
        say('    fails %-28s %4d' % (nm, (~m).sum()))

    msd = col(t, 'FXT_ALT03')                  # mass from the 13.5" surface density image (Msun)
    sdm = np.array([msd[jsrc[j]] for j in np.where(det)[0]]) / g('mbe')[det]
    say('3. Mass from the surface density image (FXT_ALT03) / M_BE, all %d detected cores:' % det.sum())
    say('    ' + stats(sdm))
    jd = jsrc[det]
    FB = [('FXT_BST', 'F'), ('FXT_ERR', 'E'), ('FXP_BST', 'FP'), ('FXP_ERR', 'FPE'), ('SIGNM', 'S')]
    arr = {k: np.array([col(t, '%s%02d' % (c, b))[jd] for b in (2, 4, 5, 6)]).T for c, k in FB}
    fit4 = mc.sed_fit(arr['F'], arr['E'], arr['FP'], arr['FPE'], arr['S'], DIST)
    fp3 = arr['FP'].copy(); fp3[:, 0] = 0.0          # 160 um excluded: SPIRE bands only
    fit3 = mc.sed_fit(arr['F'], arr['E'], fp3, arr['FPE'], arr['S'], DIST)
    tmod = {r['tag']: None for r in T}
    for nm, ft in (('four bands 160-500 um', fit4), ('three SPIRE bands 250-500 um', fit3)):
        m = ft['mass'] / g('mbe')[det]
        ok = np.isfinite(m) & (ft['quality'] == 'ok')
        say('   SED mass / M_BE, %-30s fitted %3d, quality ok %3d:' % (nm, np.isfinite(m).sum(), ok.sum()))
        say('    all fitted: ' + stats(m))
        say('    quality ok: ' + stats(m[ok]))
        say('    fitted temperature (K): median %.2f (10th %.2f, 90th %.2f)'
            % (np.nanmedian(ft['temp']), *np.nanpercentile(ft['temp'], [10, 90])))
    tab, _ = mc.correct_cloud(cats, DIST)
    tno = {int(n): i for i, n in enumerate(tab['NO'])}
    aw = {int(n): v for n, v in zip(no, col(t, 'AFWHM03'))}
    rows = {}
    for j in np.where(det)[0]:
        n = int(no[jsrc[j]])
        if n in tno:
            i = tno[n]
            rows[j] = dict(msd=msd[jsrc[j]], mbe=T[j]['mbe'], msed=T[j]['msed'], m_init=tab['M_init'][i],
                           m4=tab['M_corr'][i], m3=tab['M_corr_3D'][i], c4=tab['C_M'][i],
                           bg=tab['sigma'][i], sigma=T[j]['sigma'], ratio=T[j]['ratio'],
                           fwhm=T[j]['fwhm'], afwhm=aw[n], rfoot=tab['rfoot'][i],
                           dom=bool(tab['IN_DOMAIN'][i]))
    say('   Masses of the %d cores with a corrected mass (%d inside the domain)'
        % (len(rows), sum(r['dom'] for r in rows.values())))
    if not rows:
        return rows
    R = list(rows.values())
    a = lambda kk: np.array([r[kk] for r in R])
    say('  measured background / true local background: ' + stats(a('bg') / a('sigma')))
    say('  measured size AFWHM / true size FWHM_SD:     ' + stats(a('afwhm') / a('fwhm')))
    say('  noiseless model mass M_SED4bsl / M_BE:       ' + stats(a('msed') / a('mbe')))
    for nm, kk in (('surface density mass', 'msd'), ('reported M_INIT', 'm_init'),
                   ('three observables', 'm3'), ('four observables', 'm4')):
        say('  %-20s / M_BE:      %s' % (nm, stats(a(kk) / a('mbe'))))
    for nm, kk in (('reported M_INIT', 'm_init'), ('four observables', 'm4')):
        say('  %-20s / M_SED4bsl: %s' % (nm, stats(a(kk) / a('msed'))))
    c = a('c4')
    say('  correction factor C_M: median %.3f, 10th %.3f, 90th %.3f' % (np.median(c), *np.percentile(c, [10, 90])))

    say('4. Spearman rank correlation of log10(M_corr/M_BE) (four observables) with:')
    lr = np.log10(a('m4') / a('mbe'))
    for nm, v in (('M_INIT/M_BE', a('m_init') / a('mbe')),
                  ('measured/true background', a('bg') / a('sigma')),
                  ('measured/true size', a('afwhm') / a('fwhm')),
                  ('true mass M_BE', a('mbe')), ('true peak ratio', a('ratio')),
                  ('true local background', a('sigma')), ('true size', a('fwhm')),
                  ('footprint factor', a('rfoot'))):
        ok = np.isfinite(v) & np.isfinite(lr)
        rho, p = spearmanr(lr[ok], v[ok])
        say('    %-28s median %8.3g   rho %+.2f  p %.2g' % (nm, np.median(v[ok]), rho, p))
    say('  four observables / M_BE in bins of the true peak ratio:')
    for lo, hi in ((0.5, 1), (1, 2), (2, 3.01)):
        m = (a('ratio') >= lo) & (a('ratio') < hi)
        if m.sum() > 2:
            say('    %4.1f - %4.1f: %s' % (lo, hi, stats(a('m4')[m] / a('mbe')[m])))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=os.path.join(paths.INJECTION_DIR, '261129_simsky_s3001'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    T = read_truth(glob.glob(os.path.join(a.dir, '*_truth.txt'))[0])
    say('Injection test in the simulated star-forming region: %s (%d cores)' % (a.dir, len(T)))
    res = {}
    for lab, sub in RUNS:
        p = os.path.join(a.dir, sub, 'Aquila.s.sources.ok.cat')
        if os.path.exists(p):
            res[lab] = analyse(os.path.join(a.dir, sub), lab, T)
        else:
            say('(%s: no catalog yet)' % lab)
    if len(res) == 2:
        U, H = res['uncorrected'], res['hicorrected']
        both = sorted(set(U) & set(H))
        say('=' * 78)
        say('Cores with a corrected mass in both extractions: %d' % len(both))
        for nm, kk in (('surface density mass', 'msd'), ('reported M_INIT', 'm_init'),
                       ('three observables', 'm3'), ('four observables', 'm4')):
            ru = np.array([U[j][kk] / U[j]['mbe'] for j in both])
            rh = np.array([H[j][kk] / H[j]['mbe'] for j in both])
            better = np.mean(np.abs(np.log10(rh)) < np.abs(np.log10(ru)))
            p = wilcoxon(np.abs(np.log10(rh)), np.abs(np.log10(ru))).pvalue if len(both) > 10 else np.nan
            say('  %-18s M/M_BE median %.3f -> %.3f; scatter %.2f -> %.2f; closer with hicorrected %.0f%% (p %.2g)'
                % (nm, np.median(ru), np.median(rh), 10 ** np.log10(ru).std(), 10 ** np.log10(rh).std(),
                   100 * better, p))
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
