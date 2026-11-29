#!/usr/bin/env python3
"""
analyse_injection_hires.py -- the injection test of the surface density
correction: one injected field, extracted twice by getsf, with the 13.5 arcsec
surface density band taken either from the hires image of the injected field
(uncorrected) or from the same image corrected by hicorrect inside hires
(hicorrected).  All other inputs of the two extractions are identical.

Each recovered source is matched to its injected core by position (within
MATCH_PIX pixels); its reported mass, and the masses corrected by pipeline
version 7 (four and three observables), are compared with the true
Bonnor-Ebert mass M_BE of the truth table.  The cores recovered in BOTH
extractions are also compared pairwise.

Usage:
    python3 tests/analyse_injection_hires.py [--dir data/injections/261128_hires_s2030]
                                             [--target inject/joint_target_Aquila_hicorrected.txt]
                                             [--out FILE]
"""
import argparse
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..', 'method'))
import mass_correction_pipeline_7 as mc                # noqa: E402
import paths                                           # noqa: E402
from getsf_columns import GetsfTable                   # noqa: E402
from scipy.stats import ks_2samp, wilcoxon             # noqa: E402

DIST = 260.0
MATCH_PIX = 5.0          # 15 arcsec on 3 arcsec pixels
RUNS = [('uncorrected', 'getsf_uncorrected'), ('hicorrected', 'getsf_hicorrected')]
OUT = []


def say(s=''):
    OUT.append(s)
    print(s)


def read_truth(path):
    out = []
    for ln in open(path):
        if not ln.strip() or ln.lstrip()[0] in '#!':
            continue
        f = ln.split()
        out.append(dict(id=int(f[0]), tag=f[1], x=float(f[2]), y=float(f[3]),
                        sigma=float(f[4]), sd_emb=float(f[5]), mbe=float(f[8]),
                        fwhm=float(f[10])))
    return out


def col(t, name):
    v = np.asarray(t.col(name), float)
    return v if len(v) == t.nrows else v.reshape(t.nrows, -1)[:, 0]


def sd_band(t):
    """Band number of the 13.5 arcsec surface density (161) entry: these
    extractions use the bands 070, 160, 161, 250, 350, 500, so it is 03."""
    return '03'


def analyse(run_dir, label, truth, target):
    cats = [os.path.join(run_dir, 'Aquila.s.sources.ok.cat'),
            os.path.join(run_dir, 'Aquila.s.sources.ok.add.cat')]
    table, _ = mc.correct_cloud(cats, DIST)
    table = {k: np.asarray(v) for k, v in table.items()}
    t = GetsfTable(cats[0])
    no_all = col(t, 'NO')
    pos = {int(n): (x, y) for n, x, y in zip(no_all, col(t, 'XCO_P'), col(t, 'YCO_P'))}
    size = {int(n): a for n, a in zip(no_all, col(t, 'AFWHM' + sd_band(t)))}
    tx = np.array([r['x'] for r in truth])
    ty = np.array([r['y'] for r in truth])

    # detections: all extracted sources (not only those with a corrected mass)
    det = {}
    for n, (x, y) in pos.items():
        d = np.hypot(tx - x, ty - y)
        j = int(np.argmin(d))
        if d[j] < MATCH_PIX and (j not in det or det[j][0] > d[j]):
            det[j] = (d[j], n)

    used = {}
    for i, no in enumerate(table['NO']):
        no = int(no)
        if no not in pos:
            continue
        x, y = pos[no]
        d = np.hypot(tx - x, ty - y)
        j = int(np.argmin(d))
        if d[j] < MATCH_PIX and (j not in used or used[j][0] > d[j]):
            used[j] = (d[j], i, no)
    g = mc.load_getsf(cats)
    cno = {int(n): k for k, n in enumerate(g['NO'])}
    rows = {}
    for j, (d, i, no) in used.items():
        k = cno.get(no)
        rows[j] = dict(mbe=truth[j]['mbe'], sd_emb=truth[j]['sd_emb'],
                       m_init=table['M_init'][i], m4=table['M_corr'][i],
                       m3=table['M_corr_3D'][i], c4=table['C_M'][i],
                       T=table['T_init'][i], in_dom=bool(table['IN_DOMAIN'][i]),
                       sigma=g['Nbg'][k] if k is not None else np.nan,
                       contrast=(1 + g['peak'][k] / g['Nbg'][k]) if k is not None and g['Nbg'][k] > 0 else np.nan,
                       afwhm=size.get(no, np.nan))
    say('=' * 78)
    say('%s: %d cores injected; %d detected (within %g pixels); %d with a corrected mass'
        % (label, len(truth), len(det), MATCH_PIX, len(rows)))
    say('=' * 78)
    if not rows:
        return rows
    R = list(rows.values())
    S = np.array([r['sigma'] for r in R]); C = np.array([r['contrast'] for r in R])
    A = np.array([r['afwhm'] for r in R]); M = np.array([r['m_init'] for r in R])
    E = np.array([r['sd_emb'] for r in R])
    Mt, St, Ct, At = target
    say('Recovered injected cores against the real target sources (medians; KS statistic D):')
    for nm, vi, vr in (('background Sigma (cm^-2)', S, St), ('contrast', C, Ct),
                       ('reported mass M_INIT (Msun)', M, Mt), ('size AFWHM (arcsec)', A, At)):
        ok = np.isfinite(vi) & (vi > 0)
        k = ks_2samp(np.log10(vi[ok]), np.log10(vr))
        say('  %-30s injected %9.4g   real %9.4g   D %.3f  p %.2g'
            % (nm, np.median(vi[ok]), np.median(vr), k.statistic, k.pvalue))
    ok = np.isfinite(S) & (S > 0)
    say('  measured background / true envelope surface density SD_emb: median %.3f'
        ' (10th %.3f, 90th %.3f)' % (np.median(S[ok] / E[ok]), *np.percentile(S[ok] / E[ok], [10, 90])))
    say('Ratio of mass to the true mass M_BE (scatter = 10**std(log10 ratio)):')
    a = np.array([[r['mbe'], r['m_init'], r['m3'], r['m4']] for r in R])
    dom = np.array([r['in_dom'] for r in R])
    for subset, m in (('all with a corrected mass', np.ones(len(a), bool)), ('inside the domain', dom)):
        say('  %s (n = %d)' % (subset, m.sum()))
        for nm, jj in (('uncorrected', 1), ('three observables', 2), ('four observables', 3)):
            r = a[m, jj] / a[m, 0]
            gg = np.isfinite(r) & (r > 0)
            lr = np.log10(r[gg])
            say('    %-20s n %4d  median %6.3f  10th %6.3f  90th %6.3f  scatter %5.2f'
                '  within 2x %4.0f%%  median|log| %.3f'
                % (nm, gg.sum(), np.median(r[gg]), *np.percentile(r[gg], [10, 90]),
                   10 ** lr.std(), 100 * np.mean((r[gg] > 0.5) & (r[gg] < 2)), np.median(np.abs(lr))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default=os.path.join(paths.INJECTION_DIR, '261128_hires_s2030'))
    ap.add_argument('--target', default=os.path.join(paths.REPO, 'inject',
                                                     'joint_target_Aquila_hicorrected.txt'))
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    mc.VERBOSE = 0
    tr = glob.glob(os.path.join(a.dir, '*', '*_truth.txt')) + glob.glob(os.path.join(a.dir, '*_truth.txt'))
    truth = read_truth(tr[0])
    d = np.loadtxt(a.target)
    target = (d[:, 0], d[:, 1], d[:, 2], d[:, 3])
    say('Injection test of the surface density correction: %s' % a.dir)
    say('truth table %s (%d cores); real target sources %d' % (os.path.basename(tr[0]), len(truth), len(d)))
    res = {lab: analyse(os.path.join(a.dir, sub), lab, truth, target) for lab, sub in RUNS}

    U, H = res['uncorrected'], res['hicorrected']
    both = sorted(set(U) & set(H))
    say('=' * 78)
    say('Cores with a corrected mass in BOTH extractions: %d' % len(both))
    say('=' * 78)
    if both:
        for nm, key in (('uncorrected M_INIT', 'm_init'), ('four observables', 'm4'),
                        ('three observables', 'm3')):
            ru = np.array([U[j][key] / U[j]['mbe'] for j in both])
            rh = np.array([H[j][key] / H[j]['mbe'] for j in both])
            ok = np.isfinite(ru) & np.isfinite(rh) & (ru > 0) & (rh > 0)
            lu, lh = np.log10(ru[ok]), np.log10(rh[ok])
            better = np.mean(np.abs(lh) < np.abs(lu))
            p = wilcoxon(np.abs(lh), np.abs(lu)).pvalue if ok.sum() > 10 else np.nan
            say('  %-20s M/M_BE median: uncorrected SD %.3f, hicorrected SD %.3f;  '
                'scatter %.2f -> %.2f;  median|log| %.3f -> %.3f;  closer to truth with hicorrected: %.0f%%  (p %.2g)'
                % (nm, np.median(ru[ok]), np.median(rh[ok]), 10 ** lu.std(), 10 ** lh.std(),
                   np.median(np.abs(lu)), np.median(np.abs(lh)), 100 * better, p))
        cu = np.array([U[j]['c4'] for j in both]); ch = np.array([H[j]['c4'] for j in both])
        mu = np.array([U[j]['m_init'] for j in both]); mh = np.array([H[j]['m_init'] for j in both])
        say('  ratio hicorrected/uncorrected: C_M median %.3f (10th %.3f, 90th %.3f);'
            ' M_INIT median %.3f (10th %.3f, 90th %.3f)'
            % (np.median(ch / cu), *np.percentile(ch / cu, [10, 90]),
               np.median(mh / mu), *np.percentile(mh / mu, [10, 90])))
    if a.out:
        open(a.out, 'w').write('\n'.join(OUT) + '\n')


if __name__ == '__main__':
    main()
