#!/usr/bin/env python3
"""
hires_widening_bench.py -- broadening of the grid cores by hires, with the
fitted coarse temperatures (as in hires) and with the temperatures corrected
as hicorrect implies (Options.corrected_temperature).

For every selected node, the six intensity maps are built from the radial
profiles (hicorrect/hires_forward.py) and the Python hires
(hicorrect/hires_algorithm.py) is run in three variants:
  base     the fitted coarse temperatures, filtered (as in hires);
  base_pc  the same, then corrected pixel by pixel with the factor of
           hicorrect evaluated on the image of each resolution (as in the
           hicorrect paper);
  corr     the corrected coarse temperatures, filtered;
  corr_nf  the corrected coarse temperatures, not filtered;
  corr_sc  the fitted coarse temperatures not filtered, their correction
           (fitted minus corrected temperature) filtered;
  corr_fac the fitted coarse temperatures not filtered, every surface
           density multiplied by the factor image of its coarse fit (the
           method of the hires script);
each without noise and with correlated Gaussian noise added to the maps.

At every resolution O (8.4, 9.4, 13.5, 18.2, 24.9, 36.3") the true surface
density is convolved to O and compared with the hires surface density of the
same resolution.  In both images the core excess is the image minus the
median of an outer annulus (0.55 to 0.75 of the map half-size); the width is
the half-maximum width of the ring-averaged excess profile, the peak its
central ring value, and the sum the excess summed within twice the true
width.  Written per node, variant, noise and resolution: the true and hires
widths (arcsec) and the ratios of the widths, peaks and sums (hires/true).

Usage (in the repository root):
    python3 grid/hires_widening_bench.py [--nodes 150 | --nodes all] [--seed 1]
            [--jobs 4] [--out data/grid/hires_widening_bench.txt]
            [--noise 70:2.4,100:2.4,160:2.4,250:0.91,350:0.44,500:0.28]
The noise values are pixel standard deviations in MJy/sr; the correlation
lengths are the native map pixels (3.2, 3.2, 3.2, 6, 10, 14 arcsec).  A summary
of the medians is printed at the end and can be recomputed with --summary.
"""
import argparse
import os
import sys
import time
import warnings

import numpy as np
from scipy.ndimage import gaussian_filter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'hicorrect'))
import hires_forward as hf          # noqa: E402
import hires_algorithm as ha        # noqa: E402

GRID = os.path.join(ROOT, 'data', 'grid', 'bes_grid_final3.txt')
PROF = os.path.join(ROOT, 'data', 'grid', 'profiles_final3.txt.gz')
PIX = hf.PIX_ARCSEC
BEAMS = [float(b) for b in hf.BEAMS]
CORR = [3.2, 3.2, 3.2, 6.0, 10.0, 14.0]
WAVES = [70, 100, 160, 250, 350, 500]
VARIANTS = {'base': dict(),
            'base_pc': dict(),
            'corr': dict(corrected_temperature=True),
            'corr_nf': dict(corrected_temperature=True, smooth_temperature=False),
            'corr_sc': dict(corrected_temperature=True, smooth_temperature=False,
                            smooth_correction=True),
            'corr_fac': dict(corrected_factor=True, smooth_temperature=False)}
AS_PER_PC = 206264.806 / 260.0


def grid_nodes():
    """Non-hole nodes of the grid table: (ID, i, j, k, FWHM in arcsec)."""
    out = []
    for ln in open(GRID):
        w = ln.split()
        if not w or not w[0].isdigit():
            continue
        if w[13] != '0':
            continue
        out.append((int(w[0]), w[1], w[2], w[3], float(w[7]) * AS_PER_PC))
    return out


def half_width(prof):
    hm = prof[0] / 2.0
    k = np.where(prof < hm)[0]
    if prof[0] <= 0 or len(k) == 0 or k[0] == 0:
        return np.nan
    k = k[0]
    return 2.0 * PIX * (k - 1 + (prof[k - 1] - hm) / (prof[k - 1] - prof[k]))


def measure(img, true, r, ri, cnt):
    ann = (r > 0.55 * r.max()) & (r < 0.75 * r.max())
    t = true - np.median(true[ann])
    e = img - np.median(img[ann])
    pt = np.bincount(ri.ravel(), t.ravel()) / cnt
    pe = np.bincount(ri.ravel(), e.ravel()) / cnt
    wt, wh = half_width(pt), half_width(pe)
    if not np.isfinite(wt):
        return (np.nan,) * 5
    inner = r < 2.0 * wt
    st = t[inner].sum()
    return wt, wh, wh / wt, pe[0] / pt[0], e[inner].sum() / st if st > 0 else np.nan


def run_node(args):
    (nid, i, j, k, fwhm), noise, seed, prof = args
    warnings.simplefilter('ignore')
    node = hf.Node(nid, GRID, prof_table=prof)
    half = max(90.0, min(400.0, 6.0 * fwhm + 60.0))
    m = hf.build_maps(node, half_as=half)
    img = m['images']
    n = img.shape[-1]
    c = (n - 1) / 2.0
    y, x = np.mgrid[:n, :n]
    r = np.hypot(x - c, y - c) * PIX
    ri = np.floor(np.hypot(x - c, y - c) + 0.5).astype(int)
    cnt = np.bincount(ri.ravel())
    trues = [hf.gaussian_convolve(m['sigma_true'], b, PIX) for b in BEAMS]
    rng = np.random.default_rng([seed, nid])
    noisy = img.copy()
    for b, s in enumerate(noise):
        if s > 0:
            z = gaussian_filter(rng.standard_normal((n, n)), CORR[b] / 2.3548 / PIX)
            noisy[b] = img[b] + s * z / z.std()
    lines = []
    for vname, kw in VARIANTS.items():
        for nzname, maps in (('clean', img), ('noise', noisy)):
            try:
                _, out = ha.run_hires(maps, ha.Options(**kw), return_all=True)
                levels = out['levels']
            except Exception:
                levels = {}
            for b, beam in enumerate(BEAMS):
                if beam in levels and vname == 'base_pc':
                    lev = levels[beam]
                    v = measure(lev * ha.pixel_factor(lev), trues[b], r, ri, cnt)
                elif beam in levels:
                    v = measure(levels[beam], trues[b], r, ri, cnt)
                else:
                    v = (np.nan,) * 5
                lines.append('%5d %s %s %s %-8s %-6s %5.1f %8.2f %8.2f %7.3f %7.3f %7.3f'
                             % ((nid, i, j, k, vname, nzname, beam) + v))
    return lines


def summary(path):
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    print('Medians (10th-90th percentiles) of the hires/true ratios; '
          'compact = true width below 2.5 beams')
    print('%-8s %-6s %5s %4s  %-18s %-18s %-18s %-18s'
          % ('variant', 'noise', 'O', 'n', 'width ratio', 'peak ratio', 'sum ratio',
             'width ratio compact'))
    q = lambda a: '%.2f (%.2f-%.2f)' % (np.median(a), *np.percentile(a, [10, 90])) \
        if len(a) > 1 else '-'
    for v in VARIANTS:
        for nz in ('clean', 'noise'):
            for beam in BEAMS:
                a = np.array([[float(x) for x in w[7:12]] for w in rows
                              if w[4] == v and w[5] == nz and float(w[6]) == beam])
                if not len(a):
                    continue
                ok = np.isfinite(a[:, 2]) & (a[:, 2] > 0)
                comp = ok & (a[:, 0] < 2.5 * beam)
                sm = ok & np.isfinite(a[:, 4])
                print('%-8s %-6s %5.1f %4d  %-18s %-18s %-18s %-18s'
                      % (v, nz, beam, ok.sum(), q(a[ok, 2]), q(a[ok, 3]), q(a[sm, 4]),
                         q(a[comp, 2])))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--nodes', default='150', help="number of random nodes, or 'all'")
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--noise', default='70:2.4,100:2.4,160:2.4,250:0.91,350:0.44,500:0.28')
    ap.add_argument('--out', default=os.path.join(ROOT, 'data', 'grid', 'hires_widening_bench.txt'))
    ap.add_argument('--summary', action='store_true', help='only summarize an existing --out')
    a = ap.parse_args()
    if a.summary:
        summary(a.out)
        return
    nd = dict(w.split(':') for w in a.noise.split(','))
    noise = [float(nd.get(str(w), 0.0)) for w in WAVES]
    arch = hf.load_profile_archive(PROF)
    nodes = [nd_ for nd_ in grid_nodes() if nd_[0] in arch]
    if a.nodes != 'all':
        rng = np.random.default_rng(a.seed)
        sel = rng.choice(len(nodes), min(int(a.nodes), len(nodes)), replace=False)
        nodes = [nodes[s] for s in sorted(sel)]
    tasks = [(nd_, noise, a.seed, arch[nd_[0]]) for nd_ in nodes]
    t0 = time.time()
    with open(a.out, 'w') as f:
        f.write('# hires_widening_bench.py --nodes %s --seed %d --noise %s\n'
                % (a.nodes, a.seed, a.noise))
        f.write('#  ID  i  j  k variant  noise      O   W_true  W_hires      Wr      Pr      Sr\n')
        if a.jobs > 1:
            from multiprocessing import Pool
            with Pool(a.jobs) as pool:
                it = pool.imap_unordered(run_node, tasks)
                for done, lines in enumerate(it, 1):
                    f.write('\n'.join(lines) + '\n')
                    f.flush()
                    print('\r%d/%d nodes, %.0f s' % (done, len(tasks), time.time() - t0),
                          end='', flush=True)
        else:
            for done, t in enumerate(tasks, 1):
                f.write('\n'.join(run_node(t)) + '\n')
                f.flush()
                print('\r%d/%d nodes, %.0f s' % (done, len(tasks), time.time() - t0),
                      end='', flush=True)
    print()
    summary(a.out)


if __name__ == '__main__':
    main()
