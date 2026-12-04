#!/usr/bin/env python3
"""
harvest_widths.py -- widths of the cores of the model grid in the hires surface
densities at all resolutions, against the true surface densities at the same
resolutions, to measure how much hires broadens the cores.

For every node and every resolution O (8.4, 9.4, 13.5, 18.2, 24.9, 36.3"):
  true    the unconvolved true surface densities nc.surfdens.rs3p0as.fits (full)
          and nc.surfdens.bsl.rs3p0as.fits (the core, true crater background
          subtracted), convolved here with a Gaussian of FWHM O; the true
          background is their difference;
  hires   +hires/+results/hi.surface.density.r<O>.fits; its background is the
          true background times f, the median ratio of hires to true full
          surface density outside 2 true widths (hires is in fitted units);
  both    the core excess is the image minus its background; its width is the
          half-maximum width of the ring-averaged profile about the image
          center, and its peak the central ring value.
Written per node and resolution: true and hires widths (arcsec), their ratio,
the ratio of the peak excesses, and f.

Usage (on the machine holding the grid):
    python3 harvest_widths.py <grid_root> [--catalog FILE] [--out widths_final3.txt]
                              [--nodes FILE] [--jprefix M_]
"""
import argparse
import os

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter

PIX = 3.0
RES = [(8.4, 'r8p4'), (9.4, 'r9p4'), (13.5, 'r13p5'), (18.2, 'r18p2'), (24.9, 'r24p9'), (36.3, 'r36p3')]


def nodes_from_catalog(path):
    out = []
    for ln in open(path):
        if ln.startswith('#') or not ln.strip():
            continue
        f = ln.split()
        out.append((int(f[1]), int(f[2]), int(f[3])))
    return out


def ring_profile(img):
    ny, nx = img.shape
    y, x = np.mgrid[:ny, :nx]
    ri = np.floor(np.hypot(x - (nx - 1) / 2, y - (ny - 1) / 2) + 0.5).astype(int)
    a = np.where(np.isfinite(img), img, 0.0)
    w = np.isfinite(img).astype(float)
    s = np.bincount(ri.ravel(), a.ravel()); n = np.bincount(ri.ravel(), w.ravel())
    return s / np.maximum(n, 1), ri


def width(prof):
    hm = 0.5 * prof[0]
    k = np.where(prof < hm)[0]
    if prof[0] <= 0 or not len(k) or k[0] == 0:
        return np.nan
    k = k[0]
    return 2 * PIX * (k - 1 + (prof[k - 1] - hm) / (prof[k - 1] - prof[k]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root')
    ap.add_argument('--catalog', default=None)
    ap.add_argument('--out', default='widths_final3.txt')
    ap.add_argument('--nodes', default=None, help="file of 'i j k' lines (default: all nodes of the catalog)")
    ap.add_argument('--jprefix', default='M_')
    a = ap.parse_args()
    nodes = nodes_from_catalog(a.catalog or os.path.join(a.root, 'bes_model_grid_final3_catalog'))
    if a.nodes:
        want = set(tuple(int(v) for v in l.split()[:3]) for l in open(a.nodes) if l.strip() and l[0] != '#')
        nodes = [n for n in nodes if n in want]
    nmiss = 0
    with open(a.out, 'w') as f:
        f.write('# hires broadening of the grid cores (harvest_widths.py), grid %s\n' % a.root)
        f.write('# W_true, W_hires: half-maximum widths (arcsec) of the core excess; Wr = W_hires/W_true;'
                ' Pr = ratio of the peak excesses (hires/true); f = hires/true surface density of the background\n')
        f.write('#  i  j  k    O     W_true   W_hires      Wr      Pr       f\n')
        for i, j, k in nodes:
            d = os.path.join(a.root, 'cSD_%02d' % i, '%s%02d' % (a.jprefix, j), '%02d' % k)
            pf, pb = os.path.join(d, 'nc.surfdens.rs3p0as.fits'), os.path.join(d, 'nc.surfdens.bsl.rs3p0as.fits')
            if not (os.path.exists(pf) and os.path.exists(pb)):
                nmiss += 1
                continue
            full0, core0 = fits.getdata(pf).astype(float), fits.getdata(pb).astype(float)
            for O, tag in RES:
                ph = os.path.join(d, '+hires', '+results', 'hi.surface.density.%s.fits' % tag)
                if not os.path.exists(ph):
                    continue
                hi = fits.getdata(ph).astype(float)
                s = O / 2.354820045 / PIX
                full = gaussian_filter(full0, s, mode='nearest')
                core = gaussian_filter(core0, s, mode='nearest')
                if hi.shape != full.shape:
                    continue
                bg = full - core
                pt, ri = ring_profile(core)
                wt = width(pt)
                outer = (ri * PIX > 2 * (wt if np.isfinite(wt) else O)) & np.isfinite(hi) & (hi > 0) & (full > 0)
                fr = float(np.median(hi[outer] / full[outer])) if outer.sum() > 20 else np.nan
                ph_, _ = ring_profile(hi - fr * bg)
                wh = width(ph_)
                f.write('  %2d %2d %2d  %5.1f  %8.2f  %8.2f  %6.3f  %6.3f  %6.3f\n'
                        % (i, j, k, O, wt, wh, wh / wt, ph_[0] / pt[0] if pt[0] > 0 else np.nan, fr))
    print('%d nodes; %d without the true images; written %s' % (len(nodes), nmiss, a.out))


if __name__ == '__main__':
    main()
