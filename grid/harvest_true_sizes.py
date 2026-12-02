#!/usr/bin/env python3
"""
harvest_true_sizes.py -- true sizes of the cores of a Bonnor-Ebert model grid,
measured on the unconvolved, background-subtracted true surface density
images nc.surfdens.bsl.rs3p0as.fits (3" pixels; the core with its true crater
background subtracted).

For every node the radial profile is formed from the pixel values against the
distance of the pixel centers from the image center, averaged in rings 1 pixel
wide, and the following are written:
    H_as      half-maximum width (diameter) of the surface density profile,
              found by linear interpolation of the ring profile at half its peak
    rhalf_as  radius containing half of the total (positive) surface density
    r90_as    radius containing 90% of it
    peak      central surface density (cm^-2), mean of the central pixel and
              the first ring weighted as in the ring profile
    total     sum of the surface density over the image (cm^-2 pixel)
    flag      1 if H_as < 2 pixels (6"), where the 3" pixels do not resolve the
              profile and H_as is only an upper limit

Usage (on the machine holding the grid):
    python3 harvest_true_sizes.py <grid_root> [--catalog bes_model_grid_final3_catalog]
                                  [--out true_sizes_final3.txt] [--jprefix M_]
The node list is taken from the catalog (columns n i j k); the node folders are
<grid_root>/cSD_<i>/<jprefix><j>/<k>.
"""
import argparse
import os

import numpy as np
from astropy.io import fits

PIX = 3.0
SUB = 5          # subpixels per pixel side for the enclosed-mass radii


def nodes_from_catalog(path):
    out = []
    for ln in open(path):
        if ln.startswith('#') or not ln.strip():
            continue
        f = ln.split()
        out.append((int(f[1]), int(f[2]), int(f[3])))
    return out


def measure(img):
    ny, nx = img.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    y, x = np.mgrid[:ny, :nx]
    r = np.hypot(x - cx, y - cy)
    v = np.where(np.isfinite(img), img, 0.0)
    ri = np.floor(r + 0.5).astype(int)
    nring = ri.max() + 1
    s = np.bincount(ri.ravel(), v.ravel(), nring)
    n = np.bincount(ri.ravel(), minlength=nring)
    prof = s / np.maximum(n, 1)
    rr = np.arange(nring, dtype=float)
    peak = prof[0]
    half = 0.5 * peak
    below = np.where(prof < half)[0]
    if len(below) and below[0] > 0:
        k = below[0]
        r_hm = rr[k - 1] + (prof[k - 1] - half) / (prof[k - 1] - prof[k])
    else:
        r_hm = np.nan
    pos = np.clip(v, 0, None)
    tot = pos.sum()
    # enclosed fractions on pixels split into SUB x SUB subpixels, each carrying
    # 1/SUB^2 of its pixel's value at its own distance from the center
    sub = SUB
    ys, xs = np.mgrid[:ny * sub, :nx * sub]
    rsub = np.hypot((xs + 0.5) / sub - 0.5 - cx, (ys + 0.5) / sub - 0.5 - cy).ravel()
    vsub = np.repeat(np.repeat(pos, sub, 0), sub, 1).ravel() / sub ** 2
    order = np.argsort(rsub)
    cum = np.cumsum(vsub[order])
    rs = rsub[order]
    r50 = np.interp(0.5 * tot, cum, rs)
    r90 = np.interp(0.9 * tot, cum, rs)
    H = 2 * r_hm * PIX
    return H, r50 * PIX, r90 * PIX, peak, v.sum(), int(not (H >= 2 * PIX))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root')
    ap.add_argument('--catalog', default=None)
    ap.add_argument('--out', default='true_sizes_final3.txt')
    ap.add_argument('--jprefix', default='M_')
    a = ap.parse_args()
    cat = a.catalog or os.path.join(a.root, 'bes_model_grid_final3_catalog')
    nodes = nodes_from_catalog(cat)
    with open(a.out, 'w') as f:
        f.write('# True sizes from nc.surfdens.bsl.rs3p0as.fits (3" pixels), grid %s\n' % a.root)
        f.write('# H_as: half-maximum width of the ring-averaged profile; rhalf_as, r90_as: radii'
                ' containing 50 and 90% of the positive surface density; flag 1: H_as < 6"\n')
        f.write('#  i  j  k      H_as   rhalf_as     r90_as        peak       total  flag\n')
        nmiss = 0
        for i, j, k in nodes:
            p = os.path.join(a.root, 'cSD_%02d' % i, '%s%02d' % (a.jprefix, j), '%02d' % k,
                             'nc.surfdens.bsl.rs3p0as.fits')
            if not os.path.exists(p):
                nmiss += 1
                continue
            H, r50, r90, pk, tot, fl = measure(fits.getdata(p).astype(float))
            f.write('  %2d %2d %2d  %8.3f  %9.3f  %9.3f  %10.4e  %10.4e  %d\n'
                    % (i, j, k, H, r50, r90, pk, tot, fl))
    print('%d nodes, %d without an image; written %s' % (len(nodes), nmiss, a.out))


if __name__ == '__main__':
    main()
