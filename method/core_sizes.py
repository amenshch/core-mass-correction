#!/usr/bin/env python3
"""
core_sizes.py -- half-mass diameters of the sources of a getsf catalog, with a
calibration made by size_calibration.py.

For every source that is measurable at 250 and 350 um, the output table gives
    D_CAL    half-mass diameter (arcsec) from the calibration: the diameter of
             the circle on the sky that contains half of the core mass; from
             160+250+350 um with --use160 where 160 um is measurable, otherwise
             from 250+350 um
    D_SIM    the same from the simple formula sqrt(H250^2 - 18.2^2) / 1.22,
             where H250 is the half-maximum width at 250 um
    d_CAL, d_SIM   diameters (pc) of the sphere with half of the mass, 1.34 D
    n_CAL, n_SIM   mean volume densities of H2 (cm^-3) within these spheres,
             with the mass measured in the surface density image (FXT_ALT03)
    FLAG     0: inside the calibrated range; otherwise the sum of
             1: a quantity is outside the calibrated range, no D_CAL
             2: detected at 70 um, probably a protostar
             4: elongation above 2 at 250 or 350 um
             8: width at 250 um not larger than the beam, no D_SIM
            16: doubtful: possibly not a core, but a background fluctuation on
                a bright filament (see below); needs the option --image
Values that cannot be derived are written as 0.

Spurious sources (flag 16) may appear on filaments that are much brighter than
their surroundings: the filament acts as a background that enhances the faint
fluctuations and spreads them along its crest, which increases their apparent
widths.  They are recognized by three conditions, all of which must be met:
    X > 1.25       X = H350 / sqrt(H13.5^2 - 13.5^2 + 24.9^2), the measured
                   width at 350 um divided by that expected from the width in
                   the surface density image; close to 1 for cores
    B > 3          background surface density of the source (PEAK_BGF03) divided
                   by the median within a square of 10 arcmin (at 260 pc)
    SIGNM03 <= 20  detection significance
In the simulated star-forming region, these conditions flag 71% of the
spurious sources and none of the 239 injected small cores.  Such cases are
much less frequent in observed clouds, where flagged sources may be real cores
and should be inspected in the images.

The uncertainty of D is about 20%, from cores injected into the simulated
star-forming region and into Aquila; D of cores with center-to-edge density
ratios above the limit of the calibration is underestimated.

Usage
-----
    python3 core_sizes.py <catalog or its folder> --calibration size_calibration_g33.npz
                          [--image hi.surface.density.r13p5.correct.fits]
                          [--distance 260] [--use160] [--out sizes.txt]
"""
import argparse
import os
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from size_calibration import BEAM, NQ, Catalog, GetsfTable, predict_kernel     # noqa: E402

MSUN, PC_CM, H2_MASS = 1.98892e33, 3.0857e18, 2.8 * 1.6735e-24
SIMPLE_FACTOR = 1.22
SPHERE_FACTOR = 1.34
MAX_X350 = 1.25                                    # limit of the size ratio X of cores
MIN_BRIGHTNESS = 3.0                               # smallest ratio B of spurious sources
WINDOW_ARCSEC, STEP = 600.0, 4                     # median of the surroundings at 260 pc; pixels skipped for speed
SIGNIFICANT = 20.0                                 # SIGNM03 of sources that are accepted with any X


def apply_calibration(cal, name, q):
    """D (arcsec), NaN where a quantity is missing, and a flag for quantities outside the calibrated range."""
    get = lambda key: cal['%s:%s' % (name, key)]
    x = q[:, get('cols')]
    good = np.isfinite(x).all(1)
    outside = good & ((x < get('low')) | (x > get('high'))).any(1)
    d = np.full(len(x), np.nan)
    d[good] = np.exp(get('offset') + predict_kernel((x[good] - get('mean')) / get('std'), get('x'), get('par'))
                     @ get('weights'))
    return d, outside


def relative_brightness(cat, image, distance):
    """Background surface density of the sources divided by the median surface density of their surroundings."""
    data, header = fits.getdata(image, header=True)
    pixel = abs(header.get('CDELT1', header.get('CD1_1', 0))) * 3600
    if not pixel > 0:
        raise SystemExit('no pixel size in %s' % image)
    coarse = np.nan_to_num(np.squeeze(data).astype(float))[::STEP, ::STEP]
    size = int(round(WINDOW_ARCSEC * 260.0 / distance / (pixel * STEP)))
    median = median_filter(coarse, size=size)
    iy = np.clip(np.round(cat.y - 1).astype(int) // STEP, 0, coarse.shape[0] - 1)
    ix = np.clip(np.round(cat.x - 1).astype(int) // STEP, 0, coarse.shape[1] - 1)
    added = GetsfTable(cat.path[:-len('.cat')] + '.add.cat')
    with np.errstate(all='ignore'):
        return cat.col('PEAK_BGF03', added) / median[iy, ix]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('catalog')
    ap.add_argument('--calibration', required=True)
    ap.add_argument('--distance', type=float, default=None, help='pc; default: that of the calibration')
    ap.add_argument('--use160', action='store_true', help='use 160 um where it is measurable')
    ap.add_argument('--image', help='surface density image at 13.5 arcsec used by getsf; needed for flag 16')
    ap.add_argument('--out', default='core_sizes.txt')
    args = ap.parse_args()
    cal = np.load(args.calibration)
    distance = args.distance or float(cal['distance'])
    if abs(distance / float(cal['distance']) - 1) > 0.05:
        raise SystemExit('the calibration was made for %g pc; make one for %g pc' % (cal['distance'], distance))
    cat = Catalog(args.catalog)
    width = np.exp(cat.q[:, ::NQ])                  # 160, 250, 350 um
    use = np.isfinite(width[:, 1]) & np.isfinite(width[:, 2])
    d, outside = apply_calibration(cal, '250+350', cat.q)
    if args.use160:
        d3, outside3 = apply_calibration(cal, '160+250+350', cat.q)
        three = np.isfinite(d3)
        d[three], outside[three] = d3[three], outside3[three]
    d[outside] = np.nan
    simple = np.sqrt(np.maximum(width[:, 1] ** 2 - BEAM[250] ** 2, 0)) / SIMPLE_FACTOR
    with np.errstate(all='ignore'):
        star = cat.measurable('01', 3.0) & (cat.col('GOODM01') > 1) & (cat.col('FXP_BST01') < 1e10)
        long = np.maximum(cat.col('AFWHM04') / cat.col('BFWHM04'), cat.col('AFWHM05') / cat.col('BFWHM05')) > 2
    unresolved = ~(simple > 0)
    with np.errstate(all='ignore'):             # consistency of the sizes at 13.5" and at 350 um
        h2 = cat.col('AFWHM03') * cat.col('BFWHM03')
        x350 = (np.sqrt(cat.col('AFWHM05') * cat.col('BFWHM05'))
                / np.sqrt(np.maximum(h2 - BEAM[160] ** 2, 0) + BEAM[350] ** 2))
    bright = relative_brightness(cat, args.image, distance) if args.image else np.zeros(len(use))
    spurious = (x350 > MAX_X350) & (bright > MIN_BRIGHTNESS) & (cat.col('SIGNM03') <= SIGNIFICANT)
    flag = 1 * outside + 2 * star + 4 * long + 8 * unresolved + 16 * spurious
    mass = np.where(cat.measurable('03'), cat.col('FXT_ALT03'), np.nan)
    pc = distance / 206264.806

    def physical(diameter):
        size = SPHERE_FACTOR * diameter * pc
        with np.errstate(all='ignore'):
            return size, 0.5 * mass * MSUN / (np.pi / 6 * (size * PC_CM) ** 3) / H2_MASS

    dc, nc = physical(d)
    ds, ns = physical(np.where(unresolved, np.nan, simple))
    clean = lambda v: np.where(np.isfinite(v) & (v > 0), v, 0.0)
    no, ra, de = cat.col('NO'), cat.col('WCS_ACOOR'), cat.col('WCS_DCOOR')
    with open(args.out, 'w') as f:
        f.write('# core_sizes.py: half-mass diameters of the sources of %s\n' % os.path.abspath(args.catalog))
        f.write('# calibration %s: G0 = %g, density ratios < %g; distance %g pc; %s\n'
                % (os.path.basename(args.calibration), cal['g0'], cal['max_ratio'], distance,
                   '160+250+350 um where possible' if args.use160 else '250+350 um'))
        f.write('# H250, D_CAL, D_SIM in arcsec; MASS in Msun; d_CAL, d_SIM in pc; n_CAL, n_SIM in cm^-3 (H2);'
                ' 0 = not derived; FLAG: see core_sizes.py\n')
        f.write('#  NO   WCS_ACOOR    WCS_DCOOR    H250   D_CAL   D_SIM       MASS   d_CAL   d_SIM      n_CAL'
                '      n_SIM     X      B  FLAG\n')
        for i in np.flatnonzero(use):
            f.write('%5d %11.6f %12.6f %7.2f %7.2f %7.2f %10.4f %7.4f %7.4f %10.3e %10.3e %5.2f %6.2f %5d\n'
                    % (no[i], ra[i], de[i], width[i, 1], *(clean(v)[i] for v in (d, simple, mass, dc, ds, nc, ns)),
                       x350[i], bright[i], flag[i]))
    good = use & (flag == 0)
    print('%d sources, %d measurable at 250 and 350 um, %d of them without flags' % (len(use), use.sum(), good.sum()))
    for name, v, scale in (('D_CAL (arcsec)', d, 1), ('D_SIM (arcsec)', simple, 1), ('d_CAL (pc)', dc, 1),
                           ('d_SIM (pc)', ds, 1), ('n_CAL (1e4 cm^-3)', nc, 1e4), ('n_SIM (1e4 cm^-3)', ns, 1e4)):
        w = v[good & np.isfinite(v)] / scale
        if len(w):
            print('  %-18s median %.3g (16th-84th percentiles %.3g-%.3g)' % (name, *np.percentile(w, [50, 16, 84])))
    if args.image:
        print('%d of all sources are doubtful (flag 16)' % spurious.sum())
    else:
        print('spurious sources on filaments are not flagged without --image')
    print('table written: %s' % args.out)


if __name__ == '__main__':
    main()
