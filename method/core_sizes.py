#!/usr/bin/env python3
"""
core_sizes.py -- half-mass diameters of the sources of a getsf catalog.

D is the diameter of the circle on the sky that contains half of the core mass.
For each source the most accurate available of three estimates is adopted:

    D_CAL    from the widths, peaks, total fluxes, and footprints at 250 and
             350 um, measured consistently by core_masses.py, with a calibration
             made by size_calibration.py; for sources that are measurable at both
             250 and 350 um and lie within the calibrated range; needs the
             option --masses
    D_SIM    simple formula sqrt(H250^2 - 18.2^2) / 1.22, where H250 is the
             half-maximum width at 250 um; for sources measurable at 250 um
    D_DENS   sqrt(H13.5^2 - 13.5^2), where H13.5 is the half-maximum width in the
             surface density image; for sources measurable in this image

A source is measurable in a band if it satisfies all selection criteria of the
getsf catalog header there, see size_calibration.py.

Accuracy, from cores injected into the observed images of Aquila (three runs,
density ratios < 50): derived / true D, median (16th-84th percentiles) and
fraction within 20%:
    D_CAL                                      0.99 (0.91-1.15)   91%    89 cores
    D_SIM, the same cores                      1.05 (0.87-1.19)   75%    89 cores
    D_DENS, the same cores                     1.09 (0.89-1.31)   62%    89 cores
    D_DENS, not measurable at 250 and 350 um   1.00 (0.83-1.25)   67%   149 cores
D of cores with center-to-edge density ratios above the limit of the calibration
is underestimated.

Output table
------------
    NO, WCS_ACOOR, WCS_DCOOR   from the catalog
    D        adopted half-mass diameter (arcsec)
    FROM     1: D = D_CAL; 2: D = D_SIM; 3: D = D_DENS
    D_CAL, D_SIM, D_DENS   the three estimates (arcsec)
    d        diameter (pc) of the sphere that contains half of the mass, 1.34 D
    MASS     mass (Msun): from the table of core_masses.py (option --masses), or
             FXT_ALT03 divided by the constants of core_masses.py
    n        mean volume density of H2 (cm^-3) within the sphere of diameter d
    X, B     see below
    FLAG     0: no problem; otherwise the sum of
             1: no diameter, or no mass
             2: detected at 70 um, probably a protostar
             4: unresolved: D = D_SIM or D_DENS from a width below 1.1 beams;
                D is very uncertain
             8: SIGNM03 <= 7: near the detection limit, incomplete sample
            16: doubtful: possibly not a core, but a background fluctuation on
                a bright filament (see below); needs the option --image
Values that cannot be derived are written as 0.

Spurious sources (flag 16) may appear on filaments that are much brighter than
their surroundings: the filament acts as a background that enhances the faint
fluctuations and spreads them along its crest, which increases their apparent
widths. They are recognized by three conditions, all of which must be met:
    X > 1.25       X = H350 / sqrt(H13.5^2 - 13.5^2 + 24.9^2), the measured
                   width at 350 um divided by that expected from the width in
                   the surface density image; close to 1 for cores
    B > 3          background surface density of the source (PEAK_BGF03) divided
                   by the median within a square of 10 arcmin (at 260 pc)
    SIGNM03 <= 20  detection significance
In the simulated star-forming region, these conditions flag 71% of the
spurious sources and none of the 239 injected small cores. Such cases are
much less frequent in observed clouds, where flagged sources may be real cores
and should be inspected in the images.

Usage
-----
    python3 core_sizes.py <catalog or its folder> --calibration size_calibration_g33.npz
                          [--masses core_masses.txt] [--image hi.surface.density.r13p5.correct.fits]
                          [--distance 260] [--out core_sizes.txt]
The table of core_masses.py must be made from the same catalog.
"""
import argparse
import os
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from size_calibration import BEAM, Catalog, GetsfTable, predict_kernel     # noqa: E402

MSUN, PC_CM, H2_MASS = 1.98892e33, 3.0857e18, 2.8 * 1.6735e-24
SIMPLE_FACTOR = 1.22
SPHERE_FACTOR = 1.34
MAX_X350 = 1.25                                    # limit of the size ratio X of cores
MIN_BRIGHTNESS = 3.0                               # smallest ratio B of spurious sources
WINDOW_ARCSEC, STEP = 600.0, 4                     # median of the surroundings at 260 pc; pixels skipped for speed
SIGNIFICANT = 20.0                                 # SIGNM03 of sources that are accepted with any X
MIN_RESOLVED = 1.1                                 # width in beams below which a source has flag 4
MIN_SIGNIFICANCE = 7.0                             # SIGNM03 below which a source has flag 8


def read_masses(path):
    """Table of core_masses.py: columns by name."""
    lines = open(path).read().splitlines()
    names = [line for line in lines if line.startswith('#')][-1][1:].split()
    rows = np.array([line.split() for line in lines if line.strip() and line[0] != '#'], float)
    if 'W350' not in names or 'P350' not in names:
        raise SystemExit('%s was made by an older version of core_masses.py' % path)
    return dict(zip(names, rows.T))


def apply_calibration(cal, cat, table):
    """D (arcsec), NaN where a quantity is missing, and a flag for quantities outside the calibrated range."""
    row = {int(n): i for i, n in enumerate(table['NO'])}
    index = np.array([row.get(int(n), -1) for n in cat.col('NO')])
    consistent = [np.where(index >= 0, table[c][index], np.nan) for c in ('W250', 'P250', 'F250', 'W350', 'P350', 'F350')]
    use = cat.measurable('04') & cat.measurable('05')
    with np.errstate(all='ignore'):
        x = np.log(np.c_[np.array(consistent).T, 0.5 * np.sqrt(cat.col('FOOA05') * cat.col('FOOB05')),
                         np.sqrt(cat.col('AFWHM04') * cat.col('BFWHM04')),
                         0.5 * np.sqrt(cat.col('FOOA04') * cat.col('FOOB04'))])
    good = use & np.isfinite(x).all(1)
    d, outside = np.full(len(x), np.nan), np.zeros(len(x), bool)
    outside[good] = ((x[good] < cal['low']) | (x[good] > cal['high'])).any(1)
    d[good] = np.exp(cal['offset'] + predict_kernel((x[good] - cal['mean']) / cal['std'], cal['x'], cal['par'])
                     @ cal['weights']) / cal['constant']
    return d, outside


def catalog_masses(cat, table):
    """Masses (Msun) from the table of core_masses.py, or from FXT_ALT03 without this table."""
    if table:
        known = dict(zip(table['NO'].astype(int), table['MASS']))
        mass = np.array([known.get(int(n), 0.0) for n in cat.col('NO')])
        return np.where(mass > 0, mass, np.nan)
    from core_masses import CONSTANT_DENS
    both = cat.measurable('04') & cat.measurable('05')
    return np.where(cat.measurable('03'), cat.col('FXT_ALT03'), np.nan) / np.where(both, *CONSTANT_DENS)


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
    ap.add_argument('--masses', help='table of core_masses.py for the same catalog; needed for D_CAL')
    ap.add_argument('--image', help='surface density image at 13.5 arcsec used by getsf; needed for flag 16')
    ap.add_argument('--out', default='core_sizes.txt')
    args = ap.parse_args()
    cal = np.load(args.calibration)
    distance = args.distance or float(cal['distance'])
    if abs(distance / float(cal['distance']) - 1) > 0.05:
        raise SystemExit('the calibration was made for %g pc; make one for %g pc' % (cal['distance'], distance))
    cat = Catalog(args.catalog)
    dense, blue = cat.measurable('03'), cat.measurable('04')
    table = read_masses(args.masses) if args.masses else None
    if table:
        d_cal, outside = apply_calibration(cal, cat, table)
    else:
        d_cal, outside = np.full(len(dense), np.nan), np.zeros(len(dense), bool)
        print('no D_CAL without --masses')
    d_cal[outside] = np.nan
    with np.errstate(all='ignore'):
        h250, h350 = (cat.col('AFWHM' + s) * cat.col('BFWHM' + s) for s in ('04', '05'))         # squares of the widths
        h13 = cat.col('AFWHM03') * cat.col('BFWHM03')
        d_sim = np.where(blue, np.sqrt(np.maximum(h250 - BEAM[250] ** 2, 0)) / SIMPLE_FACTOR, np.nan)
        d_dens = np.where(dense, np.sqrt(np.maximum(h13 - BEAM[160] ** 2, 0)), np.nan)
        estimates = np.array([np.where(v > 0, v, np.nan) for v in (d_cal, d_sim, d_dens)])
        x350 = np.sqrt(h350 / (np.maximum(h13 - BEAM[160] ** 2, 0) + BEAM[350] ** 2))
        star = cat.detected('01', 3.0) & (cat.col('FXP_BST01') < 1e10)
    known = np.isfinite(estimates)
    origin = np.where(known.any(0), known.argmax(0), 0)
    d = estimates[origin, np.arange(len(origin))]
    bright = relative_brightness(cat, args.image, distance) if args.image else np.zeros(len(d))
    signif = cat.col('SIGNM03')
    spurious = (x350 > MAX_X350) & (bright > MIN_BRIGHTNESS) & (signif <= SIGNIFICANT)
    resolved = np.sqrt([h250 / BEAM[250] ** 2, h250 / BEAM[250] ** 2, h13 / BEAM[160] ** 2])
    unresolved = (origin > 0) & (resolved[origin, np.arange(len(origin))] < MIN_RESOLVED)
    mass = catalog_masses(cat, table)
    flag = (1 * ~(np.isfinite(d) & np.isfinite(mass)) + 2 * star + 4 * unresolved
            + 8 * (signif <= MIN_SIGNIFICANCE) + 16 * spurious)
    size = SPHERE_FACTOR * d * distance / 206264.806                                             # pc
    with np.errstate(all='ignore'):
        density = 0.5 * mass * MSUN / (np.pi / 6 * (size * PC_CM) ** 3) / H2_MASS
    use = known.any(0)

    no, ra, de = cat.col('NO'), cat.col('WCS_ACOOR'), cat.col('WCS_DCOOR')
    values = [np.nan_to_num(v) for v in (d, *estimates, size, mass, density, x350, bright)]
    with open(args.out, 'w') as f:
        f.write('# core_sizes.py: half-mass diameters of the sources of %s\n' % os.path.abspath(args.catalog))
        f.write('# calibration %s: G0 = %g, density ratios < %g; distance %g pc; masses: %s\n'
                % (os.path.basename(args.calibration), cal['g0'], cal['max_ratio'], distance,
                   os.path.basename(args.masses) if args.masses else 'FXT_ALT03 / constants'))
        f.write('# D = D_CAL (FROM = 1), D_SIM (FROM = 2), or D_DENS (FROM = 3), in arcsec; d in pc; MASS in Msun;'
                ' n in cm^-3 (H2); 0 = not derived; FLAG: see core_sizes.py\n')
        f.write('#  NO   WCS_ACOOR    WCS_DCOOR       D FROM   D_CAL   D_SIM  D_DENS       d       MASS          n'
                '     X      B  FLAG\n')
        for i in np.flatnonzero(use):
            v = [x[i] for x in values]
            f.write('%5d %11.6f %12.6f %7.2f %4d %7.2f %7.2f %7.2f %7.4f %10.4f %10.3e %5.2f %6.2f %5d\n'
                    % (no[i], ra[i], de[i], v[0], origin[i] + 1, *v[1:], flag[i]))
    good = use & (flag == 0)
    print('%d sources, %d with diameters, %d of them without flags' % (len(use), use.sum(), good.sum()))
    for number, name in enumerate(('D_CAL', 'D_SIM', 'D_DENS')):
        w = d[good & (origin == number)]
        if len(w):
            print('  D = %-6s %4d sources, median %.1f arcsec (16th-84th percentiles %.1f-%.1f)'
                  % (name, len(w), *np.percentile(w, [50, 16, 84])))
    if good.any():
        for name, v, scale in (('D (arcsec)', d, 1), ('d (pc)', size, 1), ('n (1e4 cm^-3)', density, 1e4)):
            print('  all: %-14s median %.3g (16th-84th percentiles %.3g-%.3g)'
                  % (name, *np.percentile(v[good] / scale, [50, 16, 84])))
    if args.image:
        print('%d of all sources are doubtful (flag 16)' % spurious.sum())
    else:
        print('spurious sources on filaments are not flagged without --image')
    print('table written: %s' % args.out)


if __name__ == '__main__':
    main()
