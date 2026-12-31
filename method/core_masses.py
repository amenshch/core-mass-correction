#!/usr/bin/env python3
"""
core_masses.py -- masses of the sources of a getsf catalog, for each source with
the most accurate of two estimates:

    M_FLUX   from the total fluxes at 250 and 350 um, measured consistently at the
             same resolution and in the same footprints; only for sources that are
             measurable at both 250 and 350 um
    M_DENS   from the hires surface density image at 13.5 arcsec (FXT_ALT03); for
             all sources that are measurable in this image

Selection of sources
--------------------
In every band used, a source must satisfy all selection criteria recommended in
the header of the getsf catalogs: |GOODM| > 1, |SIGNM| > 1, FXP_BST / FXP_ERR > 2,
FXT_BST / FXT_ERR > 2, AFWHM / BFWHM < 2, and FOOA / AFWHM > 1.15. The catalogs
contain also the measurements of sources that are not detected in a band; they
are unreliable and not used.

Why the catalog fluxes are not used
-----------------------------------
In a getsf catalog, the fluxes at 250 and 350 um come from images of different
resolution and from different footprints. The ratio of such fluxes gives wrong
temperatures and masses.

Method for M_FLUX
-----------------
1. The 250 um image is convolved with a Gaussian to the resolution of the
   350 um image (24.9 arcsec).
2. In this image and in the 350 um image, every source is measured in its getsf
   footprint of 350 um. The measurement follows getsf v261212: the background is
   interpolated under the footprints in 16 directions and median-filtered, and
   overlapping sources are deblended.
3. The total fluxes are multiplied by the aperture correction of getsf for the
   faint wings of the Herschel beams (not with --no-aperture).
4. The ratio of the two fluxes gives the temperature T, and T and the flux at
   350 um give the mass M_T of an isothermal, optically thin source with the
   opacity of hicorrect.py: 10 (nu / 1000 GHz)^2 cm^2 per gram of dust and a
   dust-to-gas mass ratio of 0.01.
5. M_FLUX = M_T / 0.726.

Calibration and accuracy
------------------------
The constants are the means of the medians of (uncorrected mass) / (true mass) in
injection runs with model cores of density ratios below 350:
    M_T         0.78, 0.71, 0.71, 0.71, 0.72 (five runs, 525 cores)
    FXT_ALT03   0.75, 0.83, 1.27, 1.06 for sources that are also measurable at 250
                and 350 um, and 0.68, 0.53, 0.93, 0.72 for all others (four runs
                with the present version of hires, 327 and 215 cores)
M_T depends little on the kind of the model cores, FXT_ALT03 by about 25%.

Derived / true mass of the cores injected into the observed images of Aquila,
median (16th-84th percentiles) and fraction of the masses within a factor of 1.5,
with the constants from the other runs:
    M_FLUX                                     0.98 (0.77-1.24)   89%   120 cores
    M_DENS, the same cores                     1.08 (0.74-1.73)   70%   120 cores
    M_DENS, not measurable at 250 and 350 um   0.93 (0.56-1.58)   55%   199 cores
The constants hold for starless cores only.

Output table
------------
    NO, WCS_ACOOR, WCS_DCOOR   from the catalog
    MASS        adopted mass (Msun): M_FLUX, or M_DENS where M_FLUX is not available
    FROM        1: MASS = M_FLUX (more accurate); 2: MASS = M_DENS (less accurate)
    M_FLUX, M_DENS   the two estimates (Msun)
    F250, F350  total fluxes (Jy), 250 um at the resolution of 350 um
    T           temperature (K) from their ratio
    P250, P350  peak intensities (MJy/sr), measured like the fluxes
    W250, W350  half-maximum widths (arcsec), measured like the fluxes, all at
                24.9 arcsec; the peaks and widths are used by core_sizes.py
    SIGNM03     significance in the surface density image (from the catalog)
    BGF03       background surface density of the source (cm^-2, from the catalog)
    FLAG        0: no problem; otherwise the sum of
                1: no mass
                2: detected at 70 um, probably a protostar
                8: SIGNM03 <= 7: near the detection limit, incomplete sample
               16: doubtful: possibly a background fluctuation on a bright
                   filament, see core_sizes.py; needs the option --density
Values that cannot be derived are written as 0. FXT_ALT03 is the mass for the
distance given in the getsf configuration; --distance must be the same.

Test with injected cores: --truth gives the truth table of inject_simsky.py or
inject_dense_cores.py. The derived and true masses are then compared. Use
--no-aperture in this case, because the injected cores have Gaussian beams.

Usage
-----
    python3 core_masses.py <catalog or its folder> --image250 FILE --image350 FILE
                           --distance 260 [--density hi.surface.density.r13p5.correct.fits]
                           [--no-aperture] [--truth FILE] [--out core_masses.txt]
The images are those measured by getsf (MJy/sr, corrected for zero offsets).
With the package numba the run takes less than half a minute, without it a few
minutes; the results are the same.
"""
import argparse
import multiprocessing
import os
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import binary_dilation, gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from size_calibration import BEAM, Catalog, GetsfTable, hicorrect     # noqa: E402

try:
    from numba import njit
except ImportError:                                 # the same results, but slower
    def njit(*args, **options):
        return args[0] if args and callable(args[0]) else (lambda f: f)

CONSTANT = 0.726                                    # median of M_T / (true mass)
CONSTANT_DENS = (0.98, 0.71)                        # median of FXT_ALT03 / (true mass): sources that are measurable at
                                                    # 250 and 350 um, all other sources
MSUN, PC_CM = 1.98847e33, 3.0856776e18
T_RANGE = (5.0, 40.0)                               # accepted temperatures (K)
MIN_SIGNIFICANCE = 7.0
BANDS = ('250', '350')
SUFFIX = {'250': '04', '350': '05'}

# encircled energy fractions of the Herschel beams in the radii (arcsec), from smeasure.for of getsf v261212
RADII = np.r_[np.arange(10, 62, 2), np.arange(65, 101, 5), np.arange(110, 201, 10)].astype(float)
ENCIRCLED = {
    '250': [0.5331, 0.6371, 0.7115, 0.7598, 0.7869, 0.8022, 0.8126, 0.8232, 0.8362, 0.8517, 0.8674, 0.8818, 0.8938, 0.9032,
            0.9100, 0.9149, 0.9185, 0.9214, 0.9238, 0.9262, 0.9287, 0.9315, 0.9346, 0.9378, 0.9413, 0.9448, 0.9527, 0.9583,
            0.9619, 0.9645, 0.9667, 0.9688, 0.9708, 0.9726, 0.9759, 0.9789, 0.9815, 0.9838, 0.9861, 0.9881, 0.9897, 0.9911,
            0.9921, 0.9930],
    '350': [0.3636, 0.4697, 0.5621, 0.6443, 0.7096, 0.7586, 0.7922, 0.8143, 0.8274, 0.8355, 0.8416, 0.8479, 0.8554, 0.8649,
            0.8756, 0.8868, 0.8982, 0.9086, 0.9177, 0.9253, 0.9312, 0.9357, 0.9390, 0.9414, 0.9433, 0.9447, 0.9476, 0.9509,
            0.9553, 0.9608, 0.9665, 0.9717, 0.9756, 0.9784, 0.9819, 0.9844, 0.9866, 0.9885, 0.9900, 0.9913, 0.9925, 0.9936,
            0.9947, 0.9957]}

FIELD = {}                                          # images, sources, and pixel size, filled by main()


# ------------------------------------------- background and fluxes, as in getsf
@njit
def near(x):
    return int(np.floor(x + 0.5))


@njit
def inside(l, m, x, y, a, b, theta, pixel):
    """Is the pixel (l, m) in the ellipse with the full axes a, b (arcsec) and the position angle theta?"""
    angle = (90.0 - theta) * np.pi / 180
    dx, dy = (l - x) * pixel, (m - y) * pixel
    u, v = dx * np.cos(angle) - dy * np.sin(angle), dx * np.sin(angle) + dy * np.cos(angle)
    return (2 * u / a) ** 2 + (2 * v / b) ** 2 <= 1.0


@njit
def gaussian(l, m, x, y, a, b, theta, pixel):
    """Elliptical Gaussian with the half-maximum widths a, b (arcsec) at the pixel (l, m)."""
    angle = (90.0 - theta) * np.pi / 180
    dx, dy = (l - x) * pixel, (m - y) * pixel
    u, v = dx * np.cos(angle) - dy * np.sin(angle), dx * np.sin(angle) + dy * np.cos(angle)
    return np.exp(-4 * np.log(2.0) * ((u / a) ** 2 + (v / b) ** 2))


@njit
def add_footprint(mask, x, y, a, b, theta, pixel):
    ny, nx = mask.shape
    r = int(a / 2 / pixel) + 2
    for m in range(max(int(y) - r, 0), min(int(y) + r + 2, ny)):
        for l in range(max(int(x) - r, 0), min(int(x) + r + 2, nx)):
            if inside(l, m, x, y, a, b, theta, pixel):
                mask[m, l] = True


@njit
def interpolate(image, mask, i, j):
    """Background at a masked pixel: mean of the linear interpolations in 16 directions, with the power 9 of getsf."""
    ny, nx = image.shape
    nd = 16
    value, length, high = np.zeros(nd), np.zeros(nd), np.zeros(nd)
    good = np.zeros(nd) > 1
    ends = np.zeros(2 * nd)
    ne = 0
    for d in range(nd):
        c, s = np.cos(np.pi * d / nd), np.sin(np.pi * d / nd)
        dist, edge = np.zeros(2), np.zeros(2)
        complete = True
        for side in range(2):
            sign = 1 - 2 * side
            found = False
            ia, ja = i, j
            for t in range(1, nx + ny):
                ia, ja = near(i + sign * c * t), near(j + sign * s * t)
                if ia < 0 or ia >= nx or ja < 0 or ja >= ny:
                    break
                if not mask[ja, ia]:
                    found = True
                    break
            if not found:
                complete = False
                break
            dist[side] = np.sqrt((ia - i) ** 2 + (ja - j) ** 2)
            n, total = 0, 0.0
            for jj in range(max(ja - 1, 0), min(ja + 2, ny)):
                for ii in range(max(ia - 1, 0), min(ia + 2, nx)):
                    if not mask[jj, ii]:
                        n += 1
                        total += image[jj, ii]
            edge[side] = total / n
        if not complete:
            continue
        value[d] = edge[1] + (edge[0] - edge[1]) * dist[1] / (dist[0] + dist[1])
        length[d], high[d], good[d] = dist[0] + dist[1] + 1, max(edge[0], edge[1]), True
        ends[ne], ends[ne + 1] = edge[1], edge[0]
        ne += 2
    if ne == 0:
        return image[j, i]
    e = np.sort(ends[:ne])                          # directions that end on bright structures are rejected
    median = e[(ne + 1) // 2 - 1]
    sigma = 1.4826 * np.sort(np.abs(e - median))[(ne + 1) // 2 - 1]
    kept = good & (high <= median + 2 * sigma)
    if kept.any():
        good = kept
    shortest = length[good].min()
    norm = np.abs(value[good]).mean()
    if norm < 1e-12:
        norm = 1.0
    p = ((value[good & (length < 2 * shortest)] / norm) ** 9).mean()
    return norm * np.sign(p) * abs(p) ** (1.0 / 9)


@njit
def background(image, mask, need, own, nr):
    """Interpolated background in the pixels 'need' and its median in circles of radius nr (pixels) in 'own'."""
    ny, nx = image.shape
    out = image.copy()
    for j in range(ny):
        for i in range(nx):
            if need[j, i]:
                out[j, i] = interpolate(image, mask, i, j)
    smooth = out.copy()
    buffer = np.empty((2 * nr + 1) ** 2)
    for j in range(ny):
        for i in range(nx):
            if not own[j, i]:
                continue
            n = 1
            buffer[0] = out[j, i]
            for l in range(1, nr + 1):              # square rings, up to the ring that meets the edge of the footprint
                last = False
                for q in range(8 * l):
                    if q < 2 * l:
                        di, dj = -l + q, -l
                    elif q < 4 * l:
                        di, dj = l, q - 3 * l
                    elif q < 6 * l:
                        di, dj = 5 * l - q, l
                    else:
                        di, dj = -l, 7 * l - q
                    ii, jj = i + di, j + dj
                    if (ii < 0 or ii >= nx or jj < 0 or jj >= ny or di * di + dj * dj > nr * nr
                            or not need[jj, ii]):
                        last = True
                    else:
                        buffer[n] = out[jj, ii]
                        n += 1
                if last:
                    break
            if n > 1:
                smooth[j, i] = np.sort(buffer[:n])[(n + 1) // 2 - 1]
    return smooth


@njit
def deblended(sub, s, pixel):
    """Peak and total flux (sum of pixels) of the first source in the table s: x, y, FOOA, FOOB, THETA, AFWHM, BFWHM."""
    n = len(s)
    ny, nx = sub.shape
    peak0 = np.zeros(n)
    overlap = np.zeros((n, n)) > 1
    for i in range(n):
        peak0[i] = sub[near(s[i, 1]), near(s[i, 0])]
        for k in range(n):
            overlap[i, k] = k != i and np.hypot(s[i, 0] - s[k, 0], s[i, 1] - s[k, 1]) * pixel < 0.5 * (s[i, 2] + s[k, 2])
    peak = peak0.copy()
    for iteration in range(60):
        new = peak.copy()
        for i in range(n):
            xc, yc = near(s[i, 0]), near(s[i, 1])
            others = 0.0
            for k in range(n):
                if overlap[i, k] and inside(xc, yc, s[k, 0], s[k, 1], s[k, 2], s[k, 3], s[k, 4], pixel):
                    others += max(peak[k], 0) * gaussian(xc, yc, s[k, 0], s[k, 1], s[k, 5], s[k, 6], s[k, 4], pixel)
            new[i] = peak0[i] * peak[i] / (peak[i] + others) if peak[i] + others > 0 else peak0[i]
        peak = new
    total = 0.0
    xc, yc = near(s[0, 0]), near(s[0, 1])
    r = int(s[0, 2] / 2 / pixel) + 2
    for m in range(max(yc - r, 0), min(yc + r + 1, ny)):
        for l in range(max(xc - r, 0), min(xc + r + 1, nx)):
            if not inside(l, m, s[0, 0], s[0, 1], s[0, 2], s[0, 3], s[0, 4], pixel):
                continue
            g = peak[0] * gaussian(l, m, s[0, 0], s[0, 1], s[0, 5], s[0, 6], s[0, 4], pixel)
            others = 0.0
            for k in range(n):
                if overlap[0, k] and peak[k] > 0 and inside(l, m, s[k, 0], s[k, 1], s[k, 2], s[k, 3], s[k, 4], pixel):
                    others += peak[k] * gaussian(l, m, s[k, 0], s[k, 1], s[k, 5], s[k, 6], s[k, 4], pixel)
            total += sub[m, l] * (g / (g + others) if g + others != 0 else 1.0)
    return peak[0], total


@njit
def half_width(sub, x, y, peak, radius, pixel):
    """Mean half-maximum width (arcsec) from Gaussian interpolation at the half-maximum, as in getsf."""
    xc, yc, half = near(x), near(y), 0.5 * peak
    r = int(radius / pixel) + 1
    ny, nx = sub.shape
    total, n = 0.0, 0
    for m in range(max(yc - r, 1), min(yc + r + 1, ny - 1)):
        for l in range(max(xc - r, 1), min(xc + r + 1, nx - 1)):
            d2 = ((l - x) ** 2 + (m - y) ** 2) * pixel ** 2
            if d2 > radius ** 2 or sub[m, l] < half:
                continue
            q, s = 0, 0.0
            for dm in range(-1, 2):
                for dl in range(-1, 2):
                    v = sub[m + dm, l + dl]
                    if (dl == 0 and dm == 0) or v >= half or v <= 1e-30:
                        continue
                    e2 = ((l + dl - xc) ** 2 + (m + dm - yc) ** 2) * pixel ** 2 - d2
                    value = d2 + e2 / (np.log(sub[m, l]) - np.log(v)) * (np.log(sub[m, l]) - np.log(half))
                    if value >= 0:
                        s += np.sqrt(value)
                        q += 1
            if q:
                total += s / q
                n += 1
    return 2 * total / n if n >= 4 else np.nan


def measure(image, k, beam, pixel, sources):
    """Total flux (sum of pixels), peak, and half-maximum width (arcsec) of source k in its footprint; sources: x, y,
    FOOA, FOOB, THETA, AFWHM, BFWHM."""
    x, y, a = sources[k, :3]
    margin = int(a / (2 * pixel)) + int(210 / pixel)
    x0, y0 = max(int(x) - margin, 0), max(int(y) - margin, 0)
    sub = image[y0:int(y) + margin + 1, x0:int(x) + margin + 1]
    d = np.maximum(abs(sources[:, 0] - x), abs(sources[:, 1] - y))
    others = np.flatnonzero((d < margin + 90 / pixel) & (sources[:, 2] > 0) & (np.arange(len(sources)) != k))
    local = sources[np.r_[k, others]].copy()
    local[:, 0] -= x0
    local[:, 1] -= y0
    own = np.zeros(sub.shape, bool)
    add_footprint(own, *local[0, :5], pixel)
    mask = own.copy()
    for s in local[1:]:
        add_footprint(mask, *s[:5], pixel)
    nr = int(round(beam / pixel))
    need = mask & binary_dilation(own, iterations=nr + 1) if (mask & ~own).any() else own
    rest = sub - background(sub, mask, need, own, nr)
    near_enough = ((local[:, 0] >= 0) & (local[:, 1] >= 0) & (local[:, 0] < sub.shape[1] - 1)
                   & (local[:, 1] < sub.shape[0] - 1)
                   & (np.hypot(local[:, 0] - local[0, 0], local[:, 1] - local[0, 1]) * pixel < 0.5 * (local[:, 2] + a)))
    near_enough[0] = True
    local = local[near_enough]
    local[:, 5:7] = np.maximum(local[:, 5:7], 0.7 * beam)
    peak, total = deblended(rest, local, pixel)
    width = half_width(rest, local[0, 0], local[0, 1], peak, 0.5 * np.sqrt(local[0, 2] * local[0, 3]), pixel)
    return total, peak, width


def measurements_of(k):
    """Total fluxes (Jy), peaks (MJy/sr), and widths (arcsec) of source k at 250 um (at the resolution of 350 um) and at
    350 um."""
    unit = 1e6 * np.radians(FIELD['pixel'] / 3600) ** 2
    a, b = (measure(FIELD[band], k, BEAM[350], FIELD['pixel'], FIELD['sources']) for band in BANDS)
    return a[0] * unit, b[0] * unit, a[1], b[1], a[2], b[2]


# ------------------------------------------------------------------ masses
def temperature(ratio):
    """Temperature (K) of the emission with the flux ratio F(250) / F(350)."""
    t = np.geomspace(3.0, 100.0, 3000)
    r = hicorrect.planck(t, 250) * hicorrect.cnu(250) / (hicorrect.planck(t, 350) * hicorrect.cnu(350))
    return np.interp(ratio, r, t)


def isothermal_mass(f350, t, distance):
    """Mass (Msun) of an optically thin isothermal source with the total flux f350 (Jy) at 350 um."""
    column = f350 * 1e-6 / (hicorrect.planck(t, 350) * hicorrect.cnu(350))                    # cm^-2 sr
    return column * (distance * PC_CM) ** 2 * hicorrect.MU_H2 * hicorrect.AMU / MSUN


# --------------------------------------------------------------------- main
def read_image(path):
    data, header = fits.getdata(path, header=True)
    pixel = abs(header.get('CDELT1', header.get('CD1_1', 0))) * 3600
    if not pixel > 0:
        raise SystemExit('no pixel size in %s' % path)
    return np.nan_to_num(np.squeeze(data).astype(float)), pixel


def compare(path, cat, mass, flux_mass, density_mass):
    """Derived and true masses of injected cores."""
    rows = [line.split() for line in open(path) if line.strip() and line[0] != '#']
    x, y, true = (np.array([float(r[c]) for r in rows]) for c in (2, 3, 8))
    d = np.hypot(x[:, None] - cat.x, y[:, None] - cat.y)
    k = np.where(d.min(1) < 5, d.argmin(1), -1)
    both = np.isfinite(flux_mass) & np.isfinite(density_mass)
    print('Injected cores: %d, detected %d, with masses %d'
          % (len(true), (k >= 0).sum(), ((k >= 0) & np.isfinite(mass)[k]).sum()))
    print('  derived / true mass: median (16th-84th percentiles), fraction within a factor of 1.5')
    for name, m, use in (('M_FLUX', flux_mass, both), ('M_DENS, the same cores', density_mass, both),
                         ('M_DENS, all other cores', density_mass, ~np.isfinite(flux_mass)),
                         ('MASS, all cores', mass, np.isfinite(mass))):
        ok = (k >= 0) & use[k] & np.isfinite(m)[k]
        r = m[k[ok]] / true[ok]
        if len(r) > 2:
            print('    %-24s %4d   %.2f (%.2f-%.2f)   %3.0f%%'
                  % (name, len(r), *np.percentile(r, [50, 16, 84]), 100 * np.mean(abs(np.log(r)) < np.log(1.5))))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('catalog')
    ap.add_argument('--image250', required=True, help='observed image at 250 um, 18.2 arcsec')
    ap.add_argument('--image350', required=True, help='observed image at 350 um, 24.9 arcsec')
    ap.add_argument('--distance', type=float, required=True, help='distance of the cloud (pc)')
    ap.add_argument('--density', help='surface density image at 13.5 arcsec used by getsf; needed for flag 16')
    ap.add_argument('--no-aperture', action='store_true', help='no aperture corrections')
    ap.add_argument('--truth', help='truth table of injected cores')
    ap.add_argument('--out', default='core_masses.txt')
    args = ap.parse_args()

    cat = Catalog(args.catalog)
    added = GetsfTable(cat.path[:-len('.cat')] + '.add.cat')
    s = SUFFIX['350']
    use = cat.measurable(SUFFIX['250']) & cat.measurable(s)
    dense = cat.measurable('03')
    sources = np.c_[cat.x - 1, cat.y - 1, cat.col('FOOA' + s), cat.col('FOOB' + s), cat.col('THETA' + s),
                    cat.col('AFWHM' + s), cat.col('BFWHM' + s)]
    sources[~cat.signal(s), 2] = -1                 # no footprint: neither measured nor masked as a neighbor
    image250, pixel = read_image(args.image250)
    image350, pixel350 = read_image(args.image350)
    if image250.shape != image350.shape or abs(pixel / pixel350 - 1) > 1e-4:
        raise SystemExit('the images must have the same size and the same pixels')
    kernel = np.sqrt(BEAM[350] ** 2 - BEAM[250] ** 2) / 2.3548200450309493 / pixel
    FIELD.update({'250': gaussian_filter(image250, kernel), '350': image350, 'pixel': pixel, 'sources': sources})
    index = np.flatnonzero(use)
    print('%d sources; measurable at 250 and 350 um: %d; at 13.5 arcsec: %d; both: %d'
          % (len(use), use.sum(), dense.sum(), (use & dense).sum()), flush=True)
    if 'fork' in multiprocessing.get_all_start_methods():
        with multiprocessing.get_context('fork').Pool() as pool:
            values = pool.map(measurements_of, index, chunksize=4)
    else:
        values = [measurements_of(k) for k in index]
    data = np.full((len(use), 6), np.nan)
    data[index] = np.reshape(values, (-1, 6))
    flux, peak, width = data[:, :2], data[:, 2:4], data[:, 4:]
    if not args.no_aperture:
        radius = 0.5 * np.sqrt(np.maximum(sources[:, 2] * sources[:, 3], 0))
        for c, b in enumerate(BANDS):
            for v in (flux, peak):
                v[:, c] /= np.interp(radius, RADII, ENCIRCLED[b])

    with np.errstate(all='ignore'):
        t = np.where((flux > 0).all(1), temperature(flux[:, 0] / flux[:, 1]), np.nan)
        t = np.where((t >= T_RANGE[0]) & (t <= T_RANGE[1]), t, np.nan)
        flux_mass = isothermal_mass(flux[:, 1], t, args.distance) / CONSTANT
        density_mass = np.where(dense, cat.col('FXT_ALT03'), np.nan) / np.where(use, *CONSTANT_DENS)
        density_mass[~(density_mass > 0)] = np.nan
        mass = np.where(np.isfinite(flux_mass), flux_mass, density_mass)
        star = cat.detected('01', 3.0) & (cat.col('FXP_BST01') < 1e10)
        weak = cat.col('SIGNM03') <= MIN_SIGNIFICANCE
        doubtful = np.zeros(len(use), bool)
        if args.density:
            from core_sizes import MAX_X350, MIN_BRIGHTNESS, SIGNIFICANT, relative_brightness
            h2 = cat.col('AFWHM03') * cat.col('BFWHM03')
            x350 = np.sqrt(cat.col('AFWHM05') * cat.col('BFWHM05')
                           / (np.maximum(h2 - BEAM[160] ** 2, 0) + BEAM[350] ** 2))
            doubtful = ((x350 > MAX_X350) & (relative_brightness(cat, args.density, args.distance) > MIN_BRIGHTNESS)
                        & (cat.col('SIGNM03') <= SIGNIFICANT))
    flag = 1 * ~np.isfinite(mass) + 2 * star + 8 * weak + 16 * doubtful
    origin = np.where(np.isfinite(flux_mass), 1, 2)

    columns = [cat.col(c) for c in ('NO', 'WCS_ACOOR', 'WCS_DCOOR')]
    values = [np.nan_to_num(v) for v in (mass, flux_mass, density_mass, *flux.T, t, *peak.T, *width.T,
                                         cat.col('SIGNM03'), cat.col('PEAK_BGF03', added))]
    with open(args.out, 'w') as f:
        f.write('# core_masses.py: masses of the sources of %s\n' % os.path.abspath(args.catalog))
        f.write('# M_FLUX: from total fluxes at 250 um (at 24.9 arcsec) and 350 um in the getsf footprints of 350 um,'
                ' divided by %g; aperture corrections: %s\n' % (CONSTANT, 'no' if args.no_aperture else 'yes'))
        f.write('# M_DENS: FXT_ALT03 / %g (sources with M_FLUX) or / %g (all others); distance %g pc\n'
                % (*CONSTANT_DENS, args.distance))
        f.write('# MASS = M_FLUX (FROM = 1) or M_DENS (FROM = 2); masses in Msun; F250, F350 in Jy; T in K;'
                ' P250, P350 in MJy/sr; W250, W350 in arcsec; BGF03 in cm^-2; 0 = not derived; FLAG: see core_masses.py\n')
        f.write('#  NO   WCS_ACOOR    WCS_DCOOR       MASS FROM     M_FLUX     M_DENS       F250       F350      T'
                '       P250       P350   W250   W350   SIGNM03      BGF03  FLAG\n')
        for i in np.flatnonzero(use | dense):
            m, *rest = (v[i] for v in values)
            f.write('%5d %11.6f %12.6f %10.4f %4d %10.4f %10.4f %10.4f %10.4f %6.2f %10.3f %10.3f %6.2f'
                    ' %6.2f %9.2f %10.3e %5d\n' % (*(c[i] for c in columns), m, origin[i], *rest, flag[i]))
    listed = use | dense
    print('%d sources with masses; flags: %s' % ((listed & np.isfinite(mass)).sum(), ', '.join(
        '%d: %d' % (v, (listed & (flag & v > 0)).sum()) for v in (1, 2, 8, 16))))
    for number, name in ((1, 'M_FLUX'), (2, 'M_DENS')):
        good = listed & (flag == 0) & (origin == number)
        if good.any():
            print('  without flags, MASS = %s: %d sources, median %.3g Msun (16th-84th percentiles %.3g-%.3g)'
                  % (name, good.sum(), *np.percentile(mass[good], [50, 16, 84])))
    if not args.density:
        print('doubtful sources on filaments are not flagged without --density')
    print('table written: %s' % args.out)
    if args.truth:
        compare(args.truth, cat, mass, flux_mass, density_mass)


if __name__ == '__main__':
    main()
