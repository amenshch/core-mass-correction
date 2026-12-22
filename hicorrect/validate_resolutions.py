#!/usr/bin/env python3
"""validate_resolutions.py -- the correction tested on the hires images of the models at all their resolutions.

The correction was validated on the hires images at 13.5 arcsec (validate_calib3.py). hires produces a consistent set of images
at the resolutions of all observed wavebands, every one of them from the same fit to the wavebands 160 to 500 um, so the
correction should work on each of them in the same way. This script verifies that on every node of a grid. For each resolution O
at which the node has the hires image hi.surface.density.r<O>.fits, it

    corrects the image D_O with the factors F_O = f( D_O ) evaluated on that image, as hicorrect2 does it for G_0 = 10 (the factor
    of hicorrect2.py without the hold at its maximum, as in validate_calib3.py and Table 1 of the paper);

    takes the true surface density at the same O from nc.surfdens.r<O>x0.rs3p0as.fits where it exists, and otherwise convolves
    nc.surfdens.rs3p0as.fits with a Gaussian beam of FWHM O (at 13.5 arcsec, this convolution is compared with
    nc.surfdens.r13p5x0.rs3p0as.fits over the pixels above 1e-3 of its peak, and the differences are reported);

    measures, before and after the correction, the same quantities as Table 1 of the paper: the accuracy ratio of the total surface
    density over the true model footprint at that resolution (nc.surfdens.bsl.r<O>x0.rs3p0as.mask.fits); the accuracy ratio of the
    core mass, the same sum less the median of a ring just outside the footprint, as wide as the beam (at least 5 pixels, 15 arcsec
    as in validate_calib3.py); and the relative error of the surface density at the center (within 3 arcsec of the true peak) and at
    1.55 O from it (21 arcsec for O = 13.5 arcsec).

The medians and the 16th and 84th percentiles over the nodes are written for each resolution, and the values of every node to
<output file>.nodes.txt.

Requires hicorrect2.py in the same directory.

Usage:

    python3 validate_resolutions.py <root directory> <output file> [<node> ...]
"""

import os
import sys

import numpy as np
from astropy.io import fits
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hicorrect2 import build_relation_t

BANDS = [160.0, 250.0, 350.0, 500.0]
CFG = ["+hires/+hires.cfg", "+hires.cfg"]
RESULTS = ["+hires/+results", "+hires", "+results", ""]
BEAMS = (8.4, 9.4, 13.5, 18.2, 24.9, 36.3)    # resolutions of the hires images, arcsec
TRUE = "nc.surfdens.rs3p0as.fits"             # true surface density of the model, at the resolution of the model
TRUE_O = "nc.surfdens.r%sx0.rs3p0as.fits"      # true surface density convolved to O, used when it exists
TRUE_CHECK = TRUE_O % "13p5"
MASK = "nc.surfdens.bsl.r%sx0.rs3p0as.mask.fits"
SD = "hi.surface.density.r%s.fits"
PIX = 3.0                                     # pixel size, arcsec
RCEN = 3.0                                    # radius of the center, arcsec
ROUT = 1.55                                   # distance of the outer point in units of O
MINRING = 5                                   # smallest width of the background ring, pixels


def tag(beam):
    return ("%.1f" % beam).replace(".", "p")


def find(node, name):
    for sub in RESULTS:
        p = os.path.join(node, sub, name) if sub else os.path.join(node, name)
        if os.path.isfile(p):
            return p
    return None


def getdata(path):
    return np.array(fits.getdata(path), float).squeeze()


def convolve(img, beam):
    """The image convolved with a Gaussian beam of FWHM beam (arcsec)."""
    return ndimage.gaussian_filter(img, beam / 2.3548 / PIX, mode="nearest")


def measure(cur, tr, mask, valid, ring):
    """Total, core mass, center and outer relative errors of the image cur against the true image tr."""
    good = valid & mask
    total = cur[good].sum() / tr[good].sum()
    mass = np.nan
    if ring.sum() >= 20:
        mtrue = (tr[good] - np.median(tr[ring])).sum()
        if mtrue > 0.0:
            mass = (cur[good] - np.median(cur[ring])).sum() / mtrue
    return total, mass


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return
    root, out, names = sys.argv[1], sys.argv[2], sys.argv[3:]
    fitted, factor, _ = build_relation_t(BANDS)
    lfit = np.log10(fitted)

    if names:
        nodes = [os.path.join(root, s) for s in names]
    else:
        nodes = []
        for p, dirs, files in os.walk(root):
            dirs[:] = [x for x in dirs if not x.startswith(".") and not x.startswith("+")]
            if any(os.path.isfile(os.path.join(p, *c.split("/"))) for c in CFG):
                nodes.append(p)
        nodes = sorted(set(nodes))

    keys = ("total_u", "total_c", "mass_u", "mass_c", "center_u", "center_c", "outer_u", "outer_c")
    res = {b: {k: [] for k in keys} for b in BEAMS}
    pernode = []
    check = []
    ntrue_o = {}
    used = 0
    for nd in nodes:
        ptrue = find(nd, TRUE)
        if ptrue is None:
            continue
        try:
            true0 = getdata(ptrue)
        except Exception:
            continue
        pcheck = find(nd, TRUE_CHECK)
        row = [os.path.relpath(nd, root)]
        for beam in BEAMS:
            psd, pmask = find(nd, SD % tag(beam)), find(nd, MASK % tag(beam))
            if psd is None or pmask is None:
                row += [np.nan] * len(keys)
                continue
            sd, mask = getdata(psd), getdata(pmask) > 0.0
            if sd.shape != true0.shape or mask.shape != true0.shape:
                row += [np.nan] * len(keys)
                continue
            tr = convolve(true0, beam)
            if beam == 13.5 and pcheck is not None:
                # the images are zero outside the embedding cloud, so the check uses only pixels above 1e-3 of the peak
                ref = getdata(pcheck)
                ok = np.isfinite(ref) & (ref > 1.0e-3 * np.nanmax(ref))
                d = np.abs(tr[ok] / ref[ok] - 1.0)
                check.append((np.max(d), np.median(d), np.max(d[mask[ok]]) if mask[ok].any() else np.nan))
            ptrue_o = find(nd, TRUE_O % tag(beam))
            if ptrue_o is not None:
                tr = getdata(ptrue_o)                  # the convolved true image of the model set, where it exists
                ntrue_o[beam] = ntrue_o.get(beam, 0) + 1
            valid = np.isfinite(sd) & (sd > 0.0) & np.isfinite(tr) & (tr > 0.0)
            good = valid & mask
            if good.sum() < 20:
                row += [np.nan] * len(keys)
                continue
            f = np.interp(np.log10(np.where(valid, sd, 1.0e21)), lfit, factor, left=factor[0], right=factor[-1])
            cor = np.where(valid, f * sd, np.nan)
            width = max(MINRING, int(round(beam / PIX)))
            ring = ndimage.binary_dilation(mask, iterations=width) & ~mask & valid
            iy, ix = np.unravel_index(int(np.argmax(np.where(good, tr, 0.0))), tr.shape)
            gy, gx = np.mgrid[0:tr.shape[0], 0:tr.shape[1]]
            rr = np.hypot(gy - iy, gx - ix) * PIX
            mc = valid & (rr <= RCEN)
            mo = valid & (np.abs(rr - ROUT * beam) <= 0.5 * PIX + 1.0e-6)
            vals = []
            for img in (sd, cor):
                vals.append(measure(img, tr, mask, valid, ring))
            cen = [np.median(img[mc] / tr[mc]) - 1.0 if mc.any() else np.nan for img in (sd, cor)]
            outer = [np.median(img[mo] / tr[mo]) - 1.0 if mo.sum() >= 4 else np.nan for img in (sd, cor)]
            v = [vals[0][0], vals[1][0], vals[0][1], vals[1][1], cen[0], cen[1], outer[0], outer[1]]
            for k, x in zip(keys, v):
                res[beam][k].append(x)
            row += v
        pernode.append(row)
        used += 1
        if used % 100 == 0:
            print(" %d nodes" % used)

    def q(a):
        a = np.array(a, float)
        a = a[np.isfinite(a)]
        if len(a) < 5:
            return "%22s" % "-"
        p = np.percentile(a, [50, 16, 84])
        return "%6.3f (%5.3f-%5.3f)" % tuple(p)

    def m(a):
        a = np.array(a, float)
        a = a[np.isfinite(a)]
        return "%+7.3f" % np.median(a) if len(a) else "%7s" % "-"

    with open(out, "w") as fh:
        fh.write("! validate_resolutions.py -- the correction of the hires images at each resolution O, %d nodes\n" % used)
        if check:
            c = np.array(check, float)
            fh.write("! the true image convolved here to 13.5 arcsec, against %s, over pixels above 1e-3 of its peak in %d\n"
                     "! nodes: largest relative difference %.2e, median over the nodes of the median difference %.2e, largest\n"
                     "! within the footprint %.2e\n" % (TRUE_CHECK, len(c), np.nanmax(c[:, 0]), np.nanmedian(c[:, 1]),
                                                         np.nanmax(c[:, 2])))
        fh.write("! true images read from %s instead of convolved here, nodes per O: %s\n"
                 % (TRUE_O % "<O>", ", ".join("%g: %d" % (b, ntrue_o.get(b, 0)) for b in BEAMS)))
        fh.write("! total and core mass: accuracy ratios, median (16th-84th percentiles) over the nodes; center (within %.0f\n"
                 "! arcsec of the peak) and outer (%.2f O from it): median relative errors; u: uncorrected, c: corrected\n"
                 % (RCEN, ROUT))
        fh.write("!     O  nodes   %-22s %-22s %-22s %-22s  center_u center_c  outer_u  outer_c\n"
                 % ("total_u", "total_c", "mass_u", "mass_c"))
        for beam in BEAMS:
            r = res[beam]
            n = np.isfinite(np.array(r["total_c"], float)).sum() if r["total_c"] else 0
            fh.write("  %5.1f  %5d   %s %s %s %s  %s  %s  %s  %s\n"
                     % (beam, n, q(r["total_u"]), q(r["total_c"]), q(r["mass_u"]), q(r["mass_c"]),
                        m(r["center_u"]), m(r["center_c"]), m(r["outer_u"]), m(r["outer_c"])))
    with open(out + ".nodes.txt", "w") as fh:
        fh.write("! validate_resolutions.py -- per node, for each O of %s: %s\n" % (" ".join("%g" % b for b in BEAMS),
                                                                                    " ".join(keys)))
        for row in pernode:
            fh.write(row[0] + "".join(" %8.4f" % x for x in row[1:]) + "\n")
    print("\n %d nodes written to %s and %s.nodes.txt" % (used, out, out))


if __name__ == "__main__":
    main()
