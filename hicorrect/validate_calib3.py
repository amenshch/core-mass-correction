#!/usr/bin/env python3
"""validate_calib3.py -- compare the corrections on the models, where the answer is known.

The simulated sky cannot decide between the corrections. It is built from the analytic prescription that hicorrect embodies, so it
agrees with that correction by construction wherever the prescription is right, and it carries its own superposition bias
everywhere else. The grid of radiative transfer models is the only ground truth. This script applies the corrections to each node
and measures what is left. Run it on grids that did not enter the calibration: the subdivision grid, whose parameters lie between
those of the main grid, or one rung of the ladder of radiation fields with the calibration and the temperature term fitted without
it.

For every node it forms

    uncorrected:            C = Sigma_fine ,
    hicorrect, coarse:      C = Sigma_fine + ( f( Sigma_coarse ) - 1 ) Sigma_coarse ,
    hicorrect, fine:        C = f( Sigma_fine ) Sigma_fine ,
    hicorrect, reshaped:    C = Sigma_fine + D ,  D the coarse correction redistributed with the shape of the fine one ,
    hicorrect3:             C = f( Sigma_fine, T_fine, log10 ( Sigma_fine / Sigma_coarse ) ) Sigma_fine ,
    hires, corrected:       C = the image that hires corrected within the reconstruction (no factor applied here) ,

with f the analytic relation of hicorrect.py, and the factor of hicorrect3 the harvested table applied exactly as hicorrect3.py
applies it. The first five start from the uncorrected images of hires. Since 8 December 2026, hires complete writes them
without a suffix (hi.surface.density.r*.fits and hi.temperature.r*.fits) together with the corrected image (.correct) and the
factors (hi.surface.density.r*.cfactor.fits), and the presence of the factors identifies such a run; the versions of 6-7
December named them with the suffix .nocorr, which is used next; the images of still earlier versions (no suffix, no factors)
are used last, and the last row is then undefined. It reports the relative residual against the true
surface density at the fine resolution in three forms.

  Integrated over the mask, the corrected divided by the true surface density, its median and percentiles over the nodes.

  Radial profiles about the peak of the true image, stacked over the nodes by taking the median in each annulus. A stacked profile
  can hide rings, because the radius of a ring scales with the size of the core and differs from node to node.

  The core mass of each node: the sum over the mask, which covers the footprint of the core in the convolved true image, of the
  surface density less the median in a ring just outside the mask, divided by the same measurement on the true image. The
  reshaped correction D starts from ( f( Sigma_fine ) - 1 ) Sigma_fine and is rescaled three times so that, smoothed to the
  coarse resolution, it equals the coarse correction.

  The same core mass with the footprint misjudged, as it is in a real image whose background has to be estimated: the mask
  shrunk or grown by a fraction of its own equivalent radius, so that concentrated and nearly uniform models are misjudged
  alike, with the background taken just outside the misjudged footprint. The change of the mass from
  one footprint to another is an error that no correction removes, and it sets the scale against which the differences between
  corrections should be judged.

  The core mass with the footprint misjudged, again, in five bins of the contrast of the core, with equal numbers of nodes. The
  contrast is the true core mass over the mass of the background within the correct footprint: the median of the background ring
  times the number of pixels in the footprint. A low contrast makes the mass sensitive to any error that grows with the area of the
  footprint. The contrast and the core masses of every node are written to a third file, <output file>.footprint.txt.

  The ring of each node, measured in units of its own size. The half radius r_h is where the true profile, less its outer level,
  falls to half its central value; the ring residual is the median residual between 0.5 and 1.5 r_h, the central one the median
  within 3 arcsec, and their difference is positive where the correction leaves a donut. Its median and percentiles over the nodes
  are reported, with the fraction of nodes where it exceeds 0.1.

  The same quantities for every node are written to a second file, <output file>.nodes.txt, one line per node: the node, the true
  peak surface density, the half radius r_h, the equivalent radius of the mask, and for each correction the central residual
  (within 3 arcsec), the ring residual (between 0.5 and 1.5 r_h) and the largest residual of the radial profile within 3 r_h. They
  allow the results to be split by the size of the core.

  The nodes that cannot be measured are listed in <output file>.skipped.txt, one line per node with the reason.

Requires hicorrect.py (or the earlier hicorrect2.py) and hicorrect3.py in the same directory, and the harvested calibration table.

Usage:

    python3 validate_calib3.py <root directory> <calibration table> <output file> [<node> ...]
"""

import os
import sys

import numpy as np
from astropy.io import fits
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from hicorrect import build_relation_t
except ImportError:
    from hicorrect2 import build_relation_t
from hicorrect3 import Calibration

BANDS = [160.0, 250.0, 350.0, 500.0]
CFG = ["+hires/+hires.cfg", "+hires.cfg", "+hires/+results/+hires.cfg"]
RESULTS = ["+hires/+results", "+hires", "+results", ""]
TRUE_FINE = "nc.surfdens.r%sx0.rs3p0as.fits"
MASK = "nc.surfdens.bsl.r%sx0.rs3p0as.mask.fits"
SD = ("hi.surface.density.r%s.nocorr.fits", "hi.surface.density.r%s.fits")     # uncorrected: 6-7 December 2026; other
TEMP = ("hi.temperature.r%s.nocorr.fits", "hi.temperature.r%s.fits")
SDHIRES = "hi.surface.density.r%s.correct.fits"                                 # corrected within hires
CFACTOR = "hi.surface.density.r%s.cfactor.fits"                                 # written by hires since 8 December 2026

PIX = 3.0
REDGE = np.arange(0.0, 240.0, 6.0)        # annuli about the center of the core, arcsec
KEYS = ("u", "h2c", "h2f", "h2r", "h3", "hh")
LABELS = ("uncorrected", "hicorrect, coarse", "hicorrect, fine", "hicorrect, reshaped", "hicorrect3", "hires, corrected")
NRESHAPE = 3                              # iterations of the reshaping of the coarse correction
BGWIDTH = 5                               # width in pixels of the ring outside the mask where the background is measured
FOOTSHIFT = (-0.5, -0.25, 0.25, 0.5, 1.0) # footprint errors tested, in units of the equivalent radius of the footprint:
                                          # the mask shrunk (negative) or grown (positive) by that fraction of its radius


def tag(beam):
    return ("%.1f" % beam).replace(".", "p")


def read_cfg(path):
    rows = []
    for line in open(path):
        c = line.split()
        if len(c) >= 5 and c[0] in ("+", "-"):
            rows.append({"use": c[0] == "+", "wave": float(c[1]), "beam": float(c[2])})
    return rows


def find(node, name):
    for sub in RESULTS:
        p = os.path.join(node, sub, name) if sub else os.path.join(node, name)
        if os.path.isfile(p):
            return p
    return None


def resolve(node):
    """The files of one node, or the reason why it cannot be measured."""
    cfg = None
    for rel in CFG:
        p = os.path.join(node, *rel.split("/"))
        if os.path.isfile(p):
            cfg = p
            break
    if cfg is None:
        return "no +hires.cfg"
    rows = [r for r in read_cfg(cfg) if r["use"]]
    if len(rows) < 3:
        return "fewer than three wavebands marked '+'"
    rows.sort(key=lambda r: r["wave"])
    coarse, fine = rows[-1]["beam"], rows[0]["beam"]
    out = {"coarse": coarse, "fine": fine}
    current = find(node, CFACTOR % tag(fine)) is not None          # hires since 8 December 2026: no suffix
    nocorr = not current and find(node, SD[0] % tag(fine)) is not None
    k = 0 if nocorr else 1
    for key, name in (("sd_f", SD[k] % tag(fine)), ("sd_c", SD[k] % tag(coarse)), ("t_f", TEMP[k] % tag(fine)),
                      ("true", TRUE_FINE % tag(fine)), ("mask", MASK % tag(fine))):
        p = find(node, name)
        if p is None and key != "mask":
            return "missing " + name
        out[key] = p
    out["sd_h"] = find(node, SDHIRES % tag(fine)) if (current or nocorr) else None
    return out


def getdata(path):
    return np.array(fits.getdata(path), float).squeeze()


def reshape(template, dc, fine, coarse):
    """The coarse correction dc redistributed with the shape of a template at the fine resolution.

    The result D is positive, follows the template, and returns dc when smoothed from the fine to the coarse resolution:
    D <- D dc / (G * D), repeated NRESHAPE times from D = template, with G the Gaussian of FWHM (coarse^2 - fine^2)^1/2. The amount
    of correction in every coarse beam is therefore the calibrated one, and only its distribution within the beam changes.
    """
    sigma = np.sqrt(coarse ** 2 - fine ** 2) / 2.3548 / PIX
    d = np.maximum(template, 0.0)
    floor = 1.0e-6 * max(dc.max(), 1.0)
    for _ in range(NRESHAPE):
        d = d * dc / np.maximum(ndimage.gaussian_filter(d, sigma, mode="nearest"), floor)
    return d


def half_radius(tr, rr, good):
    """The radius at which the true profile, less its outer level, falls to half its central value, in arcsec."""
    edges = np.arange(0.0, rr[good].max() + PIX, PIX)
    prof = np.array([np.median(tr[good & (rr >= a) & (rr < a + PIX)]) if (good & (rr >= a) & (rr < a + PIX)).any()
                     else np.nan for a in edges])
    ok = np.isfinite(prof)
    if ok.sum() < 4:
        return np.nan
    level = np.nanmedian(prof[ok][-max(3, ok.sum() // 5):])
    rel = (prof - level) / max(prof[0] - level, 1.0e-30)
    below = np.nonzero(ok & (rel <= 0.5))[0]
    return edges[below[0]] if len(below) else np.nan


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        return
    args = sys.argv[1:]
    root, table, out, names = args[0], args[1], args[2], args[3:]
    cal = Calibration(table)
    fitted, factor, tfit = build_relation_t(BANDS)

    if names:
        nodes = [os.path.join(root, s) for s in names]
    else:
        nodes = []
        for p, dirs, files in os.walk(root):
            dirs[:] = [x for x in dirs if not x.startswith(".") and not x.startswith("+")]
            if os.path.isfile(os.path.join(p, *CFG[0].split("/"))) or os.path.isfile(os.path.join(p, CFG[1])):
                nodes.append(p)
        nodes = sorted(set(nodes))

    prof = {k: [] for k in KEYS}
    integ, rings, cmass = [], [], []
    shifted = {k: [] for k in FOOTSHIFT}
    rfoot = []
    pernode = []
    perfoot = []                          # node, contrast, peak contrast, footprint radius, mass ratios of KEYS at each FOOTSHIFT
    used = 0
    skipped = {}
    skiplist = []
    for nd in nodes:
        info = resolve(nd)
        if isinstance(info, str):
            skipped[info] = skipped.get(info, 0) + 1; skiplist.append((os.path.relpath(nd, root), info))
            continue
        try:
            sf, sc = getdata(info["sd_f"]), getdata(info["sd_c"])
            tf, tr = getdata(info["t_f"]), getdata(info["true"])
            sh = getdata(info["sd_h"]) if info["sd_h"] is not None else np.full(sf.shape, np.nan)
        except Exception as exc:
            why = "unreadable image (%s)" % type(exc).__name__
            skipped[why] = skipped.get(why, 0) + 1; skiplist.append((os.path.relpath(nd, root), why))
            continue
        valid = (sf > 0.0) & (sc > 0.0) & (tf > 0.0) & (tr > 0.0)
        valid &= np.isfinite(sf) & np.isfinite(sc) & np.isfinite(tf) & np.isfinite(tr)
        inmask = getdata(info["mask"]) > 0.0 if info["mask"] is not None else valid.copy()
        good = valid & inmask
        if good.sum() < 100:
            why = "fewer than 100 valid pixels in the mask"
            skipped[why] = skipped.get(why, 0) + 1; skiplist.append((os.path.relpath(nd, root), why))
            continue
        sf1, sc1, tf1 = np.where(valid, sf, 1.0e21), np.where(valid, sc, 1.0e21), np.where(valid, tf, 14.0)
        fc = np.interp(np.log10(sc1), np.log10(fitted), factor, left=factor[0], right=factor[-1])
        ff = np.interp(np.log10(sf1), np.log10(fitted), factor, left=factor[0], right=factor[-1])
        f3 = cal.three(sf1, tf1, sc1)[0]
        dc = np.where(valid, (fc - 1.0) * sc, 0.0)
        cur = {"u": sf, "h2c": sf + dc, "h2f": ff * sf,
               "h2r": sf + reshape(np.where(valid, (ff - 1.0) * sf, 0.0), dc, info["fine"], info["coarse"]),
               "h3": f3 * sf, "hh": sh}
        iy, ix = np.unravel_index(int(np.argmax(np.where(good, tr, 0.0))), tr.shape)
        ny, nx = tr.shape
        gy, gx = np.mgrid[0:ny, 0:nx]
        rr = np.hypot(gy - iy, gx - ix) * PIX
        rows = {k: [] for k in cur}
        for a, b in zip(REDGE[:-1], REDGE[1:]):
            m = good & (rr >= a) & (rr < b)
            for k in cur:
                rows[k].append(np.median(cur[k][m] / tr[m]) - 1.0 if m.sum() >= 8 else np.nan)
        for k in cur:
            prof[k].append(rows[k])
        rh = half_radius(tr, rr, good)
        mc = good & (rr < 3.0)
        mr = good & (rr >= 0.5 * rh) & (rr < 1.5 * rh) if np.isfinite(rh) else np.zeros_like(good)
        if mc.sum() >= 1 and mr.sum() >= 8:
            rings.append([np.median(cur[k][mr] / tr[mr]) - np.median(cur[k][mc] / tr[mc]) for k in KEYS])
        rmid = 0.5 * (REDGE[:-1] + REDGE[1:])
        cols = []
        for k in KEYS:
            cen = np.median(cur[k][mc] / tr[mc]) - 1.0 if mc.sum() >= 1 else np.nan
            rng = np.median(cur[k][mr] / tr[mr]) - 1.0 if mr.sum() >= 8 else np.nan
            within = np.array(rows[k])[rmid <= 3.0 * rh] if np.isfinite(rh) else np.array([])
            peak = np.nanmax(within) if np.isfinite(within).any() else np.nan
            cols += [cen, rng, peak]
        pernode.append((os.path.relpath(nd, root), float(tr[iy, ix]), rh, np.sqrt(inmask.sum() / np.pi) * PIX, cols))
        integ.append([cur[k][good].sum() / tr[good].sum() for k in KEYS])
        ring = ndimage.binary_dilation(inmask, iterations=BGWIDTH) & ~inmask & valid
        if ring.sum() >= 20:
            mtrue = (tr[good] - np.median(tr[ring])).sum()
            if mtrue > 0.0:
                cmass.append([(cur[k][good] - np.median(cur[k][ring])).sum() / mtrue for k in KEYS])
                req = np.sqrt(inmask.sum() / np.pi)
                rfoot.append(req * PIX)
                bgt = np.median(tr[ring])
                foot_row = np.full((len(FOOTSHIFT), len(KEYS)), np.nan)
                dout = ndimage.distance_transform_edt(~inmask)
                din = ndimage.distance_transform_edt(inmask)
                for n in FOOTSHIFT:
                    foot = ((din > -n * req) if n < 0 else (dout <= n * req)) & valid
                    if foot.sum() < 4:
                        continue
                    dfoot = ndimage.distance_transform_edt(~foot)
                    bg = (dfoot > 0.0) & (dfoot <= BGWIDTH) & valid
                    if bg.sum() >= 20:
                        shifted[n].append([(cur[k][foot] - np.median(cur[k][bg])).sum() / mtrue for k in KEYS])
                        foot_row[FOOTSHIFT.index(n)] = shifted[n][-1]
                perfoot.append((os.path.relpath(nd, root), mtrue / (bgt * good.sum()), tr[iy, ix] / bgt - 1.0, req * PIX,
                                np.array(cmass[-1]), foot_row))
        used += 1
        if used % 100 == 0:
            print(" %d nodes" % used)

    if skipped:
        print("\n nodes not measured:")
        for why, n in sorted(skipped.items(), key=lambda x: -x[1]):
            print("   %6d  %s" % (n, why))
        with open(out + ".skipped.txt", "w") as fh:
            for nd, why in skiplist:
                fh.write("%s  %s\n" % (nd, why))
        print(" the nodes not measured are listed in %s.skipped.txt" % out)
    if used == 0:
        print("\n no node could be measured; nothing is written")
        return
    for k in prof:
        prof[k] = np.array(prof[k])
    integ, rings, cmass = np.array(integ), np.array(rings), np.array(cmass)
    with open(out + ".footprint.txt", "w") as fh:
        fh.write("! validate_calib3.py -- per node: the contrast (true core mass over the background within the footprint), the\n")
        fh.write("! peak contrast (true peak over the background, less 1), the equivalent radius of the mask (arcsec), and the\n")
        fh.write("! core mass ratio at s = 0 (the correct footprint) and%s, for %s in turn\n"
                 % ("".join(" %+.2f" % n for n in FOOTSHIFT), ", ".join(KEYS)))
        for name, c, cp, r, m0, rows in perfoot:
            fh.write("%s %10.4e %10.4e %7.2f" % (name, c, cp, r)
                     + "".join(" %8.4f" % v for v in np.concatenate([m0[None, :], rows]).T.ravel()) + "\n")
    with open(out + ".nodes.txt", "w") as fh:
        fh.write("! validate_calib3.py -- per node: true peak surface density (cm^-2), half radius r_h and equivalent radius of the\n")
        fh.write("! mask (arcsec), then for each correction the residual (corrected / true - 1) at the center (within 3 arcsec), in\n")
        fh.write("! the ring between 0.5 and 1.5 r_h, and the largest residual of the radial profile within 3 r_h\n")
        fh.write("! node  sigma_peak  r_h  r_mask" + "".join("  %s_center %s_ring %s_max" % (k, k, k) for k in KEYS) + "\n")
        for name, speak, rh, rm, cols in pernode:
            fh.write("%s %.4e %.1f %.1f" % (name, speak, rh, rm) + "".join(" %+.4f" % v for v in cols) + "\n")
    with open(out, "w") as fh:
        fh.write("! validate_calib3.py -- the corrections measured on the models\n!\n")
        fh.write("! %d nodes, table %s\n" % (used, os.path.basename(table)))
        fh.write("!\n")
        fh.write("! integrated over the mask, corrected divided by true: median, 16th and 84th percentiles over the nodes\n")
        for k, lab in enumerate(LABELS):
            q = np.nanpercentile(integ[:, k], [16, 50, 84])
            fh.write("!   %-24s %.4f  %.4f %.4f\n" % (lab, q[1], q[0], q[2]))
        fh.write("!\n! core mass over the mask, less the median of a ring of %d pixels just outside it, divided by the same\n"
                 % BGWIDTH)
        fh.write("! measurement on the true image, %d nodes: median, 16th and 84th percentiles over the nodes\n" % len(cmass))
        for k, lab in enumerate(LABELS):
            q = np.nanpercentile(cmass[:, k], [16, 50, 84])
            fh.write("!   %-24s %.4f  %.4f %.4f\n" % (lab, q[1], q[0], q[2]))
        fh.write("!\n! the same core mass with the footprint misjudged: the mask shrunk (negative) or grown (positive) by the\n")
        fh.write("! fraction s of its equivalent radius (median %.0f arcsec, 16th and 84th percentiles %.0f and %.0f), the\n"
                 % tuple(np.percentile(rfoot, [50, 16, 84])))
        fh.write("! background taken just outside the misjudged footprint, divided by the true mass measured with the correct\n")
        fh.write("! mask; median, then 16th and 84th percentiles, over the nodes\n")
        fh.write("!   %-24s" % "s" + "".join(" %22.2f" % n for n in FOOTSHIFT) + "\n")
        for k, lab in enumerate(LABELS):
            row = ""
            for n in FOOTSHIFT:
                if shifted[n]:
                    q = np.nanpercentile(np.array(shifted[n])[:, k], [50, 16, 84])
                    row += "   %6.3f [%5.3f %5.3f]" % tuple(q)
                else:
                    row += " %22s" % "-"
            fh.write("!   %-24s" % lab + row + "\n")
        # the same in bins of the contrast, to show which nodes make the spread when the footprint is misjudged
        con = np.array([p[1] for p in perfoot])
        edges = np.percentile(con, np.linspace(0.0, 100.0, 6))
        fh.write("!\n! the same, in five bins of the contrast of the core (true core mass over the background within the correct\n")
        fh.write("! footprint), with equal numbers of nodes; hicorrect, fine and coarse, and hires, corrected: median, then\n")
        fh.write("! 16th and 84th percentiles\n")
        fh.write("!   %-24s %22.2f" % ("contrast       s", 0.0) + "".join(" %22.2f" % n for n in FOOTSHIFT) + "\n")
        for k in (KEYS.index("h2f"), KEYS.index("h2c"), KEYS.index("hh")):
            fh.write("!   %s\n" % LABELS[k])
            for b in range(5):
                inb = (con >= edges[b]) & ((con < edges[b + 1]) if b < 4 else (con <= edges[b + 1]))
                row = "!   %7.3f - %-14.3f" % (edges[b], edges[b + 1])
                for col in [np.array([p[4][k] for p, i in zip(perfoot, inb) if i])] + \
                           [np.array([p[5][j, k] for p, i in zip(perfoot, inb) if i]) for j in range(len(FOOTSHIFT))]:
                    col = col[np.isfinite(col)]
                    row += ("   %6.3f [%5.3f %5.3f]" % tuple(np.percentile(col, [50, 16, 84]))) if len(col) >= 5 else " %22s" % "-"
                fh.write(row + "\n")
        fh.write("!\n! ring minus center of each node (residual between 0.5 and 1.5 half radii minus residual within 3 arcsec),\n")
        fh.write("! %d nodes: median, 16th and 84th percentiles, and the fraction of nodes above 0.1\n" % len(rings))
        for k, lab in enumerate(LABELS):
            q = np.nanpercentile(rings[:, k], [16, 50, 84])
            above = np.nanmean(rings[:, k] > 0.1) if np.isfinite(rings[:, k]).any() else np.nan
            fh.write("!   %-24s %+.4f  %+.4f %+.4f   %.3f\n" % (lab, q[1], q[0], q[2], above))
        fh.write("!\n! relative residual against the radius from the center of the core, median over the nodes\n")
        fh.write("!%9s" % "radius" + "".join(" %12s" % k for k in ("uncorrect", "hc coarse", "hc fine", "hc reshaped",
                                                              "hicorrect3", "hires corr"))
                 + "\n")
        for i in range(len(REDGE) - 1):
            fh.write(" %9.1f" % (0.5 * (REDGE[i] + REDGE[i + 1]))
                     + "".join(" %12.4f" % np.nanmedian(prof[k][:, i]) for k in KEYS) + "\n")
    print("\n %d nodes written to %s, %s.footprint.txt and %s.nodes.txt" % (used, out, out, out))


if __name__ == "__main__":
    main()
