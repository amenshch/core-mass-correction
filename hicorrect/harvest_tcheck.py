#!/usr/bin/env python3
"""harvest_tcheck.py -- compare the corrected dust temperatures of the model grid with the mass-weighted temperatures of the models.

The correction of Eq. (10) of the paper gives, besides the corrected surface density, the corrected temperature T_C at which the
corrected surface density reproduces the intensity of the reference waveband (500 um). This script tests T_C on the radiative
transfer models of the grid, whose temperatures are known in every cell.

For every node, the spherical model (the core and its envelope) is read from mc.denstemps.tab, and two images are made on the
pixels of the true surface density image of the finest resolution:

    S  = int n dz           the surface density of H2, in cm^-2,
    ST = int n T dz         the same weighted by the dust temperature,

by summing, for each impact parameter, the chord lengths through the spherical cells. Both are sampled on 5 x 5 points in each
pixel and convolved with the Gaussian beam of the finest resolution, and their ratio is the mass-weighted temperature <T> at that
resolution. As a check of the geometry, the convolved S is compared with the true image nc.surfdens.r13p5x0.rs3p0as.fits; their
median ratio inside the mask of the footprint should be close to 1.

The temperature T fitted by hires at the finest resolution is then corrected with the factor F of the node's radiation field
(Eq. (9) and (10) of the paper, the relation of hicorrect.py for the wavebands marked '+' in the hires configuration), and the
differences T - <T> and T_C - <T> are measured at the center of the model and over its footprint (the mask). If hires wrote its
own corrected temperature, hi.temperature.r13p5.correct.fits, the difference T_hires,C - <T> is measured too.

Usage:

    python3 harvest_tcheck.py [-g0=<G_0>] <root directory> <output file> [<node> <node> ...]

With no node names, the tree below the root is walked, and every directory that holds mc.denstemps.tab and a hires configuration
is taken to be a node. The radiation field is G_0 = 10 by default, that of the subdivision grid. Requires harvest_calib3.py and
hicorrect.py in the same directory.
"""

import os
import re
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import harvest_calib3 as HC
import hicorrect as H

AUCM = 1.495978707e13          # cm per au
TABLE = "mc.denstemps.tab"
TCORR = "hi.temperature.r%s.correct.fits"
NSUB = 5                       # samples per pixel along each axis
NPROF = 4000                   # impact parameters of the projected profiles


def read_model(path):
    """Cell-centered radii (cm), number densities of H2 (cm^-3), dust temperatures (K), and the distance (pc)."""
    dist = None
    rows = []
    for line in open(path, errors="replace"):
        if line.lstrip().startswith("!"):
            m = re.search(r"Distance \(pc\):\s*([0-9.Ee+-]+)", line)
            if m:
                dist = float(m.group(1))
            continue
        c = line.split()
        if len(c) >= 12:
            rows.append((float(c[1]), float(c[7]), float(c[11])))
    if dist is None or not rows:
        raise ValueError("cannot read %s" % path)
    r, n, t = np.array(rows).T
    return r, n, t, dist


def projected_profiles(r, n, t):
    """S(p) = int n dz and ST(p) = int n T dz against the impact parameter p (cm), from the chords through the spherical cells."""
    edge = np.empty(len(r) + 1)
    edge[0] = 0.0
    edge[1:-1] = 0.5 * (r[:-1] + r[1:])
    edge[-1] = r[-1] + (r[-1] - edge[-2])
    p = np.concatenate([[0.0], np.geomspace(1.0e-4 * edge[-1], edge[-1], NPROF - 1)])
    half = np.sqrt(np.clip(edge[None, :] ** 2 - p[:, None] ** 2, 0.0, None))       # half-chord to each edge
    chord = 2.0 * (half[:, 1:] - half[:, :-1])                                       # path length through each shell
    return p, chord @ n, chord @ (n * t), edge[-1]


def model_images(info, r, n, t, dist):
    """The convolved images S and ST on the pixels of the true image of the finest resolution, and that image's header."""
    hdr = fits.getheader(info["true_fine"])
    ny, nx = hdr["NAXIS2"], hdr["NAXIS1"]
    pix_as = abs(hdr["CDELT2"]) * 3600.0
    pix_cm = pix_as * dist * AUCM
    cx, cy = hdr["CRPIX1"] - 1.0, hdr["CRPIX2"] - 1.0                                # the center of the model, 0-based
    p, s_p, st_p, rmax = projected_profiles(r, n, t)
    off = (np.arange(NSUB) + 0.5) / NSUB - 0.5
    S = np.zeros((ny, nx))
    ST = np.zeros((ny, nx))
    yy, xx = np.mgrid[0:ny, 0:nx]
    for dy in off:
        for dx in off:
            rr = np.hypot(xx + dx - cx, yy + dy - cy) * pix_cm
            S += np.interp(rr, p, s_p, right=0.0)
            ST += np.interp(rr, p, st_p, right=0.0)
    S /= NSUB ** 2
    ST /= NSUB ** 2
    sig = info["fine"] / pix_as / np.sqrt(8.0 * np.log(2.0))
    center = (int(round(cy)), int(round(cx)))
    return gaussian_filter(S, sig, mode="constant"), gaussian_filter(ST, sig, mode="constant"), hdr, center


def check_node(node, g0):
    info = HC.resolve(node)
    if not info["ok"]:
        return None, info["why"]
    table = os.path.join(node, TABLE)
    if not os.path.isfile(table):
        return None, "missing %s" % TABLE
    r, n, t, dist = read_model(table)
    S, ST, hdr, (jc, ic) = model_images(info, r, n, t, dist)
    true = HC.getdata(info["true_fine"])
    tfit = HC.getdata(info["t_fine"])
    sdf = HC.getdata(info["sd_fine"])
    if tfit.shape != S.shape or sdf.shape != S.shape:
        return None, "the hires images do not match the true image"
    good = (S > 0.0) & (tfit > 0.0) & (sdf > 0.0) & np.isfinite(tfit) & np.isfinite(sdf)
    if info["mask"] is not None:
        good &= HC.getdata(info["mask"]) > 0.0
    if good.sum() < 5 or not good[jc, ic]:
        return None, "too few valid pixels, or the center is not valid"
    tm = np.where(S > 0.0, ST / np.where(S > 0.0, S, 1.0), 0.0)
    cfgs = [os.path.join(node, *c.split("/")) for c in HC.CFG]
    cfg = HC.read_cfg(next(c for c in cfgs if os.path.isfile(c)))
    waves = sorted(rw["wave"] for rw in cfg if rw["use"])
    fitted, factor = H.relation_for(waves)
    logs = np.log10(np.where(good, sdf, 1.0))
    F = np.interp(logs, np.log10(fitted), factor) * H.field_factor(logs, g0)
    wref = waves[-1]
    tc = H.invplanck(H.planck(np.where(good, tfit, 10.0), wref) / F, wref)
    p = HC.find(node, TCORR % HC.tag(info["fine"]))
    th = HC.getdata(p) if p else None
    w = np.where(good, S, 0.0)
    w /= w.sum()
    ratio = np.median((S / np.where(true > 0.0, true, np.nan))[good])

    def stats(img):
        if img is None or img.shape != S.shape:
            return np.nan, np.nan
        return img[jc, ic] - tm[jc, ic], np.sum(w * (img - tm))      # at the center, and mass-weighted over the footprint

    return dict(node=os.path.basename(os.path.normpath(node)), check=ratio, scen=true[jc, ic], tmcen=tm[jc, ic],
                npix=int(good.sum()), fit=stats(tfit), cor=stats(tc), hir=stats(th)), None


def main():
    args = sys.argv[1:]
    g0 = 10.0
    if args and args[0].startswith("-g0="):
        g0 = float(args.pop(0)[4:])
    if len(args) < 2:
        sys.exit(__doc__)
    root, out, nodes = args[0], args[1], args[2:]
    if not nodes:
        nodes = sorted(d for d, _, f in os.walk(root) if TABLE in f)
    else:
        nodes = [os.path.join(root, x) for x in nodes]
    rows, failed = [], []
    for k, node in enumerate(nodes):
        try:
            row, why = check_node(node, g0)
        except Exception as e:                     # a broken node is reported and skipped
            row, why = None, "%s: %s" % (type(e).__name__, e)
        if row is None:
            failed.append((node, why))
        else:
            rows.append(row)
        if (k + 1) % 100 == 0:
            print(" %d of %d nodes" % (k + 1, len(nodes)), flush=True)
    with open(out, "w") as fh:
        fh.write("! harvest_tcheck.py, G_0 = %g, %d nodes measured, %d failed\n" % (g0, len(rows), len(failed)))
        fh.write("! check: median of convolved int n dz over the true image inside the mask (should be ~1)\n")
        fh.write("! columns 5-10: T - <T> (K) at the center and mass-weighted over the footprint, for the fitted T,\n")
        fh.write("! T_C of Eq. (10),\n")
        fh.write("! and the corrected temperature written by hires (nan if absent); <T> is the mass-weighted model temperature\n")
        fh.write("! node  check  Sigma_center  <T>_center  fit_c  fit_fp  corr_c  corr_fp  hires_c  hires_fp  npix\n")
        for q in rows:
            fh.write("%s %.4f %.4e %.3f %+.3f %+.3f %+.3f %+.3f %+.3f %+.3f %d\n" % (
                q["node"], q["check"], q["scen"], q["tmcen"], *q["fit"], *q["cor"], *q["hir"], q["npix"]))
        for node, why in failed:
            fh.write("! failed: %s: %s\n" % (node, why))
    print(" written %s: %d nodes measured, %d failed" % (out, len(rows), len(failed)))
    if rows:
        a = lambda key, i: np.array([q[key][i] for q in rows])
        chk = np.array([q["check"] for q in rows])
        print(" check ratio: median %.4f, 16-84%% %.4f-%.4f" % (np.median(chk), *np.percentile(chk, [16, 84])))
        scen = np.array([q["scen"] for q in rows])
        print(" medians over nodes, T - <T> in K:  center: fit / corrected / hires   footprint: fit / corrected / hires")
        for lo, hi in ((0, 1e22), (1e22, 3e22), (3e22, 1e23), (1e23, 1e30), (0, 1e30)):
            m = (scen >= lo) & (scen < hi)
            if m.sum() == 0:
                continue
            md = lambda v: np.nanmedian(v[m]) if np.isfinite(v[m]).any() else np.nan
            print("  Sigma_center %.0e-%.0e (%4d): %+.2f / %+.2f / %+.2f     %+.2f / %+.2f / %+.2f" % (
                lo, hi, m.sum(), md(a("fit", 0)), md(a("cor", 0)), md(a("hir", 0)),
                md(a("fit", 1)), md(a("cor", 1)), md(a("hir", 1))))
    for node, why in failed[:10]:
        print(" failed: %s: %s" % (node, why))


if __name__ == "__main__":
    main()
