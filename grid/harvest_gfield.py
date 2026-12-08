#!/usr/bin/env python3
"""harvest_gfield.py -- the data for the field factor g of the three coarse fits of hires, from the grids of radiation fields.

The field factor g(Sigma_F, G_0) of hicorrect adapts the correction factor, calibrated for G_0 = 10, to other radiation fields. It
was derived for the fit of 160-500 um with the standard weights only (Appendix C of the hicorrect paper), whereas hires applies the
correction also to its fits of 160-350 um at 24.9 arcsec and of 160-250 um at 18.2 arcsec. This script collects, from the grids of
models computed in nine radiation fields (260918_RT_BES_radmc3d_G0=*), what is needed to derive g for each of the three fits.

For every node of a grid and each of the three fits it takes the temperatures fitted by hires (thin.+hires.r<w>.cfg.<nn>.tempers,
unfiltered, as hires gives them to hicorrect), the image of the reference waveband at the resolution of the fit
(nc.<w>um.r<O>x0.rs3p0as.r<w>, the longest fitted waveband), and the true surface density at 13.5 arcsec
(nc.surfdens.r13p5x0.rs3p0as), convolved to the resolution of the fit (exact for Gaussian beams). It forms, for each pixel inside
the model mask of that resolution (nc.surfdens.bsl.r<O>x0.rs3p0as.mask),

    Sigma_F = I_w / (kappa_w eta mu m_H B_w(T))        the surface density that hires gives to hicorrect,
    f = Sigma_true / Sigma_F                            the factor that would restore the true surface density,

and accumulates them in two ways, for each fit:

    by the true surface density (bins of 0.05 dex), the number of pixels and the sums of log10 Sigma_F and log10 f, from which g is
    derived as in the paper (the pixels of the uniform envelope have the same true Sigma in all fields);
    a two-dimensional histogram of log10 Sigma_F and f, from which the errors of the corrected surface densities are computed.

The fitted temperatures are the same in the earlier and in the current hires (only their use changed), so the existing results of
hires on the grids are used as they are. Nothing is fitted here.

Usage:

    python3 harvest_gfield.py <grid directory> <output file.npz> [<repository>/hicorrect]

The grid directory is one radiation field (e.g., 260918_RT_BES_radmc3d_G0=0p98); every directory below it with +hires/+hires.cfg is
a node. The third argument is the directory of hires_algorithm.py (default: ../hicorrect next to this script). Run it once for
each of the nine fields, e.g.:

    for d in 260918_RT_BES_radmc3d_G0=*; do python3 harvest_gfield.py $d gfield_${d#*G0=}.npz; done
"""

import os
import sys
import time

import numpy as np
from astropy.io import fits
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else os.path.join(HERE, "..", "hicorrect"))
import hires_algorithm as ha      # noqa: E402  (the conversion of intensities to surface densities used by hires)

PIX = 3.0                         # arcsec per pixel of the grid images (rs3p0as)
FINE = 13.5                       # resolution of the true surface density image used
# the three coarse fits of hires: (name, longest waveband, resolution, number of the fit, fitted wavebands)
FITS_ = [("160-250", 250, 18.2, "00", (160, 250)),
         ("160-350", 350, 24.9, "01", (160, 250, 350)),
         ("160-500", 500, 36.3, "02", (160, 250, 350, 500))]

TEDGE = np.arange(19.50, 24.5001, 0.05)       # log10 of the true surface density, cm^-2
XEDGE = np.arange(19.50, 24.5001, 0.05)       # log10 of the fitted surface density, cm^-2
FEDGE = np.geomspace(0.80, 8.0, 241)          # the factor f, about 1 percent per bin


def tag(beam):
    return ("%.1f" % beam).replace(".", "p")


def getdata(path):
    return np.array(fits.getdata(path), float).squeeze()


def nodes_of(root):
    out = []
    for d, dirs, files in os.walk(root):
        dirs[:] = sorted(x for x in dirs if not x.startswith(".") and not x.startswith("+"))
        if os.path.isfile(os.path.join(d, "+hires", "+hires.cfg")):
            out.append(d)
    return out


def files_of(node, wave, beam, nn):
    h = os.path.join(node, "+hires")
    return {"temp": os.path.join(h, "thin.+hires.r%d.cfg.%s.tempers.fits" % (wave, nn)),
            "img": os.path.join(h, "nc.%03dum.r%sx0.rs3p0as.r%d.fits" % (wave, tag(beam), wave)),
            "true": os.path.join(node, "nc.surfdens.r%sx0.rs3p0as.fits" % tag(FINE)),
            "mask": os.path.join(node, "nc.surfdens.bsl.r%sx0.rs3p0as.mask.fits" % tag(beam))}


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return
    root, out = sys.argv[1], sys.argv[2]
    nodes = nodes_of(root)
    acc = {}
    for name, wave, beam, nn, bands in FITS_:
        acc[name] = {"n_t": np.zeros(len(TEDGE) - 1), "sx_t": np.zeros(len(TEDGE) - 1), "sf_t": np.zeros(len(TEDGE) - 1),
                     "sff_t": np.zeros(len(TEDGE) - 1), "h_xf": np.zeros((len(XEDGE) - 1, len(FEDGE) - 1))}
    used, missing, t0 = 0, [], time.time()
    truecache = {}
    for node in nodes:
        ok_node = False
        for name, wave, beam, nn, bands in FITS_:
            fl = files_of(node, wave, beam, nn)
            absent = [k for k, p in fl.items() if not os.path.isfile(p)]
            if absent:
                missing.append((node, name, ",".join(os.path.basename(fl[k]) for k in absent)))
                continue
            if node not in truecache:
                truecache = {node: getdata(fl["true"])}
            tru = ndimage.gaussian_filter(truecache[node], np.sqrt(beam ** 2 - FINE ** 2) / PIX / np.sqrt(8.0 * np.log(2.0)),
                                          mode="nearest")
            tem = getdata(fl["temp"])
            img = getdata(fl["img"])
            msk = getdata(fl["mask"]) > 0.0
            if not (tem.shape == img.shape == tru.shape == msk.shape):
                missing.append((node, name, "images of different sizes"))
                continue
            sf = ha.surfden_from_intensity(img, tem, float(wave))
            good = msk & np.isfinite(sf) & np.isfinite(tru) & (sf > 0.0) & (tru > 0.0) & (tem > 0.0)
            if not good.any():
                continue
            lt = np.log10(tru[good])
            lx = np.log10(sf[good])
            f = tru[good] / sf[good]
            a = acc[name]
            it = np.digitize(lt, TEDGE) - 1
            k = (it >= 0) & (it < len(TEDGE) - 1)
            np.add.at(a["n_t"], it[k], 1.0)
            np.add.at(a["sx_t"], it[k], lx[k])
            np.add.at(a["sf_t"], it[k], np.log10(f[k]))
            np.add.at(a["sff_t"], it[k], np.log10(f[k]) ** 2)
            ix = np.digitize(lx, XEDGE) - 1
            jf = np.digitize(f, FEDGE) - 1
            k = (ix >= 0) & (ix < len(XEDGE) - 1) & (jf >= 0) & (jf < len(FEDGE) - 1)
            np.add.at(a["h_xf"], (ix[k], jf[k]), 1.0)
            ok_node = True
        if ok_node:
            used += 1
            if used % 50 == 0:
                print(" %d nodes (%.0f s)" % (used, time.time() - t0), flush=True)

    save = {"tedge": TEDGE, "xedge": XEDGE, "fedge": FEDGE, "nodes": np.array([used]), "root": np.array([os.path.abspath(root)])}
    for name in acc:
        for k, v in acc[name].items():
            save["%s_%s" % (name.replace("-", "_"), k)] = v
    np.savez_compressed(out, **save)
    print("\n %s: %d of %d nodes used, written to %s" % (root, used, len(nodes), out))
    for name in acc:
        print("   %s: %d pixels" % (name, int(acc[name]["n_t"].sum())))
    if missing:
        print("\n not used (%d):" % len(missing))
        for nd, name, why in missing[:20]:
            print("   %s  %s  %s" % (nd, name, why))


if __name__ == "__main__":
    main()
