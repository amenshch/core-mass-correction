#!/usr/bin/env python3
"""make_gfield.py -- the field factor g and the dense part of the factor for the fits of hires, from the harvest of the grids of
radiation fields (data/gfield/gfield_G0=*.npz, written by grid/harvest_gfield.py).

For each of the three fits of hires (160-250 um at 18.2 arcsec, 160-350 um at 24.9 arcsec, 160-500 um at 36.3 arcsec) and each
field, the pixels of all models are binned in their true surface density (bins of 0.05 dex, in which the populations of all models
coincide), giving the mean log10 of the fitted surface density and the mean ln f of each bin (f = Sigma_true / Sigma_F). The mean
ln f is smoothed against the mean log10 Sigma_F by a local linear fit with Gaussian weights 0.1 dex wide times the square root of
the number of pixels, on the rows of GTAB of hicorrect.py (log10 Sigma_F from 20.95 in steps of 0.1); bins with fewer than 200
pixels are not used. The field factor g is this curve divided by that of G_0 = 10, held at its end values outside the measured
range. The dense part of the factor of 160-350 and 160-250 um is the curve of G_0 = 10 itself, on log10 Sigma_F = 21.70-22.75 in
steps of 0.05, held at its last measured value. The script prints the tables in the form of hicorrect.py (GTAB_350, GTAB_250,
DENSE_TABLES); for 160-500 um it prints the comparison with GTAB.

Usage:

    python3 make_gfield.py <directory of the npz files> [<directory of hicorrect.py>]
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else HERE)
import hicorrect as hc      # noqa: E402

TAGS = ["0p98", "2p12", "4p61", "10", "21p7", "47p1", "102p4", "222p2", "482p5"]
SETS = ["160_250", "160_350", "160_500"]
XS = hc.GX0 + hc.GDX * np.arange(hc.GTAB.shape[0])
XD = np.round(np.arange(21.70, 22.7501, 0.05), 3)
MINPIX = 200


def curve(d, s, xs, width=0.1):
    """Smoothed mean ln f against log10 Sigma_F at xs (NaN outside the measured range), and the largest measured log10 Sigma_F."""
    n, sx, sf = d[s + "_n_t"], d[s + "_sx_t"], d[s + "_sf_t"]
    ok = n >= MINPIX
    x = sx[ok] / n[ok]
    y = sf[ok] / n[ok] * np.log(10.0)
    w0 = np.sqrt(n[ok])
    out = np.full(len(xs), np.nan)
    for i, x0 in enumerate(xs):
        if x0 > x.max() + 0.02 or x0 < x.min() - 0.02:
            continue
        w = w0 * np.exp(-0.5 * ((x - x0) / width) ** 2)
        a = np.vstack([np.ones_like(x), x - x0]).T * np.sqrt(w)[:, None]
        out[i] = np.linalg.lstsq(a, y * np.sqrt(w), rcond=None)[0][0]
    return out, x.max()


def hold(v):
    """Hold the end values of a curve outside its measured (finite) range."""
    v = v.copy()
    idx = np.where(np.isfinite(v))[0]
    v[:idx[0]] = v[idx[0]]
    v[idx[-1] + 1:] = v[idx[-1]]
    return v


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return
    data = {t: np.load(os.path.join(sys.argv[1], "gfield_G0=%s.npz" % t)) for t in TAGS}
    for s in SETS:
        ref = curve(data["10"], s, XS)[0]
        g = np.array([np.exp(hold(curve(data[t], s, XS)[0] - ref)) for t in TAGS]).T
        print("\n# field factor g of %s um" % s.replace("_", "-"))
        for i, x in enumerate(XS):
            line = "    [%s],  # %.2f" % (", ".join("%.3f" % v for v in g[i]), x)
            if s == "160_500":
                line += "   GTAB: %s" % " ".join("%.3f" % v for v in hc.GTAB[i])
            print(line)
        if s != "160_500":
            c, xmax = curve(data["10"], s, XD)
            print("# dense part of %s um at G_0 = 10 (log10 Sigma_F %.2f-%.2f; measured up to %.2f):"
                  % (s.replace("_", "-"), XD[0], XD[-1], xmax))
            print("    np.array([%s])" % ", ".join("%.3f" % v for v in np.exp(hold(c))))


if __name__ == "__main__":
    main()
