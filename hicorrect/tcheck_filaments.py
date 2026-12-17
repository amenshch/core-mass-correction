#!/usr/bin/env python3
"""tcheck_filaments.py -- compare the corrected dust temperatures of the isolated filaments with their mass-weighted temperatures.

For each directory data/filaments/*_isolated, the cylinder of +radmc3d.inp (the density profile of fit_attenuation_law.py) and the
temperatures of cylinder_temperature_profile.txt are projected across the axis, which is vertical in the images, by integrating
along the chords at each impact parameter:

    S  = int n dz ,   ST = int n T dz ,

sampled 5 times per pixel, convolved with the 13.5 arcsec beam, and divided, which gives the mass-weighted temperature <T> at that
resolution. As a check, S is compared with mc.surfdens.fits. The temperature T fitted by hires, its own corrected temperature
(hi.temperature.r13p5.correct.fits), and the temperature T_C of Eq. (10) with the factor of G_0 = 10 applied to the surface density
of hires are taken as medians over the middle 601 rows along the axis, and their differences from <T> are reported on the crest and
mass-weighted over the profile within the outer radius of the cylinder.

Usage:

    python3 tcheck_filaments.py <directory holding the *_isolated filaments>

Requires hicorrect.py and fit_attenuation_law.py (the directory hicorrect of the repository) and check_embedded_cylinder.py.
"""

import glob
import os
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "hicorrect"))
import hicorrect as H
import fit_attenuation_law as fal
import check_embedded_cylinder as ce

PC, AU = fal.PC, fal.AUCM
NSUB = 5             # samples per pixel across the axis
HALFBAND = 300       # rows on each side of the middle of the axis
BEAM = 13.5          # arcsec


def check(d, fitted, factor):
    par = ce.read_parameters(d)
    rout, p = par["cylrout"] * PC, par["cylpind"]
    rf = ce.flat_radius(0.5 * par["cylfwhm"] * par["distpc"] * AU, rout, p)     # as in fit_attenuation_law.py
    nc = par["cylsd"] / fal.cyl_chord(0.0, rf, rout, p)
    prof = np.loadtxt(os.path.join(d, "cylinder_temperature_profile.txt"), comments="!")
    ok = prof[:, 3] > 0.0
    Rt, Tt = prof[ok, 0] * AU, prof[ok, 3]
    hdr = fits.getheader(os.path.join(d, "mc.surfdens.fits"))
    pix_as = abs(hdr["CDELT2"]) * 3600.0
    pix_cm = pix_as * par["distpc"] * AU
    nx = hdr["NAXIS1"]
    cx, cy = hdr["CRPIX1"] - 1.0, int(hdr["CRPIX2"] - 1)
    band = slice(cy - HALFBAND, cy + HALFBAND + 1)
    b = np.abs((np.arange(nx * NSUB) + 0.5) / NSUB - 0.5 - cx) * pix_cm
    S, ST = np.zeros_like(b), np.zeros_like(b)
    for i in np.where(b < rout)[0]:
        smax = np.sqrt(rout ** 2 - b[i] ** 2)
        k = min(smax, 6.0 * rf)
        if smax > 6.0 * rf:
            s = np.concatenate([np.linspace(0.0, k, 400), np.geomspace(k * 1.0001, smax * 1.0000001, 400)])
        else:
            s = np.linspace(0.0, smax, 800)
        R = np.hypot(b[i], s)
        n = np.where(R < rout, nc * (1.0 + (R / rf) ** 2) ** (-p / 2.0), 0.0)
        S[i] = 2.0 * np.trapezoid(n, s)
        ST[i] = 2.0 * np.trapezoid(n * np.interp(R, Rt, Tt), s)
    S = S.reshape(nx, NSUB).mean(1)
    ST = ST.reshape(nx, NSUB).mean(1)
    true = np.median(np.squeeze(fits.getdata(os.path.join(d, "mc.surfdens.fits")))[band].astype(float), axis=0)
    m = true > 0.05 * true.max()
    ratio = np.median(S[m] / true[m])
    sg = BEAM / pix_as / np.sqrt(8.0 * np.log(2.0))
    Sc, STc = gaussian_filter1d(S, sg, mode="constant"), gaussian_filter1d(ST, sg, mode="constant")
    tm = np.where(Sc > 0.0, STc / np.where(Sc > 0.0, Sc, 1.0), 0.0)
    rd = os.path.join(d, "+hires", "+results")
    med = lambda f: np.median(np.squeeze(fits.getdata(os.path.join(rd, f)))[band].astype(float), axis=0)
    tf, th, sf = med("hi.temperature.r13p5.fits"), med("hi.temperature.r13p5.correct.fits"), med("hi.surface.density.r13p5.fits")
    good = (Sc > 0.05 * Sc.max()) & (tf > 0.0) & (sf > 0.0) & (th > 0.0) & (np.abs(np.arange(nx) - cx) * pix_cm < rout)
    F = np.interp(np.log10(np.where(good, sf, 1.0)), np.log10(fitted), factor)
    tc = H.invplanck(H.planck(np.where(good, tf, 10.0), 500.0) / F, 500.0)
    w = np.where(good, Sc, 0.0)
    w /= w.sum()
    ic = int(round(cx))
    mw = lambda a: np.sum(w * np.where(good, a - tm, 0.0))
    return (ratio, par["cylsd"], tm[ic], tf[ic] - tm[ic], tc[ic] - tm[ic], th[ic] - tm[ic], mw(tf), mw(tc), mw(th))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    fitted, factor = H.relation_for([160.0, 250.0, 350.0, 500.0])
    rows = []
    print(" %-30s %6s %8s %6s | crest: fit   T_C  hires | profile: fit   T_C  hires" % ("filament", "check", "Sigma0", "<T>0"))
    for d in sorted(glob.glob(os.path.join(sys.argv[1], "*_isolated"))):
        r = check(d, fitted, factor)
        rows.append(r)
        print(" %-30s %6.3f %8.1e %6.2f | %+5.2f %+5.2f %+5.2f | %+5.2f %+5.2f %+5.2f" % ((os.path.basename(d),) + r))
    a = np.array(rows)
    print(" medians: crest %+.2f %+.2f %+.2f, profile %+.2f %+.2f %+.2f K" % tuple(np.median(a[:, 3:], axis=0)))


if __name__ == "__main__":
    main()
