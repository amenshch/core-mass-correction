#!/usr/bin/env python3
"""check_embedded_cylinder.py -- compare the temperatures of a cylinder model with the relation T(Sigma_A) of the paper.

The script tests whether a filament embedded in a uniform cylindrical envelope follows the relation of Eq. (5), fitted by
fit_attenuation_law.py to the spheres and the isolated cylinders. Nothing is refitted.

What it does, in the directory of one cylinder model:

  1. reads the parameters of the model from +radmc3d.inp (or radmc3d.inp): the filament (cylsd, cylfwhm, cylpind, cylrout),
     the distance (distpc), and the envelope (cylembsd, cylrenv), if present;
  2. rebuilds the density profile of the filament exactly as fit_attenuation_law.py does, and adds the uniform envelope
     between cylrout and cylrenv, whose number density n_env is obtained from cylembsd as the surface density through the
     axis, perpendicular to it, contributed by the envelope alone: cylembsd = 2 n_env (cylrenv - cylrout);
  3. reads the temperatures, averaged along the axis, from cylinder_temperature_profile.txt (radius in au in column 1,
     temperature in K in column 4), written by cylinder_smooth_temperature.py;
  4. computes at each radius the effective attenuating column of Eq. (4), with the cylinder taken as infinite and the rays
     integrated out to the outer radius of the envelope, sampled in the same way as in fit_attenuation_law.py;
  5. compares the temperature with the relation and prints, separately for the filament and the envelope, the mass-weighted
     mean and the scatter of the departure T/T(Sigma_A) - 1.

Without cylembsd and cylrenv (or with cylembsd = 0), the model is treated as an isolated cylinder, which reproduces the setup
of fit_attenuation_law.py and serves as a check of this script.

Usage, in the directory of the model:

    python3 check_embedded_cylinder.py [-law=<T_min>,<T_max>,<Sigma_star>,<gamma>] [-out=<file>] [-nrad=<number>]
                                [-envinside]

The relation defaults to the parameters of the paper. The table of radii (radius in pc, Sigma_A, T, T(Sigma_A), the mass
weight and the zone, 1 for the filament and 2 for the envelope) is written to embedded_check.txt, or to the file given with
-out=. With -envinside, the envelope density is also added inside the filament, for models whose envelope fills the whole
cylinder of radius cylrenv. The script imports fit_attenuation_law.py from its own directory.
"""

import os
import re
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_attenuation_law as fal

PC, AUCM, KAPHEAT, _trapz = fal.PC, fal.AUCM, fal.KAPHEAT, fal._trapz

# T_min, T_max, Sigma_star (cm^-2) and gamma of Eq. (5) of the paper
LAW = (7.0495, 22.8668, 2.3897e21, 1.5969)


def read_parameters(path):
    """The keywords of +radmc3d.inp (or radmc3d.inp) as a dictionary of numbers."""
    for name in ("+radmc3d.inp", "radmc3d.inp"):
        f = os.path.join(path, name)
        if os.path.exists(f):
            val = {}
            for m in re.finditer(r"^\s*([A-Za-z_]\w*)\s*=\s*([0-9.eEdD+-]+)", open(f).read(), re.M):
                try:
                    val[m.group(1)] = float(m.group(2).replace("d", "e").replace("D", "e"))
                except ValueError:
                    pass
            return val
    raise ValueError("no +radmc3d.inp or radmc3d.inp in %s" % path)


def flat_radius(bhalf, rout, pind):
    """The flat radius that gives the half-maximum width 2 bhalf of the surface density of the truncated filament, solved by
    bisection as in fit_attenuation_law.py."""
    lo, hi = np.log(1.0e-3 * bhalf), np.log(1.0e1 * bhalf)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        rf = np.exp(mid)
        if fal.cyl_chord(bhalf, rf, rout, pind) / fal.cyl_chord(0.0, rf, rout, pind) > 0.5:
            hi = mid
        else:
            lo = mid
    return np.exp(0.5 * (lo + hi))


def exit_length(r0, ux, rad):
    """Path length from the radius r0 along the directions with the radial cosines ux to the circle of radius rad, for r0
    inside it."""
    b = r0 * ux
    return -b + np.sqrt(np.maximum(b ** 2 - (r0 ** 2 - rad ** 2), 0.0))


def chord_in_disc(r0, ux, uy, rad):
    """Length of the part of each ray, from the radius r0 outward along (ux, uy), that lies inside the circle of radius rad."""
    if r0 < rad:
        return exit_length(r0, ux, rad)
    b = r0 * ux
    disc = b ** 2 - (r0 ** 2 - rad ** 2)
    return np.where((b < 0.0) & (disc > 0.0), 2.0 * np.sqrt(np.maximum(disc, 0.0)), 0.0)


def filament_column(r0, ux, uy, rout, renv, rflat, pind, nc):
    """Column of the filament alone along each direction in the cross-section, from r0 to the edge of the model. The sampling
    is uniform near the start of the ray and geometric beyond, and it is refined around the closest approach to the axis."""
    smax = exit_length(r0, ux, renv)
    cols = np.empty(len(ux))
    for k in range(len(ux)):
        lin = min(smax[k], 4.0 * rflat)
        s = np.concatenate([np.linspace(0.0, lin, 150), np.geomspace(lin * 1.0001, max(smax[k], lin * 1.0002), 300)])
        sc = -r0 * ux[k]                                     # the closest approach to the axis, ahead of the start if > 0
        if sc > 0.0:
            s = np.concatenate([s, np.linspace(max(sc - 6.0 * rflat, 0.0), min(sc + 6.0 * rflat, smax[k]), 400)])
        s = np.unique(s[s <= smax[k]])
        rr = np.sqrt((r0 + s * ux[k]) ** 2 + (s * uy[k]) ** 2)
        n = np.where(rr < rout, nc * (1.0 + (rr / rflat) ** 2) ** (-pind / 2.0), 0.0)
        cols[k] = _trapz(n, s)
    return cols


def main():
    path = "."
    law = LAW
    out = "embedded_check.txt"
    nrad = 90
    inside = False
    for a in sys.argv[1:]:
        if a.startswith("-law="):
            law = tuple(float(x) for x in a[5:].split(","))
        elif a.startswith("-out="):
            out = a[5:]
        elif a == "-envinside":
            inside = True
        elif a.startswith("-nrad="):
            nrad = int(a[6:])
        else:
            sys.exit("unknown argument %s" % a)

    par = read_parameters(path)
    rout = par["cylrout"] * PC
    pind = par["cylpind"]
    bhalf = 0.5 * par["cylfwhm"] * par["distpc"] * AUCM
    rflat = flat_radius(bhalf, rout, pind)
    nc = par["cylsd"] / fal.cyl_chord(0.0, rflat, rout, pind)
    embsd = par.get("cylembsd", 0.0)
    renv = par.get("cylrenv", 0.0) * PC
    if embsd > 0.0 and renv > rout:
        nenv = embsd / (2.0 * (renv - rout))
    else:
        nenv, renv = 0.0, rout
    print(" filament: Sigma_axis = %.3e cm^-2, n_c = %.3e cm^-3, R_flat = %.4f pc, p = %.2f, R_out = %.3f pc"
          % (par["cylsd"], nc, rflat / PC, pind, rout / PC))
    if nenv > 0.0:
        print(" envelope%s: Sigma_env = %.3e cm^-2 through the axis, n_env = %.3e cm^-3, R_env = %.3f pc"
              % (" (also inside the filament)" if inside else "", embsd, nenv, renv / PC))
    else:
        print(" no envelope: isolated cylinder")

    prof = np.loadtxt(os.path.join(path, "cylinder_temperature_profile.txt"), comments="!")
    R, T = prof[:, 0] * AUCM, prof[:, 3]
    keep = (R > 0.05 * rflat) & (R < 0.98 * renv) & (T > 0.0) & (np.abs(R / rout - 1.0) > 0.02)
    R, T = R[keep], T[keep]
    idx = np.unique(np.linspace(0, len(R) - 1, nrad).astype(int))
    R, T = R[idx], T[idx]

    nphi, nmu = 180, 200
    phi = (np.arange(nphi) + 0.5) / nphi * 2.0 * np.pi
    mu = (np.arange(nmu) + 0.5) / nmu * 2.0 - 1.0
    sint = np.maximum(np.sqrt(1.0 - mu ** 2), 1.0e-3)
    ux, uy = np.cos(phi), np.sin(phi)
    seff = np.empty(len(R))
    for i, r0 in enumerate(R):
        cols = filament_column(r0, ux, uy, rout, renv, rflat, pind, nc)
        if nenv > 0.0:
            cols = cols + nenv * (exit_length(r0, ux, renv) - (0.0 if inside else chord_in_disc(r0, ux, uy, rout)))
        j = np.mean(np.exp(-KAPHEAT * cols[:, None] / sint[None, :]))
        seff[i] = -np.log(max(j, 1.0e-300)) / KAPHEAT

    tmin, tmax, sstar, gam = law
    tlaw = tmin + (tmax - tmin) * (1.0 + seff / sstar) ** (-gam)
    dens = np.where(R < rout, nc * (1.0 + (R / rflat) ** 2) ** (-pind / 2.0) + (nenv if inside else 0.0), nenv)
    wgt = dens * R * R * np.gradient(np.log(R))
    zone = np.where(R < rout, 1, 2)
    dev = T / tlaw - 1.0

    print(" relation: T_min = %.4f K, T_max = %.4f K, Sigma_star = %.4e cm^-2, gamma = %.4f" % law)
    for z, name in ((1, "filament"), (2, "envelope")):
        m = zone == z
        if not m.any():
            continue
        w = wgt[m] / wgt[m].sum()
        mean = np.sum(w * dev[m])
        rms = np.sqrt(np.sum(w * (dev[m] - mean) ** 2))
        print(" %-8s %3d radii, Sigma_A = %.2e-%.2e cm^-2: T/T(Sigma_A) - 1 = %+.2f%% mean (mass-weighted), %.2f%% scatter,"
              " %+.2f%% to %+.2f%%" % (name, m.sum(), seff[m].min(), seff[m].max(), 100.0 * mean, 100.0 * rms,
                                       100.0 * dev[m].min(), 100.0 * dev[m].max()))

    with open(out, "w") as fh:
        fh.write("! check_embedded_cylinder.py in %s\n" % os.path.abspath(path))
        fh.write("! relation: T_min = %.4f K, T_max = %.4f K, Sigma_star = %.4e cm^-2, gamma = %.4f\n" % law)
        fh.write("! n_env = %.4e cm^-3, R_env = %.4f pc\n" % (nenv, renv / PC))
        fh.write("! R (pc)      Sigma_A (cm^-2)  T (K)     T_law (K)  weight       zone\n")
        for row in zip(R / PC, seff, T, tlaw, wgt / wgt.sum(), zone):
            fh.write("  %.6f  %.5e  %8.4f  %8.4f  %.5e  %d\n" % row)
    print(" written %s" % out)


if __name__ == "__main__":
    main()
