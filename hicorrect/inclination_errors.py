#!/usr/bin/env python3
"""inclination_errors.py -- the over-correction of inclined layers and filaments (Appendix F.3 and Table F.1 of the paper).

Seen at an angle i from its normal (or from the normal to its axis), a layer or a filament keeps its temperature profile along the
line of sight, while its surface density and its fitted surface density both grow by the factor 1/cos i. The factor that it
requires is that of the face-on line of sight, whereas the correction applies the factor of the stretched one. The relative error of
the corrected surface density is therefore f(s Sigma_F) / f(Sigma_F) - 1, with f the factor of hicorrect.py (160-500 um with the
default weights, G_0 = 10, held at its maximum), Sigma_F the face-on fitted surface density, and s the stretch.

It prints, at five values of Sigma_F, the error at i = 30, 45, 60, and 70 degrees, and the median, mean, and 84th percentile of the
error for random orientations: s = 1/mu for a layer and s = 1/sqrt(1 - mu^2) for a filament, with mu uniform on (0, 1). It then
prints the maxima of the error at each angle and of the mean errors over a fine grid of Sigma_F, with the Sigma_F at which they
are reached. The maxima are the numbers quoted in the paper: they lie between the five values, which must not be used for them.

Usage:

    python3 inclination_errors.py <directory of hicorrect.py>
"""

import os
import sys
import numpy as np

sys.path.insert(0, os.path.abspath(sys.argv[1]))
import hicorrect as h

ANGLES = (30, 45, 60, 70)                          # inclinations, degrees
XS = (21.0, 21.5, 22.0, 22.5, 23.0)                # log10 of the fitted surface densities of the printed tables
GRID = np.geomspace(1.0e21, 1.0e23, 401)           # fine grid of the fitted surface density for the maxima (0.005 dex), cm^-2
NMU = 200000                                       # orientations, equally spaced in mu (equal solid angles)


def main():
    fitted, factor = h.relation_for([160.0, 250.0, 350.0, 500.0])          # already held at its maximum
    fa = lambda s: np.interp(np.log10(s), np.log10(fitted), factor)
    err = lambda sf, s: fa(sf * s) / fa(sf) - 1.0
    incl = lambda sf, d: err(sf, 1.0 / np.cos(np.radians(d)))

    print(" Relative error of the corrected surface density at the inclination i, against the face-on fitted surface density")
    print(" log10 Sigma_F   i = " + ", ".join("%d" % d for d in ANGLES) + " degrees")
    for x in XS:
        print("   %.1f          " % x + "  ".join("%+5.1f %%" % (100.0 * incl(10.0 ** x, d)) for d in ANGLES))

    mu = (np.arange(NMU) + 0.5) / NMU
    shapes = (("layer", 1.0 / np.maximum(mu, 1.0e-3)), ("filament", 1.0 / np.sqrt(np.maximum(1.0 - mu ** 2, 1.0e-6))))
    for name, s in shapes:
        print(" %s, random orientations: median, mean, 84th percentile of the error" % name)
        for x in XS:
            e = err(10.0 ** x, s)
            print("   %.1f   %+5.1f %%  %+5.1f %%  %+5.1f %%" % (x, 100.0 * np.median(e), 100.0 * e.mean(), 100.0 * np.percentile(e, 84)))

    print(" Maxima over log10 Sigma_F = %.1f-%.1f (%d values)" % (np.log10(GRID[0]), np.log10(GRID[-1]), len(GRID)))
    curves = [("error at i = %d degrees" % d, incl(GRID, d)) for d in ANGLES]
    curves += [("mean error, %s" % name, np.array([err(sf, s).mean() for sf in GRID])) for name, s in shapes]
    for name, e in curves:
        k = int(np.argmax(e))
        print("   %-26s %+6.2f %%  at Sigma_F = %.1e cm^-2" % (name, 100.0 * e[k], GRID[k]))


if __name__ == "__main__":
    main()
