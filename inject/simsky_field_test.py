#!/usr/bin/env python3
"""simsky_field_test.py -- the total surface density of the simulated region corrected with the true and the estimated fields.

The simulated star-forming region was computed for G_0 = 10. This script estimates its radiation field from its own images, with the
procedure of Appendix C.2 of the paper (estimate_field of hicorrect.py), at 13.5 arcsec (table TTAB) and at 36.3 arcsec (table
TTAB36, as hires does by default). It then corrects the uncorrected image of hires at 13.5 arcsec with the factor of hicorrect.py
(held at its maximum and multiplied by the field factor g) for the true field and for both estimates, and prints the ratio of the
sums of the corrected and the true surface densities over the whole image, and the median ratio over the pixels.

The uncorrected surface density at 36.3 arcsec is the corrected image divided by its factor image.

Usage:

    python3 simsky_field_test.py <directory of hicorrect.py> <sky directory>

The sky directory holds simsky6.w40.surfdens.r13p5.cores.fits, hi.surface.density.r13p5.fits, hi.temperature.r13p5.fits,
hi.surface.density.r36p3.correct.fits, hi.cfactor.r36p3.fits, and hi.temperature.r36p3.fits.
"""

import os
import sys
import numpy as np
from astropy.io import fits

G0TRUE = 10.0
BANDS = [160.0, 250.0, 350.0, 500.0]


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return
    sys.path.insert(0, os.path.abspath(sys.argv[1]))
    import hicorrect as h

    get = lambda f: fits.getdata(os.path.join(sys.argv[2], f)).astype(float).squeeze()
    true = get("simsky6.w40.surfdens.r13p5.cores.fits")
    unc = get("hi.surface.density.r13p5.fits")
    est13 = h.estimate_field(unc, get("hi.temperature.r13p5.fits"))
    with np.errstate(divide="ignore", invalid="ignore"):          # pixels without a factor are ignored by estimate_field
        coarse = get("hi.surface.density.r36p3.correct.fits") / get("hi.cfactor.r36p3.fits")
    est36 = h.estimate_field(coarse, get("hi.temperature.r36p3.fits"), table=h.TTAB36)

    fitted, factor = h.relation_for(BANDS)
    logs = np.log10(np.maximum(unc, 1.0e18))
    f10 = np.interp(logs, np.log10(fitted), factor)

    print(" uncorrected: ratio of sums %.4f, median ratio %.4f" % (unc.sum() / true.sum(), np.median(unc / true)))
    for title, g0 in (("true field", G0TRUE), ("estimated at 13.5 arcsec", est13[1]), ("estimated at 36.3 arcsec", est36[1])):
        cor = f10 * h.field_factor(logs, g0) * unc
        print(" G_0 = %6.3f (%s): ratio of sums %.4f, median ratio %.4f"
              % (g0, title, cor.sum() / true.sum(), np.median(cor / true)))
    print(" percentiles 16, 50, 84 of the estimates: 13.5 arcsec %.2f %.2f %.2f, 36.3 arcsec %.2f %.2f %.2f"
          % (est13[:3] + est36[:3]))


if __name__ == "__main__":
    main()
