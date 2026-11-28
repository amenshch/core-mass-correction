hicorrect hi.surface.density.r13p5 hi.temperature.r13p5 -g0=33

Correction (29 Nov 2026): the image hi.surface.density.r13p5.correct.fits used by
the getsf extraction in this folder was produced by hires itself, which applies
hicorrect internally, with G_0 = 20 estimated from the images (FITS keywords
HIG0 = 20.0, HIG0SRC = estimated from images), not by the standalone command
above with -g0=33.  The injection test (data/injections/261128_hires_s2030)
used the same G_0 = 20.
