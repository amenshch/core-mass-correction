"""hicorrect.py -- correct the single-temperature bias of surface density
images.

The correction applies to any surface density image obtained by fitting one
modified blackbody to the intensities of each pixel, whether made by hires or
by any other method, at any resolution. It needs only the image and the list of
wavebands that were fitted to make it.

A surface density image is obtained by fitting one modified blackbody to the
intensities of each pixel. A line of sight crossing a dense structure is not
isothermal, the fit is weighted toward the warmer material, and the surface
density is underestimated. The underestimation exceeds a factor of two in the
densest material.

In the reconstruction of hires the whole integrated underestimation sits in the
base image formed at the coarsest resolution, because the increments that carry
the finer resolutions are differential terms that very nearly cancel when
integrated. The cumulative images satisfy

    S(theta) = S(theta_coarse) + sum of the increments finer than theta,

so every image of the reconstruction is underestimated by nearly the same
fraction.

How the correction is applied. One surface density image is corrected per run.
The factor f is evaluated on that image, pixel by pixel, and the image is
multiplied by it. This works for an image of any resolution; the default of the
paper is the hires image at 13.5 arcsec. If the temperature image fitted
together with it is given, the dust temperature implied by the corrected
surface density is also written. That temperature image must have the same
resolution and the same pixels as the surface density image, because the
temperature of each pixel is recomputed with the factor of that pixel.

The correction. For a line of sight of true surface density Sigma, a uniform
structure of that surface density is taken. At every depth the effective
attenuating column Sigma_a is the angular average of the column toward the
outside, for a uniform sphere along its diameter and for a uniform layer along
its normal, and the two are averaged. The dust temperature follows the relation
measured on RADMC-3D models of Bonnor-Ebert spheres embedded in uniform clouds
and of isolated cylinders,

    T(Sigma_a) = T_floor + (T_0 - T_floor) (1 + Sigma_a / S_star)^(-gamma),

with T_floor = T_min and T_0 = T_max of Eq. (5) of the paper (TFLOOR, TSURF).

Integrating the emission over depth, fitting one modified blackbody to the
result in the same wavebands that were fitted to make the image, and comparing with Sigma gives
the factor by which the fitted surface density must be multiplied. The factor
is tabulated once against the fitted surface density and interpolated onto the
image.

At low surface densities the analytic layer is replaced by a RADMC-3D model of
a diffuse cloud: below a fitted surface density of 10^21.6 cm^-2 the factor is
the average of the analytic sphere and the factor measured on that cloud, and
the difference from the analytic relation is reduced smoothly to zero at
10^22 cm^-2. The surface layers of an extended cloud are heated by unattenuated
ultraviolet light and are warmer than the relation predicts, which a gray
attenuation cannot describe. This calibration is part of the correction of
every image, not an adjustment for unusual wavebands: the tables CLOUD_TABLES
hold the factor measured on the cloud for five sets of wavebands and weights,
because that factor, like the analytic one, depends on which wavebands were
fitted and how they were weighted. The table of the set of the image is used;
for a set without a table, that of the standard set is used with a warning.

The steps, with the equations of the paper (Sect. 4):

    1. attenuating_column: Sigma_a at every depth of a uniform sphere and a
       uniform layer of true surface density Sigma, averaged (Eq. 4);
    2. temperature: T(Sigma_a) at every depth (Eq. 5);
    3. relation_geometry: the intensities of the line of sight (Eq. 6), one
       modified blackbody fitted to them, and the fitted surface density
       Sigma_F from the reference waveband (Eq. 7); the factor
       f = Sigma / Sigma_F (Eq. 8) is tabulated against Sigma_F;
    4. build_relation_t: the calibration on the diffuse cloud below 10^22
       cm^-2 (Sect. 4.3);
    5. main: f held at its maximum above the surface density where it is
       reached, multiplied by the field factor g for G_0 other than 10
       (Eq. 9), interpolated onto the image, and the image multiplied by it
       (Eq. 10).

Usage:

    python3 hicorrect.py <image> [<temperature image>] [-bands=<list>]
                         [-errors=<list>] [-g0=<field>] [-verb{0|1|2|3}]

<image> is the surface density image to be corrected. The file names of the
images may be given without the extension '.fits', which is then added. The corrected image is
written as <image>.correct.fits and the image of the correction factors as
<image>.cfactor.fits.

<temperature image> is the dust temperature image fitted together with <image>,
optional. It must have the same resolution and the same pixels as <image>. The
two images are told apart by their values: an image with more pixels between 1
and 10^4 than above 10^4 is taken as temperatures, and the run stops if <image>
looks like temperatures or <temperature image> does not. The
dust temperature implied by the corrected surface density is then written as
<temperature image>.correct.fits.

-bands=<list> gives the wavelengths in micron of the wavebands that were fitted
to make the image, separated by commas, for example -bands=250,350,500; the
default is 160,250,350,500. At least 3 and at most 6 wavebands can be given,
and the longest of them, the reference waveband, must be longer than 350 um. The
relation is built for these wavebands.

-errors=<list> gives the relative calibration uncertainties of the same
wavebands, in the same order, which set their weights in the fit that made the
image, for example -errors=0.1,0.1,0.1 for equal weights. Only their ratios
matter. The default is 0.2 at 160 um and shorter and 0.1 at longer wavelengths,
the weights of hires. The analytic relation is built for any wavebands and
weights. The calibration on a diffuse cloud is provided for five sets: 160-500
um with the default or equal weights, 250-500 um with equal weights, 100-500 and
70-500 um with the default weights. For other sets, the calibration of the
standard set is used, and a warning is printed. The field factor of -g0= was
measured with the standard set only; for other sets it is approximate.

The outputs are written to the directory containing the input images, with the
names of the Fortran version. Pixels outside the coverage (not positive in
<image>) are undefined (NaN) in all outputs.

-verb{0|1|2|3} sets how much is printed: -verb0 nothing but errors, -verb1 the
command line, -verb2 (the default) the full report, including the fields of the
bins of the field estimate, and -verb3 also the tabulated relation.

The relation is calibrated for the radiation field G_0 = 10 in Habing units.
For a cloud in another field, the factor is multiplied by a function of the
fitted surface density and the field, measured on the grid of radiation fields
from G_0 = 0.98 to 482.5 and held constant outside it. The field is given with
-g0=<field>. Without -g0=, it is estimated from the images, if the temperature
image is given; otherwise G_0 = 10 is used.

The estimate compares the fitted temperatures of the diffuse material, between
10^21.0 and 10^21.8 cm^-2, with those of the models of the grid at the same
fitted surface density. For each bin of 0.2 dex, the 16th, 50th and 84th
percentiles of the temperatures of the image are converted into fields, by
interpolating log G_0 against the median temperature of the models in that bin
(the table TTAB, made by make_g0_table.py from the tables of harvest_calib3.py).
Bins with fewer than 100 pixels are skipped. The field of the cloud is the
median of the fields of the bins, weighted by their numbers of pixels, rounded
to two significant digits; the 16th and 84th percentiles give its spread. The
model temperatures are those of the models reconstructed by hires from 160-500 um
with the standard weights, the same quantity as the temperature image of a cloud,
tabulated at 13.5 arcsec (TTAB, its final images) and 36.3 arcsec (TTAB36, its
coarsest fit, the resolution of the 500 um image). They are interpolated in the
beam of the image (keyword BEAM) between the two, and TTAB36 is used for an image
without BEAM. For beams outside 13.5-36.3 arcsec, other wavebands or weights, or
without BEAM, the estimate is used with a warning: it is approximate anyway, because a single field per cloud is an
approximation. A warning is also printed if the healthy pixels (surface
densities of at least 10^19 cm^-2 and positive temperatures) cover less than the
smallest observed Herschel maps (2000 x 2000 pixels of 3 arcsec): the image is
then probably a cutout, and the field should be estimated from the full map.
The fields of all bins up to 10^23.2 cm^-2 are printed; in denser bins they are
biased upward by superposition and internal heating.

The correction must be applied once. It is not idempotent: applied again to an
image it has already corrected, it would raise the values a second time. Every
output carries CREATOR = 'HICORRECT', and any input that carries it is refused,
including the outputs of the Fortran version (inputs with the keyword HICORR,
written by earlier versions of this script, are refused as well).
The outputs also record the radiation field of the correction (HIG0), how it
was obtained (HIG0SRC: 'given with -g0=', 'estimated at 36.3 arcsec', with
the resolution of the model temperatures, or 'default'), the fields
at the 16th and 84th percentiles if it was estimated (HIG0P16, HIG0P84), the
wavebands fitted (HIBANDS) with their relative calibration uncertainties
(HIERRS), and the four constants of the temperature relation (HITMIN, HIT0,
HISSTAR, HIGAMMA), as the Fortran version does.

Surface densities in H2 cm^-2, intensities in MJy/sr, temperatures in K.
"""

import os
import sys
import warnings
import numpy as np
from astropy.io import fits
from astropy.io.fits.verify import VerifyWarning

# CFITSIO truncates a header comment that does not fit on its card without a message, and so does this script
warnings.simplefilter("ignore", VerifyWarning)

# -------------------------------- temperature against the attenuating column
# The relation T(Sigma_a) of Eq. (5) of the paper, fitted by fit_attenuation_law.py to 2093 RADMC-3D models: 2086 Bonnor-Ebert
# spheres of the main grid (100378 shells, the outermost shell of every sphere rejected) and 7 isolated cylinders computed on the
# full theta grid (315 radii, 45 per cylinder). Every shell is weighted by its fraction of the mass of its model, and the spheres
# together and the cylinders together carry half of the total weight each. The mass-weighted scatter about the relation is 2.4%.
TFLOOR = 7.049531     # dust temperature where the radiation cannot reach, K
TSURF = 22.866783     # dust temperature where nothing attenuates it, K
SSTAR = 2.389668e+21   # attenuating column at which the fall sets in, cm^-2
GAMMA = 1.596874     # index of the fall with the attenuating column

# ------------------------------------ opacity at the heating wavelengths
# The gray extinction cross section per H2 molecule at the ultraviolet and optical wavelengths that heat the dust (sigma of the
# paper, Sect. 3.1): A_V = Sigma / 0.94e21 cm^-2 (Bohlin et al. 1978) and tau = A_V / 1.086, so sigma = 9.8e-22 cm^2. A gray
# cross section is adequate because the relation T(Sigma_a) was fitted with it to models computed with the full opacity law.
KAPHEAT = 1.0 / (0.94e21 * 1.086)    # cm^2 per H2, from A_V = N/0.94e21
NANG = 160           # directions used in the angular average

# ----------------------------------------------------------------- the dust
# The opacity of the fit, kappa = KAPPA0 (nu / NU0)^BETA per gram of dust: 10 cm^2 g^-1 at 1000 GHz (299.8 um), that is,
# 10 (300 um / lambda)^2 cm^2 g^-1 within 0.14%. The RADMC-3D models used the same law at wavelengths of 60 um and longer (within
# 0.5%, hires/mc.odepths.tab), so the fit and the models differ only in the temperatures along the line of sight.
KAPPA0 = 10.0        # cm^2 per gram of dust at NU0
NU0 = 1.0e12         # Hz
BETA = 2.0
DUST_TO_GAS = 1.0e-2
MU_H2 = 2.8

AMU = 1.66053906660e-24
H_PLANCK = 6.62607015e-27
K_BOLTZ = 1.380649e-16
C_LIGHT = 2.99792458e10

NDEPTH = 512         # layers used for the integral over depth

# The calibration of the factor at low surface densities on a RADMC-3D model of a diffuse cloud (Sect. 4.3 of the paper).
#
# Why. The analytic layer of the relation needs almost no correction below 10^21 cm^-2, but a radiative transfer model of an
# extended cloud needs about 5% even for thin columns and 15-25% at 2-4.5 x 10^21 cm^-2. The surface layers of the cloud are heated
# by unattenuated ultraviolet light from half of the sky and are up to 3 K warmer than the relation T(Sigma_a) predicts, which a
# gray cross section cannot describe. Below 10^XBLEND[0] the analytic layer is therefore replaced by this cloud: the factor is the
# average of the analytic sphere and the cloud (build_relation_t), blended into the analytic average up to 10^XBLEND[1].
#
# For which images. For every image: the calibration is part of the standard correction, not an adjustment for other wavebands.
# The factor measured on the cloud depends on the wavebands fitted and their weights, as the analytic factor does, so it was
# measured for seven sets, and the table of the set of the image is used (chosen in main() through cloud_key). For any other set,
# the table of the standard set (160-500 um, weights 20/10/10/10%) is used with a warning; the error is then several percent in
# diffuse material.
#
# How. The cloud is the 3D cube of make_cirrus3d.py with the central enhancement switched off: 448 x 448 columns of 12 arcsec
# (6.8 x 6.8 pc at 260 pc), 2 pc deep, whose projection is the cloud map of the simulated sky; margins of 2 pc on every side
# (mirror reflections of the map) keep the heating through the sides away from the mapped area. The emission of each column was
# integrated along the line of sight without convolution (cloud_emission.py), so the tables are relations for single lines of
# sight, independent of the resolution of an image. Each column was fitted with one modified blackbody exactly as here, and the
# tables are the medians of the true over the fitted surface density in bins of 0.1 dex of the fitted surface density, centered on
# CIRRUS_LOGX (cloud_tables.py). A bin with too few columns repeats the one below it. Above the last bin the table is held
# constant, but there the blending into the analytic relation takes over. The keys are the wavebands (um) and the relative
# calibration uncertainties divided by their minimum (only their ratios set the weights of the fit).
CIRRUS_LOGX = np.array([20.55, 20.65, 20.75, 20.85, 20.95, 21.05, 21.15, 21.25, 21.35, 21.45, 21.55, 21.65])
CLOUD_TABLES = {
    # 160-500 um, weights 20/10/10/10 percent (standard)
    ((160.0, 250.0, 350.0, 500.0), (2.0, 1.0, 1.0, 1.0)):
        np.array([1.049, 1.051, 1.053, 1.058, 1.066, 1.075, 1.101, 1.121, 1.146, 1.180, 1.225, 1.251]),
    # 160-500 um, equal weights
    ((160.0, 250.0, 350.0, 500.0), (1.0, 1.0, 1.0, 1.0)):
        np.array([1.057, 1.058, 1.060, 1.067, 1.076, 1.086, 1.120, 1.139, 1.171, 1.214, 1.267, 1.294]),
    # 250-500 um, equal weights
    ((250.0, 350.0, 500.0), (1.0, 1.0, 1.0)):
        np.array([1.032, 1.034, 1.035, 1.039, 1.043, 1.049, 1.065, 1.076, 1.091, 1.110, 1.140, 1.160]),
    # 100-500 um, weights 20/20/10/10/10 percent
    ((100.0, 160.0, 250.0, 350.0, 500.0), (2.0, 2.0, 1.0, 1.0, 1.0)):
        np.array([1.088, 1.090, 1.094, 1.104, 1.120, 1.141, 1.194, 1.231, 1.282, 1.364, 1.430, 1.430]),
    # 70-500 um, weights 20/20/20/10/10/10 percent
    ((70.0, 100.0, 160.0, 250.0, 350.0, 500.0), (2.0, 2.0, 2.0, 1.0, 1.0, 1.0)):
        np.array([1.126, 1.128, 1.136, 1.150, 1.175, 1.216, 1.282, 1.341, 1.421, 1.536, 1.600, 1.600]),
    # 160-350 um, weights 20/10/10 percent (the fit of hires at the resolution of 350 um)
    ((160.0, 250.0, 350.0), (2.0, 1.0, 1.0)):
        np.array([1.070, 1.073, 1.075, 1.084, 1.097, 1.112, 1.156, 1.184, 1.229, 1.297, 1.362, 1.380]),
    # 160-250 um, weights 20/10 percent (the fit of hires at the resolution of 250 um); the last bin repeats the one below it
    ((160.0, 250.0), (2.0, 1.0)):
        np.array([1.102, 1.105, 1.111, 1.123, 1.145, 1.177, 1.246, 1.304, 1.388, 1.520, 1.590, 1.590]),
}
CIRRUS_F = CLOUD_TABLES[((160.0, 250.0, 350.0, 500.0), (2.0, 1.0, 1.0, 1.0))]     # the table in use, set in main()

# The dense part of the factor of the fits of hires at 160-350 and 160-250 um, measured on the radiative transfer models of the
# grid in the field G_0 = 10 (data/gfield/gfield_G0=10.npz of harvest_gfield.py, derived by make_gfield.py). Without 500 um, and
# even more without 350 um, the fitted surface density of dense material depends strongly on the temperatures along the line of
# sight: the cold interior of a dense uniform body contributes little at 160-250 um, so its fitted surface density rises slowly
# with the true one, whereas the models give higher fitted surface densities for the same true one. The analytic relation of
# uniform bodies therefore overestimates the factor of the cores, by up to 30 percent for 160-250 um above 10^22 cm^-2 (for 160-500 um it stays within a few percent, and its relation is kept). The
# pixels of all models are binned in their true surface density (bins of 0.05 dex, in which the populations of all models
# coincide), and the mean ln f is smoothed against the mean log10 of the fitted surface density by a local linear fit with Gaussian
# weights 0.1 dex wide times the square root of the number of pixels, as for the field factor. The factor of these sets follows the
# analytic and cloud relation up to 10^DENSE_X[0], changes to the table of the models by a half cosine in ln f up to 10^DENSE_X[1],
# and follows the table above; it is held at the last value beyond the table and made non-decreasing in main().
DENSE_LOGX = np.array([21.70, 21.75, 21.80, 21.85, 21.90, 21.95, 22.00, 22.05, 22.10, 22.15, 22.20, 22.25, 22.30, 22.35, 22.40, 22.45, 22.50, 22.55, 22.60, 22.65, 22.70, 22.75])
DENSE_TABLES = {
    ((160.0, 250.0, 350.0), (2.0, 1.0, 1.0)):
        np.array([1.331, 1.405, 1.494, 1.595, 1.708, 1.832, 1.965, 2.096, 2.212, 2.320, 2.424, 2.524, 2.611, 2.689, 2.768, 2.846, 2.919, 2.966, 2.994, 3.017, 3.037, 3.049]),
    ((160.0, 250.0), (2.0, 1.0)):
        np.array([1.694, 1.901, 2.148, 2.424, 2.707, 2.956, 3.169, 3.367, 3.551, 3.708, 3.839, 3.961, 4.076, 4.174, 4.227, 4.223, 4.197, 4.172, 4.140, 4.068, 4.068, 4.068]),
}
DENSE_X = (21.7, 22.0)
DENSE_F = None       # the table in use (None for the sets that keep the analytic relation), set in main()
XBLEND = (21.6, 22.0)  # log10 of the fitted surface density over which the cloud calibration gives way to the analytic one
NTABLE = 200         # points of the tabulated relation (ntab of the Fortran version)
NTFIT = 3000         # points of the temperature grid of the fit (ntfit of the Fortran version)
CAL_ERR = {70.0: 0.20, 100.0: 0.20, 160.0: 0.20, 250.0: 0.10, 350.0: 0.10, 500.0: 0.10}
                     # relative calibration uncertainty of each waveband, which sets its weight in the fit, as in hires
SMIN, SMAX = 1.0e20, 1.0e24      # range of the tabulated relation, cm^-2
MAXBANDS = 6         # largest number of wavebands of -bands= and of values of -errors= (mband of the Fortran version)
VERB = 2             # verbosity: 0 errors only, 1 the command line, 2 the full report, 3 also the tabulated relation


def say(text, level=2):
    """Print a line of the report if the verbosity is at least level."""
    if VERB >= level:
        print(text)


def error(text):
    """Print an error, whatever the verbosity."""
    print("\n   HICORRECT: ERROR: %s\n" % text)


def warn(text):
    """Print a warning at the verbosity of the report."""
    say("   HICORRECT: WARNING: %s" % text)

# The field factor g, which adapts the correction factor to a radiation field other than G_0 = 10 (Habing units), measured on the
# grid of radiation fields (harvest_calib3_G0=*.txt.hist.npz). The pixels are binned in the true surface density, 0.05 dex wide,
# where the populations of all fields coincide; each bin gives the mean log10 of the fitted surface density and the mean ln f, and
# ln f is smoothed against the former by a local linear fit with Gaussian weights 0.1 dex wide times the square root of the number
# of pixels; the same at G_0 = 10 is subtracted (make_field_factor.py). Above 10^22.85 cm^-2 the grid has too few pixels, and the
# field factor is held at its value there. Rows are log10 of the fitted surface density, from GX0 in steps of GDX; columns are the
# fields GFIELD. It is interpolated linearly in log G_0 and held constant outside the table.
GFIELD = np.array([0.98, 2.12, 4.61, 10.0, 21.7, 47.1, 102.4, 222.2, 482.5])
GX0, GDX = 20.95, 0.1
GTAB = np.array([
    [0.994, 0.995, 0.998, 1.000, 1.000, 0.999, 0.996, 0.989, 0.995],  # 20.95
    [0.987, 0.992, 0.995, 1.000, 1.000, 0.999, 0.995, 0.989, 0.990],  # 21.05
    [0.979, 0.988, 0.991, 1.000, 1.001, 1.000, 0.995, 0.988, 0.986],  # 21.15
    [0.971, 0.981, 0.987, 1.000, 1.004, 1.004, 0.996, 0.989, 0.984],  # 21.25
    [0.958, 0.970, 0.981, 1.000, 1.009, 1.012, 1.001, 0.991, 0.981],  # 21.35
    [0.942, 0.957, 0.970, 1.000, 1.014, 1.022, 1.012, 0.995, 0.978],  # 21.45
    [0.924, 0.943, 0.962, 1.000, 1.028, 1.044, 1.035, 1.010, 0.984],  # 21.55
    [0.905, 0.928, 0.955, 1.000, 1.051, 1.080, 1.074, 1.040, 0.999],  # 21.65
    [0.878, 0.906, 0.943, 1.000, 1.082, 1.130, 1.130, 1.082, 1.014],  # 21.75
    [0.845, 0.877, 0.924, 1.000, 1.103, 1.175, 1.177, 1.113, 1.015],  # 21.85
    [0.815, 0.850, 0.907, 1.000, 1.121, 1.215, 1.209, 1.120, 1.004],  # 21.95
    [0.793, 0.833, 0.899, 1.000, 1.134, 1.242, 1.223, 1.110, 0.973],  # 22.05
    [0.785, 0.824, 0.896, 1.000, 1.140, 1.240, 1.206, 1.089, 0.943],  # 22.15
    [0.777, 0.817, 0.891, 1.000, 1.136, 1.223, 1.177, 1.052, 0.907],  # 22.25
    [0.768, 0.812, 0.888, 1.000, 1.126, 1.205, 1.147, 1.018, 0.869],  # 22.35
    [0.763, 0.810, 0.882, 1.000, 1.101, 1.181, 1.114, 0.977, 0.835],  # 22.45
    [0.762, 0.811, 0.880, 1.000, 1.080, 1.161, 1.083, 0.939, 0.798],  # 22.55
    [0.764, 0.810, 0.882, 1.000, 1.064, 1.132, 1.050, 0.908, 0.768],  # 22.65
    [0.770, 0.808, 0.889, 1.000, 1.075, 1.111, 1.024, 0.884, 0.746],  # 22.75
    [0.769, 0.807, 0.891, 1.000, 1.085, 1.098, 1.005, 0.863, 0.723],  # 22.85
    [0.769, 0.807, 0.891, 1.000, 1.085, 1.098, 1.005, 0.863, 0.723],  # 22.95
    [0.769, 0.807, 0.891, 1.000, 1.085, 1.098, 1.005, 0.863, 0.723],  # 23.05
    [0.769, 0.807, 0.891, 1.000, 1.085, 1.098, 1.005, 0.863, 0.723],  # 23.15
    [0.769, 0.807, 0.891, 1.000, 1.085, 1.098, 1.005, 0.863, 0.723],  # 23.25
])

# The field factor of the fits of hires at 160-350 um (weights 20/10/10 percent) and 160-250 um (20/10 percent), derived in the
# same way from the grid of radiation fields (harvest_gfield.py, make_gfield.py) at the resolutions of those fits (24.9 and
# 18.2 arcsec). For 160-500 um the same derivation at 36.3 arcsec reproduces GTAB within 1 percent (3 percent at most); the other
# sets use GTAB.
GTAB_350 = np.array([
    [0.990, 0.999, 0.997, 1.000, 1.000, 0.998, 0.996, 1.001, 0.992],  # 20.95
    [0.983, 0.993, 0.995, 1.000, 1.001, 0.999, 0.995, 0.997, 0.989],  # 21.05
    [0.975, 0.983, 0.991, 1.000, 1.003, 1.000, 0.994, 0.990, 0.987],  # 21.15
    [0.960, 0.971, 0.984, 1.000, 1.007, 1.005, 0.996, 0.986, 0.982],  # 21.25
    [0.939, 0.955, 0.972, 1.000, 1.011, 1.013, 1.003, 0.984, 0.972],  # 21.35
    [0.910, 0.934, 0.953, 1.000, 1.020, 1.029, 1.022, 0.986, 0.961],  # 21.45
    [0.881, 0.910, 0.939, 1.000, 1.049, 1.079, 1.066, 1.015, 0.968],  # 21.55
    [0.849, 0.883, 0.922, 1.000, 1.098, 1.163, 1.149, 1.070, 0.988],  # 21.65
    [0.794, 0.834, 0.890, 1.000, 1.149, 1.261, 1.251, 1.129, 0.996],  # 21.75
    [0.742, 0.786, 0.860, 1.000, 1.194, 1.343, 1.324, 1.160, 0.986],  # 21.85
    [0.693, 0.741, 0.834, 1.000, 1.223, 1.379, 1.340, 1.148, 0.941],  # 21.95
    [0.661, 0.714, 0.820, 1.000, 1.209, 1.333, 1.265, 1.100, 0.887],  # 22.05
    [0.657, 0.716, 0.826, 1.000, 1.195, 1.300, 1.203, 1.034, 0.839],  # 22.15
    [0.659, 0.718, 0.829, 1.000, 1.161, 1.254, 1.148, 0.985, 0.785],  # 22.25
    [0.667, 0.728, 0.838, 1.000, 1.106, 1.224, 1.110, 0.935, 0.749],  # 22.35
    [0.670, 0.730, 0.839, 1.000, 1.053, 1.199, 1.083, 0.887, 0.708],  # 22.45
    [0.673, 0.735, 0.847, 1.000, 1.042, 1.162, 1.050, 0.858, 0.676],  # 22.55
    [0.688, 0.750, 0.854, 1.000, 1.087, 1.150, 1.028, 0.840, 0.663],  # 22.65
    [0.686, 0.744, 0.851, 1.000, 1.127, 1.133, 1.013, 0.822, 0.650],  # 22.75
    [0.686, 0.744, 0.851, 1.000, 1.127, 1.133, 1.013, 0.822, 0.650],  # 22.85
    [0.686, 0.744, 0.851, 1.000, 1.127, 1.133, 1.013, 0.822, 0.650],  # 22.95
    [0.686, 0.744, 0.851, 1.000, 1.127, 1.133, 1.013, 0.822, 0.650],  # 23.05
    [0.686, 0.744, 0.851, 1.000, 1.127, 1.133, 1.013, 0.822, 0.650],  # 23.15
    [0.686, 0.744, 0.851, 1.000, 1.127, 1.133, 1.013, 0.822, 0.650],  # 23.25
])
GTAB_250 = np.array([
    [0.986, 0.997, 0.996, 1.000, 1.000, 0.997, 0.993, 0.997, 0.988],  # 20.95
    [0.976, 0.989, 0.993, 1.000, 1.001, 0.998, 0.991, 0.991, 0.983],  # 21.05
    [0.964, 0.975, 0.988, 1.000, 1.005, 1.000, 0.990, 0.982, 0.979],  # 21.15
    [0.941, 0.956, 0.977, 1.000, 1.012, 1.008, 0.992, 0.977, 0.969],  # 21.25
    [0.907, 0.930, 0.955, 1.000, 1.020, 1.023, 1.007, 0.972, 0.950],  # 21.35
    [0.860, 0.893, 0.926, 1.000, 1.046, 1.072, 1.051, 0.981, 0.933],  # 21.45
    [0.810, 0.849, 0.898, 1.000, 1.128, 1.212, 1.168, 1.049, 0.945],  # 21.55
    [0.734, 0.781, 0.848, 1.000, 1.247, 1.431, 1.380, 1.155, 0.959],  # 21.65
    [0.625, 0.681, 0.780, 1.000, 1.344, 1.602, 1.535, 1.216, 0.933],  # 21.75
    [0.545, 0.606, 0.735, 1.000, 1.354, 1.554, 1.461, 1.195, 0.867],  # 21.85
    [0.511, 0.582, 0.736, 1.000, 1.278, 1.420, 1.283, 1.097, 0.815],  # 21.95
    [0.524, 0.605, 0.761, 1.000, 1.238, 1.346, 1.177, 1.020, 0.765],  # 22.05
    [0.547, 0.628, 0.782, 1.000, 1.142, 1.284, 1.125, 0.964, 0.717],  # 22.15
    [0.573, 0.656, 0.799, 1.000, 1.057, 1.253, 1.120, 0.914, 0.688],  # 22.25
    [0.589, 0.664, 0.803, 1.000, 0.969, 1.207, 1.103, 0.879, 0.653],  # 22.35
    [0.606, 0.687, 0.828, 1.000, 1.018, 1.190, 1.080, 0.871, 0.645],  # 22.45
    [0.631, 0.713, 0.833, 1.000, 1.099, 1.193, 1.085, 0.871, 0.653],  # 22.55
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 22.65
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 22.75
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 22.85
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 22.95
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 23.05
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 23.15
    [0.650, 0.709, 0.828, 1.000, 1.099, 1.193, 1.076, 0.881, 0.659],  # 23.25
])
GTABS = {((160.0, 250.0, 350.0), (2.0, 1.0, 1.0)): GTAB_350, ((160.0, 250.0), (2.0, 1.0)): GTAB_250}


def field_factor(logs, g0, table=None):
    """Field factor g of the correction factor for the field g0, at log10 of the fitted surface density logs (Eq. 9 of the paper).

    The field g0 is clipped to the grid of fields GFIELD. The two columns of GTAB that bracket log g0 are combined linearly in
    log g0 and in ln g (so g of a field between two rungs is their geometric interpolation), and the result is interpolated
    linearly in log Sigma_F along the rows, held at the end values outside the table. At G_0 = 10 the column is exactly 1."""
    gt = GTAB if table is None else table
    x = np.asarray(logs, float)
    t = np.clip(np.log10(g0), np.log10(GFIELD[0]), np.log10(GFIELD[-1]))
    lg = np.log10(GFIELD)
    j = min(max(int(np.searchsorted(lg, t)) - 1, 0), len(lg) - 2)
    a = (t - lg[j]) / (lg[j + 1] - lg[j])
    xs = GX0 + GDX * np.arange(gt.shape[0])
    lr = (1.0 - a) * np.log(gt[:, j]) + a * np.log(gt[:, j + 1])
    return np.exp(np.interp(x, xs, lr))


# The radiation field of a cloud is estimated from the fitted temperatures of its diffuse material. TTAB is the median fitted
# temperature (K) of the models of the grid in each field GFIELD, in bins of 0.2 dex of the fitted surface density from 10^TX0
# cm^-2, from the temperature images of hires at 13.5 arcsec of the models, reconstructed from 160-500 um with the standard weights
# (make_g0_table.py on the tables of harvest_calib3.py; NaN where a bin has no models).
TX0, TDX = 21.0, 0.2
TXFIELD = 21.8       # upper limit of the diffuse bins from which the field is taken
TMINPIX = 100        # bins with fewer pixels of the image are skipped
TTAB = np.array([
    [14.900, 15.500, 16.300, 17.700, 19.300, 21.700, 24.300, 27.500, 33.900],  # 21.0-21.2
    [14.900, 15.300, 16.100, 17.300, 19.100, 21.300, 23.900, 27.100, 30.700],  # 21.2-21.4
    [13.900, 14.100, 14.700, 15.700, 17.100, 18.900, 20.900, 23.700, 26.700],  # 21.4-21.6
    [12.500, 12.900, 13.300, 14.100, 15.300, 16.700, 18.500, 20.500, 22.700],  # 21.6-21.8
    [12.300, 11.700, 12.100, 12.900, 14.100, 15.300, 16.900, 18.500, 20.300],  # 21.8-22.0
    [11.300, 11.500, 11.300, 11.900, 13.041, 14.500, 15.900, 17.300, 18.700],  # 22.0-22.2
    [10.500, 10.700, 11.100, 11.100, 12.100, 13.293, 14.700, 15.900, 17.900],  # 22.2-22.4
    [ 9.700,  9.900, 10.300, 11.100, 11.100, 12.100, 14.103, 15.300, 17.300],  # 22.4-22.6
    [ 8.897,  9.100,  9.500, 10.100, 11.100, 12.100, 13.300, 14.300, 15.513],  # 22.6-22.8
    [ 8.100,  8.300,  8.569,  9.100, 10.071, 10.900, 11.900, 13.300, 14.700],  # 22.8-23.0
    [ 7.900,  8.100,  8.500, np.nan, np.nan, np.nan, np.nan, 13.015, 14.100],  # 23.0-23.2
])

# The same for the fit of hires at its coarsest resolution, 36.3 arcsec, the resolution of the 500 um image, at which the
# improved hires estimates the field before any finer image exists (make_g0_table.py with r36p3 on the tables of
# harvest_calib3.py --coarse). For beams between 13.5 and 36.3 arcsec the two tables are interpolated; if this one is all NaN,
# the table of 13.5 arcsec is used at every resolution.
TTAB36 = np.array([
    [14.900, 15.500, 16.300, 17.500, 19.300, 21.700, 24.300, 27.500, 33.900],  # 21.0-21.2
    [14.900, 15.300, 16.100, 17.300, 19.100, 21.300, 23.900, 27.100, 30.700],  # 21.2-21.4
    [13.900, 14.100, 14.700, 15.700, 17.100, 18.900, 20.900, 23.500, 26.500],  # 21.4-21.6
    [12.500, 12.700, 13.300, 14.100, 15.100, 16.500, 18.300, 20.300, 22.500],  # 21.6-21.8
    [12.300, 11.500, 12.100, 12.700, 13.900, 15.126, 16.700, 18.300, 20.100],  # 21.8-22.0
    [11.300, 11.500, 11.100, 11.854, 12.900, 14.100, 15.500, 16.900, 18.500],  # 22.0-22.2
    [10.300, 10.700, 11.100, 10.900, 11.900, 13.020, 14.500, 15.700, 17.500],  # 22.2-22.4
    [ 9.500,  9.700, 10.100, 10.900, 10.702, 11.853, 13.900, 14.900, 16.900],  # 22.4-22.6
    [ 8.700,  8.900,  9.300,  9.900, 10.900, 11.900, 13.100, 14.100, 15.374],  # 22.6-22.8
    [ 8.100,  8.300,  8.500,  9.100,  9.900, 10.700, 11.700, 12.988, 14.500],  # 22.8-23.0
    [ 7.900,  8.100,  8.500, np.nan, np.nan, np.nan, np.nan, 12.700, 13.900],  # 23.0-23.2
])


def wmedian(v, w):
    """Median of the values v with the weights w, interpolated between the cumulative weights at the centers of the values."""
    k = np.argsort(v)
    v, w = np.asarray(v, float)[k], np.asarray(w, float)[k]
    c = np.cumsum(w)
    c = (c - 0.5 * w) / c[-1]
    return float(np.interp(0.5, c, v))


def estimate_field(sd, temp, verbose=False, table=None):
    """Radiation field of a cloud from its fitted surface density and temperature images, as in Appendix C.2 of the paper: the
    fields at the 16th, 50th and 84th percentiles of the temperature (pixel-weighted medians over the diffuse bins), the fraction
    of the binned pixels warmer than the strongest field allows, the number of diffuse pixels used, and the fraction of these
    warmer than the strongest field allows. The table of model
    temperatures is TTAB unless another one (TTAB36) is given."""
    tab = TTAB if table is None else table
    ok = (sd > 0.0) & (temp > 0.0) & np.isfinite(sd) & np.isfinite(temp)
    x = np.log10(sd[ok])
    tt = temp[ok]
    nb = tab.shape[0]
    edges = TX0 + TDX * np.arange(nb + 1)
    d16, d50, d84 = [], [], []
    nall, nhot, nhotd = 0, 0, 0
    if verbose:
        print("\n   fields that the temperatures of the image require, in bins of the fitted surface density:")
        print("   log10 Sigma_F       pixels   T (K) at 16, 50, 84%     G_0 at 16, 50, 84%           too warm")

    def field_of(t, gs, tm):
        if t < tm[0]:
            return gs[0], "<"
        if t > tm[-1]:
            return gs[-1], ">"
        return 10.0 ** np.interp(t, tm, np.log10(gs)), " "

    for k in range(nb):
        s = (x >= edges[k]) & (x < edges[k + 1])
        npx = int(s.sum())
        okm = np.isfinite(tab[k])
        if npx < TMINPIX or okm.sum() < 2:
            continue
        gs = GFIELD[okm]
        # the model temperatures must increase with the field for the interpolation of log G_0 against them; a few bins have
        # equal or slightly decreasing values from the binning of the models, which are raised to the previous value
        tm = np.maximum.accumulate(tab[k, okm])
        tp = np.percentile(tt[s], [16.0, 50.0, 84.0])
        fl = [field_of(v, gs, tm) for v in tp]
        hot = int((tt[s] > tm[-1]).sum())
        nall += npx
        nhot += hot
        if edges[k + 1] <= TXFIELD + 1.0e-6:
            d16.append((fl[0][0], npx))
            d50.append((fl[1][0], npx))
            d84.append((fl[2][0], npx))
            nhotd += hot
        if verbose:
            print("   %4.1f -- %4.1f %10d   %6.1f %6.1f %6.1f   %s %s %s   %6.1f%%%s"
                  % (edges[k], edges[k + 1], npx, tp[0], tp[1], tp[2],
                     " ".join("%1s%6.3g" % (f[1], f[0]) for f in fl[:1]), " ".join("%1s%6.3g" % (f[1], f[0]) for f in fl[1:2]),
                     " ".join("%1s%6.3g" % (f[1], f[0]) for f in fl[2:]), 100.0 * hot / npx,
                     "" if edges[k + 1] <= TXFIELD + 1.0e-6 else "   (not used)"))
    if not d50:
        return None
    wm = lambda lst: wmedian([a for a, _ in lst], [b for _, b in lst])
    ndif = sum(b for _, b in d50)
    return wm(d16), wm(d50), wm(d84), (nhot / nall if nall else 0.0), ndif, (nhotd / ndif if ndif else 0.0)


def is_temperature(a):
    """True if the image a looks like a temperature image: more of its pixels lie between 1 and 10^4 (temperatures in K) than above
    10^4 (surface densities in cm^-2). Pixels below 1, such as the wild low values around the usable area of some images, are
    ignored."""
    a = np.nan_to_num(a)
    return int(((a >= 1.0) & (a < 1.0e4)).sum()) > int((a >= 1.0e4).sum())


def round2(g):
    """A field rounded to two significant digits."""
    return float("%.2g" % g)


def planck(t, wave_um):
    nu = C_LIGHT / (wave_um * 1.0e-4)
    x = np.clip(H_PLANCK * nu / (K_BOLTZ * np.asarray(t, float)), 1e-8, 500.0)
    return 2.0 * H_PLANCK * nu ** 3 / C_LIGHT ** 2 / np.expm1(x)


def cnu(wave_um):
    """Intensity in MJy/sr per unit of B_nu times surface density in cm^-2."""
    nu = C_LIGHT / (wave_um * 1.0e-4)
    return (1.0e17 * KAPPA0 * (nu / NU0) ** BETA
            * DUST_TO_GAS * MU_H2 * AMU)


def temperature(s):
    """Dust temperature at an effective attenuating column s, in cm^-2."""
    return TFLOOR + (TSURF - TFLOOR) * (1.0 + np.asarray(s, float)
                                        / SSTAR) ** (-GAMMA)


def attenuating_column(sigma, geometry="mean"):
    """Effective attenuating column along a line of sight, in cm^-2.

    Returns the value at each of NDEPTH points through the middle of a uniform
    structure of total column sigma, averaged between a sphere and a
    plane-parallel layer. In both cases the angular average is taken over
    NANG directions; the sphere is sampled along a diameter and the layer
    along its normal.
    """
    # Lengths are in units of the half thickness of the structure (the radius of the sphere, half the thickness of the layer), so
    # the column of a path of length l is (sigma / 2) l and its optical depth t0 l. The depth z runs from -1 to 1 through the
    # middle of the line of sight in NDEPTH equal steps; the fractional depth u of the paper is (z + 1) / 2. Because the density is
    # uniform, equal steps in z hold equal masses, and the emission is the plain mean over them (relation_geometry).
    #
    # For every depth, the transmitted fraction exp(-t0 l) is averaged over the directions (the mean intensity of Eq. 3 relative
    # to the external one), and Sigma_a is the column that would give the same fraction in all directions (Eq. 4):
    # Sigma_a = -ln <exp(-t0 l)> / t0 times sigma / 2.
    t0 = KAPHEAT * sigma / 2.0                    # optical depth of the radius
    z = (np.arange(NDEPTH) + 0.5) / NDEPTH * 2.0 - 1.0
    ps = (np.arange(NANG) + 0.5) / NANG * np.pi
    wps = np.sin(ps)                              # solid angle of the directions at the angle ps, for the sphere
    # sphere: distance to the boundary from radius |z|, in units of the radius, along a direction at the angle ps to the outward
    # radial direction (the chord formula); by symmetry the sign of z does not matter
    lsph = (-np.abs(z)[:, None] * np.cos(ps)
            + np.sqrt(np.maximum(1.0 - (np.abs(z)[:, None]
                                        * np.sin(ps)) ** 2, 0.0)))
    jsph = (np.exp(-t0 * lsph) * wps).sum(axis=1) / wps.sum()
    # layer: the path is (1 -/+ z) / |mu|, toward the front or the back face; mu, the cosine of the angle to the normal, is spaced
    # uniformly, so all directions represent equal solid angles and a plain mean is the angular average. Directions close to the
    # plane of the layer (small |mu|) cross a very long path and deliver almost nothing, however thin the layer is.
    mu = (np.arange(NANG) + 0.5) / NANG * 2.0 - 1.0
    dlay = np.where(mu > 0.0, (1.0 - z[:, None]) / np.abs(mu),
                    (1.0 + z[:, None]) / np.abs(mu))
    jlay = np.exp(-t0 * dlay).mean(axis=1)
    ssph = -np.log(np.maximum(jsph, 1e-300)) / max(t0, 1e-12)
    slay = -np.log(np.maximum(jlay, 1e-300)) / max(t0, 1e-12)
    # the two limiting shapes (Sect. 4.2 of the paper): the sphere alone is needed for the calibration on the diffuse cloud
    # (build_relation_t); the correction itself uses the average of the attenuating columns of the sphere and the layer
    if geometry == "sphere":
        return ssph * sigma / 2.0
    return 0.5 * (ssph + slay) * sigma / 2.0


def parse_bands(text):
    """Wavelengths in micron of the fitted wavebands, from a list separated by commas, sorted."""
    return sorted(float(w) for w in text.split(",") if w.strip())


def cloud_key(waves, errs):
    """The key of CLOUD_TABLES for the wavebands and their relative calibration uncertainties (only the ratios matter)."""
    e = np.array(errs, float) / min(errs)
    return tuple(float(w) for w in waves), tuple(float(np.round(v, 3)) for v in e)


STANDARD_KEY = ((160.0, 250.0, 350.0, 500.0), (2.0, 1.0, 1.0, 1.0))


def build_relation(waves):
    """Fitted surface density and the factor that restores the true one.

    Both arrays are increasing in the fitted surface density, so they can be
    interpolated directly onto an observed image.
    """
    fitted, factor, _ = build_relation_t(waves)
    return fitted, factor


def relation_for(waves, errs=None):
    """Fitted surface density and the factor of G_0 = 10 for the wavebands waves and their relative calibration uncertainties errs
    (default: those of hires, 0.2 at 160 um and shorter, 0.1 at longer wavelengths), with the calibration on the diffuse cloud of
    that set (the standard one with a warning if it has none) and the factor held at its maximum, as main() computes them. For use
    as a library (hires_algorithm.py); the globals CIRRUS_F and CAL_ERR are restored afterwards."""
    global CIRRUS_F, CAL_ERR, DENSE_F
    waves = [float(w) for w in waves]
    if errs is None:
        errs = [0.2 if w <= 170.0 else 0.1 for w in waves]
    key = cloud_key(waves, errs)
    if key not in CLOUD_TABLES:
        warn("no calibration on the diffuse cloud for %s um; that of the standard set is used" % "-".join("%d" % w for w in waves))
    saved = CIRRUS_F, CAL_ERR, DENSE_F
    try:
        CIRRUS_F = CLOUD_TABLES.get(key, CLOUD_TABLES[STANDARD_KEY])
        CAL_ERR = {**saved[1], **dict(zip(waves, errs))}
        DENSE_F = DENSE_TABLES.get(key)
        fitted, factor = build_relation(waves)
    finally:
        CIRRUS_F, CAL_ERR, DENSE_F = saved
    return fitted, np.maximum.accumulate(factor)


def build_relation_t(waves):
    """Fitted surface density, the factor that restores the true one, and the
    temperature that the fit returns.

    Two analytic relations are computed: the average of a uniform sphere and a
    uniform layer, and the sphere alone. Below the fitted surface density
    10^XBLEND[0], the factor is the average of the sphere and the RADMC-3D
    cloud, which replaces the analytic layer there. The difference between
    that and the analytic average is then reduced smoothly to zero at
    10^XBLEND[1], above which the factor is the analytic average."""
    fitted, factor, tfit = relation_geometry(waves, "mean")      # the analytic average of the sphere and the layer
    fsph, factsph, _ = relation_geometry(waves, "sphere")       # the analytic sphere alone
    x = np.log10(fitted)
    xs = np.log10(fsph)
    fs = np.interp(x, xs, factsph)                         # the sphere at the fitted surface densities of the average
    fc = np.interp(x, CIRRUS_LOGX, CIRRUS_F)              # the cloud, held constant beyond the ends of its table
    # d is the change from the analytic average to the calibrated factor, the average of the sphere and the cloud
    d = 0.5 * (fs + fc) - factor
    x0, x1 = XBLEND
    # Below 10^x0 the full change d is applied. Above, the change is frozen at its value d0 at 10^x0 and tapered to zero at 10^x1
    # by a half cosine w, so that the factor stays continuous and smooth and equals the analytic average above 10^x1.
    d0 = np.interp(x0, x, d)                               # the change interpolated at 10^x0
    d = np.where(x > x0, d0, d)
    w = np.where(x <= x0, 1.0, np.where(x >= x1, 0.0, 0.5 * (1.0 + np.cos(np.pi * (x - x0) / (x1 - x0)))))
    factor = factor + w * d
    if DENSE_F is not None:
        # the dense part measured on the radiative transfer models (DENSE_TABLES), joined by a half cosine in ln f
        y0, y1 = DENSE_X
        fd = np.interp(x, DENSE_LOGX, DENSE_F)
        v = np.where(x <= y0, 0.0, np.where(x >= y1, 1.0, 0.5 * (1.0 - np.cos(np.pi * (x - y0) / (y1 - y0)))))
        factor = np.exp((1.0 - v) * np.log(factor) + v * np.log(fd))
    return fitted, factor, tfit


def relation_geometry(waves, geometry):
    """The analytic relation for the given geometry ("mean" or "sphere"): steps (2)-(5) of Sect. 4.1 of the paper.

    For NTABLE true surface densities from SMIN to SMAX, the temperatures along the line of sight are computed, the intensities are
    integrated over depth, and one modified blackbody is fitted to them as the reconstruction fits the observed images. Returns the
    fitted surface density, the factor (true over fitted), and the fitted temperature. The fitted surface density increases with
    the true one, so the factor can be tabulated against it."""
    wref = waves[-1]                                       # the reference waveband, the longest one
    # The fit is a search over a fine grid of temperatures that spans the whole range of the relation. For each temperature the
    # best amplitude follows from linear least squares, and the temperature with the smallest chi^2 is the fitted one.
    tgrid = np.geomspace(0.98 * TFLOOR, 1.02 * TSURF, NTFIT)
    model = np.array([[cnu(w) * planck(t, w) for w in waves] for t in tgrid])
    sigma = np.geomspace(SMIN, SMAX, NTABLE)
    fitted = np.empty(NTABLE)
    tfit = np.empty(NTABLE)
    for i, sig in enumerate(sigma):
        t = temperature(attenuating_column(sig, geometry))     # Eqs. (4) and (5) at every depth
        # Eq. (6): optically thin emission; for a uniform body the integral over u is the mean over the depths
        obs = np.array([cnu(w) * sig * np.mean(planck(t, w)) for w in waves])
        # weights inversely proportional to the squares of the calibration uncertainties, as in hires
        wgt = 1.0 / (np.array([CAL_ERR.get(w, 0.20) for w in waves]) * obs) ** 2
        amp = ((wgt * obs * model).sum(axis=1)
               / (wgt * model * model).sum(axis=1))
        chi2 = (wgt * (obs - amp[:, None] * model) ** 2).sum(axis=1)
        j = int(np.argmin(chi2))
        # Eq. (7): the fitted surface density is the intensity of the reference waveband divided by the emission per molecule at
        # the fitted temperature (not the amplitude of the fit), as hires derives it
        fitted[i] = (cnu(wref) * sig * np.mean(planck(t, wref))
                     / (cnu(wref) * planck(tgrid[j], wref)))
        tfit[i] = tgrid[j]
    return fitted, sigma / fitted, tfit                    # Eq. (8): f = Sigma / Sigma_F


def invplanck(b, wave_um):
    """Temperature whose Planck function equals b at the wavelength in um."""
    nu = C_LIGHT / (wave_um * 1.0e-4)
    pref = 2.0 * H_PLANCK * nu ** 3 / C_LIGHT ** 2
    return H_PLANCK * nu / (K_BOLTZ * np.log1p(pref / np.maximum(b, 1e-300)))


def stamp(header, g0, waves, g0src="given with -g0=", g0range=None):
    """Record in a header how the image was corrected: the radiation field, the wavebands fitted and the temperature relation,
    with the keywords, values and comments of addkeys of the Fortran version."""
    # the same CREATOR card as the Fortran version writes, which both versions recognize and refuse as an input
    header["CREATOR"] = "HICORRECT"
    if "HICORR" in header:
        del header["HICORR"]
    header["HIG0"] = (float("%.6e" % g0), "radiation field of the correction (Habing units)")
    header["HIG0SRC"] = (g0src, "how the radiation field was obtained")
    if "estimated" in g0src and g0range is not None:
        header["HIG0P16"] = (float("%.6e" % g0range[0]), "estimated field at the 16th percentile of T")
        header["HIG0P84"] = (float("%.6e" % g0range[1]), "estimated field at the 84th percentile of T")
    header["HIBANDS"] = (",".join("%d" % round(w) for w in waves), "wavebands fitted to make the image (um)")
    header["HIERRS"] = (",".join("%.3f" % CAL_ERR.get(w, 0.20) for w in waves), "relative calibration errors of HIBANDS")
    header["HITMIN"] = (TFLOOR, "T_min of the temperature relation (K)")
    header["HIT0"] = (TSURF, "T_max of the temperature relation (K)")
    header["HISSTAR"] = (SSTAR, "Sigma_star of the temperature relation, cm^-2")
    header["HIGAMMA"] = (GAMMA, "gamma of the temperature relation")
    return header


def outname(path, suffix):
    """The name of an output: the input name without '.fits', in the directory of the input, followed by suffix."""
    stem = path[:-5] if path.endswith(".fits") else path
    return stem + suffix


def write_temperature(ftemp, f, good, wref, header, out, g0, waves, g0src="given with -g0=", g0range=None):
    """Dust temperature that goes with the corrected surface density.

    The reconstruction derived the surface density from the reference waveband with the temperature it fitted at the resolution
    of the image. With f times more material on the line of sight, the same intensity of the reference waveband is reproduced by
    colder dust, whose Planck function is that of the fitted temperature divided by f. The fitted temperature image must have the
    resolution and the pixels of the corrected image. Pixels outside the coverage are undefined, and covered pixels without a
    positive fitted temperature are 0, as in the Fortran version.
    """
    t = np.nan_to_num(np.array(fits.getdata(ftemp), float))
    if t.shape != f.shape:
        warn("the temperature image does not match the corrected image,")
        say("   so no temperature map is written.")
        return
    ok = good & (t > 0.0)
    tc = np.where(ok, invplanck(planck(np.where(ok, t, 1.0), wref) / np.where(ok, f, 1.0), wref), 0.0)
    tc = np.where(good, tc, np.nan)
    hh = stamp(header.copy(), g0, waves, g0src, g0range)
    hh["BUNIT"] = "K"
    say("   Writing output image '%s'" % out)
    fits.PrimaryHDU(np.asarray(tc, np.float32), hh).writeto(out, overwrite=True)
    if ok.any():
        say("   Corrected dust temperature: median %.2f K" % np.median(tc[ok]))


def main():
    global CIRRUS_F, CAL_ERR, VERB, DENSE_F
    argv = sys.argv[1:]
    for a in argv:
        if a in ("-verb0", "-verb1", "-verb2", "-verb3"):
            VERB = int(a[5])
    args = [a for a in argv if not a.startswith("-")]
    known = ("-g0=", "-bands=", "-errors=", "-verb0", "-verb1", "-verb2", "-verb3")
    say("\n HICORRECT \u2022 Correct Bias of Surface Density Images (Python version)")
    for a in argv:
        if a.startswith("-") and not a.startswith(known):
            error("unknown option %s" % a)
            return
    if len(args) not in (1, 2):
        if len(args) > 2:
            error("too many images: give the surface density image to be corrected and, optionally, the temperature image"
                  " fitted together with it")
        else:
            print(__doc__)
        return
    if VERB == 1:
        print(" HICORRECT: " + " ".join(argv))

    g0 = [a[4:] for a in argv if a.startswith("-g0=")]
    g0range = None
    if g0:
        try:
            g0 = float(g0[0])
        except ValueError:
            error("cannot read the field from -g0=%s" % g0[0])
            return
        g0src = "given with -g0="
    else:
        g0, g0src = 10.0, "default"
    bands = [a[7:] for a in argv if a.startswith("-bands=")]
    errors = [a[8:] for a in argv if a.startswith("-errors=")]

    ftemp = args[1] if len(args) == 2 else None
    # the file names may be given without the extension '.fits', which is then added
    fits_name = lambda n: n if n.endswith(".fits") else n + ".fits"
    fbase = fits_name(args[0])
    if ftemp is not None:
        ftemp = fits_name(ftemp)

    if bands:
        items = [w for w in bands[0].split(",") if w.strip()]
        if len(items) > MAXBANDS:
            error("At most %d wavebands can be given with -bands=." % MAXBANDS)
            return
        try:
            given = [float(w) for w in items]
        except ValueError:
            error("Cannot read the wavelengths from -bands=%s" % bands[0])
            return
        if len(given) < 3:
            error("Too few wavebands specified (nfit < 3).")
            return
        if int(max(given)) <= 350:
            error("The longest waveband of %d um is too short." % int(max(given)))
            return
    else:
        given = [160.0, 250.0, 350.0, 500.0]
    if errors:
        items = [e for e in errors[0].split(",") if e.strip()]
        if len(items) > MAXBANDS:
            error("at most %d values can be given with -errors=." % MAXBANDS)
            return
        try:
            errs = [float(e) for e in items]
        except ValueError:
            error("cannot read the calibration uncertainties from -errors=%s" % errors[0])
            return
        if len(errs) != len(given):
            error("-errors= must give one value for each waveband of -bands=.")
            return
        if min(errs) <= 0.0:
            error("the values of -errors= must be positive.")
            return
    else:
        errs = [0.20 if w <= 160.5 else 0.10 for w in given]

    for name in [fbase] + ([ftemp] if ftemp is not None else []):
        if not os.path.isfile(name):
            error("'%s' does not exist." % name)
            return

    order = np.argsort(given)
    waves = [given[i] for i in order]
    errs = [errs[i] for i in order]
    CAL_ERR = dict(zip(waves, errs))
    say("   Computing effective attenuating columns (angular averages over %d directions)" % NANG)
    say("   Shielding law T(s) = %.4e + (%.4e - %.4e) * (1 + s / %.4e)**(-%.5f) K" % (TFLOOR, TSURF, TFLOOR, SSTAR, GAMMA))
    say("   Wavebands fitted: %s  reference wavelength: %d um" % (" ".join("%3d" % w for w in waves), waves[-1]))
    say("   Relative calibration uncertainties: %s" % " ".join("%4.2f" % e for e in errs))

    key = cloud_key(waves, errs)
    standard = key == STANDARD_KEY
    DENSE_F = DENSE_TABLES.get(key)
    if key in CLOUD_TABLES:
        CIRRUS_F = CLOUD_TABLES[key]
    else:
        CIRRUS_F = CLOUD_TABLES[STANDARD_KEY]
        warn("no calibration on the diffuse cloud for these wavebands and weights;")
        say("   that of 160-500 um with the standard weights is used, and diffuse material may be corrected")
        say("   by several percent too much or too little.")

    fitted, factor = build_relation(waves)
    # The relation of uniform bodies declines above about 3e22 cm^-2, where such a body is nearly isothermal at the floor
    # temperature; the radiative transfer models of concentrated cores do not, so the factor is held at its maximum there. The hold
    # applies to the factor of G_0 = 10 only: the field factor, measured on the radiative transfer models, declines in strong
    # fields, and that decline is real.
    factor = np.maximum.accumulate(factor)

    hdu = fits.open(fbase)[0]
    if "HICORR" in hdu.header or str(hdu.header.get("CREATOR", "")).startswith("HICORRECT"):
        error("'%s' has already been corrected.\n   The correction is not idempotent and must be applied once only." % fbase)
        return
    base = np.nan_to_num(np.array(hdu.data, float))
    good = base > 0.0
    if not good.any():
        error("the image has no positive pixel.")
        return
    if is_temperature(base):
        error("'%s' looks like a temperature image.\n   The surface density image to be corrected must be given first." % fbase)
        return
    tdata = None
    if ftemp is not None:
        tdata = np.nan_to_num(np.array(fits.getdata(ftemp), float))
        if tdata.shape == base.shape and not is_temperature(tdata):
            error("'%s' does not look like a temperature image." % ftemp)
            return

    # Without -g0=, the field is estimated from the fitted temperatures of the diffuse material (Appendix C.2 of the paper).
    beam = float(hdu.header.get("BEAM", 0.0) or 0.0)
    if g0src == "default" and ftemp is not None:
        if tdata.shape != base.shape:
            warn("Temperature image does not match the image; the field cannot be estimated, and G_0 = 10 is used")
        else:
            # the model temperatures at the resolution of the image: interpolated in the beam between the tables of 13.5 and
            # 36.3 arcsec, the nearer table outside them, and that of 36.3 arcsec, the resolution of the 500 um image at which
            # fits are usually made, for an image without BEAM; between the two, a bin with models in only one table takes
            # its temperatures
            tres = min(max(beam, 13.5), 36.3) if beam > 0.0 else 36.3
            if not np.isfinite(TTAB36).any():
                tres = 13.5
            wt = (tres - 13.5) / (36.3 - 13.5)
            if wt <= 0.0:
                tsel = TTAB
            elif wt >= 1.0:
                tsel = TTAB36
            else:
                tsel = np.where(np.isfinite(TTAB) & np.isfinite(TTAB36), (1.0 - wt) * TTAB + wt * TTAB36,
                                np.where(np.isfinite(TTAB), TTAB, TTAB36))
            est = estimate_field(np.where(good, base, 0.0), tdata, VERB >= 2, tsel)
            if est is None:
                warn("Too few pixels between 10^%.1f and 10^%.1f cm^-2 to estimate the field; G_0 = 10 is used"
                     % (TX0, TXFIELD))
            else:
                g16, g50, g84, hot, ndif, hotd = est
                # the source names the resolution of the model temperatures: that of the image when they match, else that
                # of the table
                if beam > 0.0 and abs(beam / tres - 1.0) <= 0.01:
                    g0src = "estimated at %4.1f arcsec" % tres
                else:
                    g0src = 'estimated with %4.1f" table' % tres
                g0, g0range = round2(g50), (g16, g84)
                say("   Radiation field G_0 estimated from %d pixels in the diffuse material (10^%.1f to 10^%.1f cm^-2):"
                    % (ndif, TX0, TXFIELD))
                say("   G_0 = %8.2f (%8.2f to %8.2f at the 16th and 84th percentiles of the temperature)" % (g50, g16, g84))
                say("   Pixels warmer than the strongest field allows: %5.1f%% of those used (%5.1f%% of all binned pixels)"
                    % (100.0 * hotd, 100.0 * hot))
                # the area of the healthy pixels: surface densities of at least 10^19 cm^-2 (lower values, which some
                # methods produce around the usable area, are taken as bad) and positive temperatures; the smallest observed
                # Herschel maps have about 2000 x 2000 pixels of 3 arcsec, and a smaller area is probably a cutout, whose
                # diffuse material may not represent the field of the cloud
                hd = hdu.header
                dx = abs(hd.get("CDELT1", hd.get("CD1_1", 0.0))) * 3600.0
                dy = abs(hd.get("CDELT2", hd.get("CD2_2", 0.0))) * 3600.0
                ngood = int((good & (base >= 1.0e19) & (tdata > 0.0)).sum())
                area = ngood * dx * dy / 6000.0 ** 2 if dx > 0.0 and dy > 0.0 else ngood / 2000.0 ** 2
                if area < 1.0:
                    warn("the image appears to be a cutout of a larger map; estimate the field from the full map.")
                # a pixel warmer than the strongest field of the models is given that field, so the estimate cannot exceed it:
                # the field at the 84th percentile is a lower limit if more than 16% of the pixels used are too warm, and the
                # estimate itself if more than half
                if hotd > 0.5:
                    warn("%5.1f%% of the diffuse pixels used are warmer than the strongest field allows; the estimate is a lower"
                         " limit." % (100.0 * hotd))
                elif hotd > 0.16:
                    warn("%5.1f%% of the diffuse pixels used are warmer than the strongest field allows; the field at the 84th"
                         " percentile is a lower limit." % (100.0 * hotd))
                if beam <= 0.0:
                    warn("the image has no keyword BEAM; the field was estimated with the model temperatures of %4.1f"
                         " arcsec images." % tres)
                if beam > 0.0 and abs(beam / tres - 1.0) > 0.01:
                    warn("the field was estimated with the model temperatures of %4.1f arcsec images; at %7.2f arcsec it is"
                         " approximate." % (tres, beam))
                if not standard:
                    warn("The field was estimated with the model temperatures of 160-500 um with standard weights; for"
                         " these wavebands or weights it is approximate.")
    elif g0src == "default":
        say("   No temperature image given, so the field strength cannot be estimated")

    say("   Radiation field G_0 = %8.2e (%s)" % (g0, g0src))
    if g0 < GFIELD[0] or g0 > GFIELD[-1]:
        warn("G_0 = %8.2e is outside the grid; the field factor g for the nearest G_0 is used" % g0)
    if g0 != 10.0 and not standard and key not in GTABS:
        warn("The field factor was measured for 160-500, 160-350, and 160-250 um with standard weights; for other wavebands"
             " or weights it is approximate")
    if g0 != 10.0:
        factor = factor * field_factor(np.log10(fitted), g0, GTABS.get(key))      # Eq. (9)
    if VERB >= 3:
        print("   Tabulated relation: fitted surface density and factor that restores the true one")
        for i in range(0, NTABLE, 20):
            print("    %11.4e %7.4f" % (fitted[i], factor[i]))

    # Eq. (10): the factor of every pixel, interpolated in log Sigma_F on the table and held at its end values outside it (the
    # table spans 10^20-10^24 cm^-2 in true surface density); pixels that are not positive carry no surface density
    f = np.where(good, np.interp(np.log10(np.maximum(base, 1.0)), np.log10(fitted), factor,
                                 left=factor[0], right=factor[-1]), 1.0)
    delta = np.where(good, (f - 1.0) * base, 0.0)
    say("   Valid pixels in the image: %12.6e  minmax corrections: %6.4f %6.4f" % (good.sum(), f[good].min(), f[good].max()))
    say("   Ratio of the corrected to uncorrected sums: %7.4f" % ((base + delta)[good].sum() / base[good].sum()))
    p = np.percentile(f[good], [1, 25, 50, 75, 99])
    say("   Correction factors at 1, 25, 50, 75, 99%%: %6.4f %6.4f %6.4f %6.4f %6.4f" % tuple(p))

    # the outputs, written to the directory containing the inputs; pixels outside the coverage are undefined
    bunit = str(hdu.header.get("BUNIT", "")).strip() or "cm-2"
    out = outname(fbase, ".cfactor.fits")
    hh = stamp(hdu.header.copy(), g0, waves, g0src, g0range)
    hh["BUNIT"] = "ratio"
    say("   Writing output image '%s'" % out)
    fits.PrimaryHDU(np.asarray(np.where(good, f, np.nan), np.float32), hh).writeto(out, overwrite=True)
    out = outname(fbase, ".correct.fits")
    hh = stamp(hdu.header.copy(), g0, waves, g0src, g0range)
    hh["BUNIT"] = bunit
    say("   Writing output image '%s'" % out)
    fits.PrimaryHDU(np.asarray(np.where(good, base + delta, np.nan), np.float32), hh).writeto(out, overwrite=True)

    if ftemp is not None:
        if tdata.shape != base.shape:
            warn("the temperature image does not match the corrected image,")
            say("   so no temperature map is written.")
        else:
            tbeam = float(fits.getheader(ftemp).get("BEAM", 0.0) or 0.0)
            if beam > 0.0 and tbeam > 0.0 and abs(tbeam / beam - 1.0) > 0.01:
                error("the temperature image has the resolution %7.2f arcsec, the surface density image %7.2f arcsec.\n"
                      "   They must have the same resolution; no temperature map is written." % (tbeam, beam))
                return
            write_temperature(ftemp, f, good, waves[-1], hdu.header, outname(ftemp, ".correct.fits"), g0, waves, g0src,
                              g0range)
    say("\n Done.\n")


if __name__ == "__main__":
    main()
