"""
inject_config_simsky.py -- configuration of inject_simsky.py: injection of
Bonnor-Ebert models of grid 260908 into the simulated star-forming region of
the surface density correction paper (cloud and filaments, without its cores).
Edit the paths to match the machine.
"""
import os

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))

# ---------------------------------------------------------------------
# Simulated region (cloud + 7 filaments, no cores), 1793 x 1793 pixels of 3"
# CHECK: simsky6.w40.<band>.<res>.fits are the images without cores
#        (the files with '.cores' contain the 96 cores of the paper).
# ---------------------------------------------------------------------
_SIM = '/Users/amenshch/Astronomy/+SIMULATIONS_IMAGES/261007_simsky6_RT_enh_cirrdepth=2'
FIELD_PATHS = {
    '070': _SIM + '/simsky6.w40.070.r8p4.fits',
    '160': _SIM + '/simsky6.w40.160.r13p5.fits',
    '250': _SIM + '/simsky6.w40.250.r18p2.fits',
    '350': _SIM + '/simsky6.w40.350.r24p9.fits',
    '500': _SIM + '/simsky6.w40.500.r36p3.fits',
}
# true surface density of the same field, convolved to 13.5"
TRUE_SIGMA_PATH = _SIM + '/simsky6.w40.surfdens.r13p5.fits'

# ---------------------------------------------------------------------
# Models: grid 260908, background-subtracted stamps with the true crater
# background ('bsl'), already convolved and resampled to 3" pixels
# ---------------------------------------------------------------------
BES_CATALOG = _REPO + '/data/grid/bes_model_grid_final3_catalog'
STAMP_ROOT = '/Users/amenshch/Astronomy/+SIMULATIONS_IMAGES/260908_RT_BES_radmc3d'
STAMP_J_PREFIX = 'M_'
STAMP_SUFFIX = 'bsl'

# ---------------------------------------------------------------------
# Placement
# ---------------------------------------------------------------------
RANDOM_SEED = 3001
N_CORES = 300                    # number of cores wanted
MAX_TRIES = 300000               # random positions tried at most
MIN_SEP_ARCSEC = 90.0            # minimum center separation; also >= FWHM_a + FWHM_b
EDGE_MARGIN_ARCSEC = 60.0        # cores (and their stamps) kept this far from the edges
FWHM_RANGE = (15.0, 80.0)        # observed model size FWHMSDbsl (arcsec)
M_BE_RANGE = (0.1, 40.0)         # true mass of the models (Msun)
PEAK_RATIO_RANGE = (0.5, 3.0)    # model peak ICSDbsl / local true background
EMB_MATCH_FACTOR = 2 ** 0.5      # SD_emb within this factor of the local true background
LOCAL_RADII_ARCSEC = (15.0, 30.0, 60.0, 120.0, 240.0)  # disks averaging the background;
                                 # each model uses the radius closest to its R_BE
RATIO_WINDOW_DEX = 0.1           # half-width of the window around the drawn peak ratio
MAX_USES_PER_NODE = 3            # a grid node is injected at most this many times

# ---------------------------------------------------------------------
# Noise: independent Gaussian noise in every band, correlated over
# NOISE_CORR_ARCSEC, with the pixel standard deviation NOISE_SIGMA[band]
# (MJy/sr) if given, otherwise derived from the reference images: the level
# of the residuals from a NOISE_FILTER x NOISE_FILTER median filter in their
# faintest 20% is matched by the added noise.  All levels are multiplied by
# NOISE_SCALE; NOISE_SCALE = 0 gives noiseless images.  Check the levels with
#     python3 inject_simsky.py --measure-noise
# ---------------------------------------------------------------------
_AQ = ('/Users/amenshch/Astronomy/+HERSCHEL_EXTRACTIONS/+AQUILA~260pc'
       '/+Images/261127_Herschel-zoom2')
NOISE_REF_PATHS = {
    '070': _AQ + '/aquilaM2-070.image.resamp.zoom2.fits',
    '160': _AQ + '/aquilaM2-160.image.resamp.zoom2+159p9.fits',
    '250': _AQ + '/aquilaM2-250.image.resamp.zoom2+169p7.fits',
    '350': _AQ + '/aquilaM2-350.image.resamp.zoom2+93p0.fits',
    '500': _AQ + '/aquilaM2-500.image.resamp.zoom2+37p0.fits',
}
NOISE_SIGMA = None               # e.g. {'070': 6.0, '160': 5.5, '250': 2.5, '350': 1.2, '500': 0.5}
NOISE_CORR_ARCSEC = {'070': 3.2, '160': 3.2, '250': 6.0, '350': 10.0, '500': 14.0}
                                 # native map pixels of PACS and SPIRE; FWHM of the convolution of white pixel noise: a number,
                                 # a dictionary by band, or 'beam' (the band resolution,
                                 # as in the getsf benchmark of Men'shchikov 2021)
NOISE_FILTER = 'auto'            # median-filter size of the estimator; 'auto' adapts it to the
                                 # correlation length (3, 3, 5, 7, 11 pixels for 70-500 um)
NOISE_SCALE = 1.0

OUT_PREFIX = 'simsky6.inj'       # output files are written into the current directory
