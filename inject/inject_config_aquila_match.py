"""
inject_config_aquila_match.py -- configuration of inject_simsky.py for the
injection of cores that IMITATE the real starless sources into the observed
waveband images of the Aquila sub-field.  The purpose is to determine the
completeness and the errors of the sizes and masses for cores with realistic
contrasts and widths in all wavebands.

Differences from inject_config_aquila.py (seed 3003):
  - every core imitates a real source of the extraction hicorrected_g0=33 with
    a similar background: contrasts at 160, 250, and 350 um, width at 250 um;
  - a quarter of the cores is fainter by a random factor of up to 3, to sample
    the cores below the detection limit;
  - backgrounds from 4e21 to 5e22 cm^-2, equal numbers of cores in three bins;
  - the models are not required to be embedded in a cloud with the observed
    surface density, because real sources in dense regions are brighter than
    such models; the main grid (G0 = 10) contains models that match them.

The file is complete and can be used from any folder.  Edit the paths to match
the machine.  After the injection:
  1. hires +hires.cfg complete -g0=33 on the injected waveband images;
  2. getsf with the same configuration as for hicorrected_g0=33.
"""
REPO = '/Users/amenshch/Astronomy/+GITHUB/core-mass-correction'

# ---------------------------------------------------------------------
# Observed field, 975 x 975 pixels of 3"
# ---------------------------------------------------------------------
_AQ = ('/Users/amenshch/Astronomy/+HERSCHEL_EXTRACTIONS/+AQUILA~260pc'
       '/+Images/261127_Herschel-zoom2')
FIELD_PATHS = {
    '070': _AQ + '/aquilaM2-070.image.resamp.zoom2.fits',
    '160': _AQ + '/aquilaM2-160.image.resamp.zoom2+159p9.fits',
    '250': _AQ + '/aquilaM2-250.image.resamp.zoom2+169p7.fits',
    '350': _AQ + '/aquilaM2-350.image.resamp.zoom2+93p0.fits',
    '500': _AQ + '/aquilaM2-500.image.resamp.zoom2+37p0.fits',
}
# corrected 13.5" surface density of the observed field, used only for the placement
_NEW = REPO + '/data/subfield/Aquila/hicorrected_g0=33'
TRUE_SIGMA_PATH = _NEW + '/hi.surface.density.r13p5.correct.fits'
AVOID_CATALOG = _NEW + '/Aquila.s.sources.ok.cat'
AVOID_FACTOR = 0.7               # see inject_simsky.py; real cores overlap each other as well
KEEP_BLANK_PIXELS = True
COPY_MASKS = True                # copies <image>.omask.fits of every image above

# ---------------------------------------------------------------------
# Models: grid 260908, background-subtracted stamps with the true crater
# background ('bsl'), already convolved and resampled to 3" pixels
# ---------------------------------------------------------------------
BES_CATALOG = REPO + '/data/grid/bes_model_grid_final3_catalog'
GRID_TABLE = REPO + '/data/grid/bes_grid_final3.txt'
STAMP_ROOT = '/Users/amenshch/Astronomy/+SIMULATIONS_IMAGES/260908_RT_BES_radmc3d'
STAMP_J_PREFIX = 'M_'
STAMP_SUFFIX = 'bsl'

# ---------------------------------------------------------------------
# Placement
# ---------------------------------------------------------------------
RANDOM_SEED = 3004
N_CORES = 150                    # number of cores wanted
MAX_TRIES = 300000               # random positions tried at most
MIN_SEP_ARCSEC = 75.0            # minimum center separation; also >= FWHM_a + FWHM_b
EDGE_MARGIN_ARCSEC = 60.0        # cores (and their stamps) kept this far from the edges
FWHM_RANGE = (13.5, 80.0)        # observed model size FWHMSDbsl (arcsec)
M_BE_RANGE = (0.01, 40.0)        # true mass of the models (Msun)
SIGMA_BINS = (4.0e21, 1.2e22, 2.5e22, 5.0e22)       # equal numbers of cores in these bins of the background (cm^-2)
PEAK_RATIO_RANGE = (0.001, 1000.0)   # not limited: the contrasts follow from the imitated sources
DENSITY_RATIO_RANGE = (1.5, 1.0e7)   # center-to-edge density ratio; lower values are almost uniform spheres
EMB_MATCH_FACTOR = 2 ** 0.5      # SD_emb at most this factor times the local background
LOCAL_RADII_ARCSEC = (15.0, 30.0, 60.0, 120.0, 240.0)  # disks averaging the background;
                                 # each model uses the radius closest to its R_BE
MAX_USES_PER_NODE = 4            # a grid node is injected at most this many times

MATCH_SOURCES = True             # imitate the real sources, see inject_simsky.py
MATCH_WINDOW = 1.3               # background of the source within this factor of that of the position
MATCH_FAINTER = (0.25, 3.0)      # fraction of fainter cores and largest factor
MATCH_MAX = 6.0                  # largest accepted misfit

NOISE_SCALE = 0.0                # the observed images contain noise
NOISE_CORR_ARCSEC = 6.0          # not used without noise

OUT_PREFIX = 'aquila.match'      # output files are written into the current directory
