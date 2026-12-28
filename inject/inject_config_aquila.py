"""
inject_config_aquila.py -- configuration of inject_simsky.py for the injection
of cores into the OBSERVED waveband images of the Aquila sub-field.  The
purpose is to determine the errors of the sizes and masses, and the
completeness, in a real cloud: only about 40 cores of the earlier run
261128_hires_s2030 could be measured, because most of the injected cores were
too faint for the dense and structured background.

Differences from the runs in the simulated region:
  - no noise is added, because the observed images contain it;
  - the cores avoid the real sources of the extraction with the improved hires
    (hicorrected_g0=33), whose surface density image is used for the placement;
  - the cores are distributed evenly over bins of the true mass, of the
    density ratio, and of the background, so that massive cores and dense
    backgrounds are well sampled;
  - center-to-edge density ratios of up to 350 are allowed, because the grid
    has no cores above 4 Msun with ratios below 50.

The models have the radiation field G0 = 10 of the grid 260908.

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
AVOID_FACTOR = 1.0               # see inject_simsky.py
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
RANDOM_SEED = 3003
N_CORES = 160                    # number of cores wanted
MAX_TRIES = 300000               # random positions tried at most
MIN_SEP_ARCSEC = 75.0            # minimum center separation; also >= FWHM_a + FWHM_b
EDGE_MARGIN_ARCSEC = 60.0        # cores (and their stamps) kept this far from the edges
FWHM_RANGE = (14.0, 80.0)        # observed model size FWHMSDbsl (arcsec)
M_BE_RANGE = (0.05, 10.0)        # true mass of the models (Msun)
MASS_BINS = (0.05, 0.15, 0.4, 1.0, 2.5, 10.0)       # equal numbers of cores in these bins of true mass
RATIO_BINS = (1.5, 14.0, 50.0, 350.0)               # in these bins of the density ratio
SIGMA_BINS = (3.0e21, 6.0e21, 1.2e22, 3.5e22)       # and in these bins of the background (cm^-2)
PEAK_RATIO_RANGE = (0.7, 6.0)    # model peak ICSDbsl (convolved to 13.5") / local background
DENSITY_RATIO_RANGE = (1.5, 350.0)   # center-to-edge density ratio
EMB_MATCH_FACTOR = 2 ** 0.5      # SD_emb within this factor of the local background
LOCAL_RADII_ARCSEC = (15.0, 30.0, 60.0, 120.0, 240.0)  # disks averaging the background;
                                 # each model uses the radius closest to its R_BE
RATIO_WINDOW_DEX = 0.1           # half-width of the window around the drawn peak ratio
MAX_USES_PER_NODE = 4            # a grid node is injected at most this many times

NOISE_SCALE = 0.0                # the observed images contain noise
NOISE_CORR_ARCSEC = 6.0          # not used without noise

OUT_PREFIX = 'aquila.inj'        # output files are written into the current directory
