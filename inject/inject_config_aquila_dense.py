"""
inject_config_aquila_dense.py -- configuration of inject_dense_cores.py for the
injection of cores denser and colder than the Bonnor-Ebert models into the
observed waveband images of the Aquila sub-field (run C, seed 3005).

Every core imitates a real starless source of the extraction hicorrected_g0=33
with a similar background: widths, peaks, and total fluxes at 250 and 350 um,
the ratio of these fluxes (color), and the peak at 160 um where measurable.

Edit the paths to match the machine. After the injection:
  1. hires +hires.cfg complete -g0=33 on the injected waveband images;
  2. getsf with the same configuration as for 261229_match_s3004 (run A), with
     the standard footprint expansion (GETSF_FOOTPRINTS not set).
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
AVOID_CATALOG = _NEW + '/Aquila.s.sources.ok.cat'    # real sources: avoided and imitated
AVOID_FACTOR = 0.7               # distance from real sources, see inject_simsky.py
COPY_MASKS = True                # copies <image>.omask.fits of every image above

# ---------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------
DISTANCE_PC = 260.0
G0 = 33.0                        # radiation field (Habing units)
DENSITY_FACTORS = (1.0, 2.0, 4.0, 8.0)       # density and mass of the core relative to the Bonnor-Ebert model
SHIELDING = (0.0, 5.0e21, 1.0e22)            # additional attenuating surface density (cm^-2)
DENSITY_RATIO_RANGE = (1.5, 350.0)           # center-to-edge density ratio
MODEL_FILE = 'dense_core_models_g33.npz'     # written into the current directory, about 45 MB

# ---------------------------------------------------------------------
# Placement
# ---------------------------------------------------------------------
RANDOM_SEED = 3005
N_CORES = 150                    # number of cores wanted
MAX_TRIES = 300000               # random positions tried at most
MIN_SEP_ARCSEC = 75.0            # minimum separation of the centers of injected cores
EDGE_MARGIN_ARCSEC = 60.0        # cores kept this far from the edges
FWHM_RANGE = (13.5, 80.0)        # half-maximum width of the core at 13.5" (arcsec)
SIGMA_BINS = (4.0e21, 1.2e22, 2.5e22, 5.0e22)        # equal numbers of cores in these bins of the background (cm^-2)
MATCH_WINDOW = 1.3               # background of the source within this factor of that of the position
MATCH_MAX = 12.0                 # largest accepted misfit
MATCH_RANGE = 3.0                # models up to this value above the smallest misfit are equally acceptable
MAX_USES = 4                     # a model is injected at most this many times

OUT_PREFIX = 'aquila.dense'      # output files are written into the current directory
