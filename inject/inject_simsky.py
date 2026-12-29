#!/usr/bin/env python3
"""
inject_simsky.py -- inject radiative transfer models of Bonnor-Ebert spheres
(grid 260908) into the simulated star-forming region of the surface density
correction paper, whose true surface density is known everywhere, or into the
images of an observed field.

Placement.  Random positions are tried, kept at least MIN_SEP_ARCSEC (and the
sum of the two model sizes) from every core already placed and away from the
image edges.  At each position the true background is the mean true surface
density of the field (cloud and filaments, convolved to 13.5") over disks of
several radii; each model uses the disk whose radius is closest to its radius
R_BE.  A model is eligible if its embedding surface density SD_emb agrees with
that background within EMB_MATCH_FACTOR (so that it is shielded as at this
position, as in the paper) and if its peak ratio, the central surface density
ICSDbsl of its background-subtracted image divided by the background, lies in
PEAK_RATIO_RANGE.  A target peak ratio is drawn uniformly in its logarithm,
and the model is chosen at random among the eligible ones within
RATIO_WINDOW_DEX of it, so that the injected cores span the whole range of
detectability.  Three optional settings of the configuration restrict the
models and positions further: DENSITY_RATIO_RANGE limits the center-to-edge
density ratio (column contr_rho of the grid definition GRID_TABLE),
LOCAL_SIGMA_RANGE limits the true background, and EXCLUDE_TRUTH lists truth
tables of earlier runs whose models must not be used again.  MASS_BINS,
RATIO_BINS, and SIGMA_BINS (edges of bins) distribute the cores evenly over the
bins of the true mass, of the density ratio (with DENSITY_RATIO_RANGE), and of
the background: no bin receives more than its equal share.

Observed fields.  With the images of an observed field in FIELD_PATHS, its
surface density image in TRUE_SIGMA_PATH, and NOISE_SCALE = 0, the cores are
injected into the observed field.  AVOID_CATALOG is then a getsf catalog of the
real sources: the distance of an injected core from every real source is at
least AVOID_FACTOR times the sum of the footprint radius of the source and the
half-maximum width of the core (REPO, the path of the repository, must be given
to read the catalog).  KEEP_BLANK_PIXELS = True leaves the pixels without data
(zero or undefined) unchanged, and COPY_MASKS = True copies the observational
mask <image>.omask.fits of every waveband image under the name of the output
image.

Imitation of real sources.  With MATCH_SOURCES = True, the models are not chosen
by their peak ratios, but so that they resemble the real starless sources of
AVOID_CATALOG (with its .add.cat).  At each position, a real source is drawn
whose background surface density agrees with that of the position within
MATCH_WINDOW (a factor), and the model is searched whose contrasts (peak /
background) at 160, 250, and 350 um and whose half-maximum width at 250 um are
closest to those of the source, given the intensities of the observed images at
this position.  The misfit is the sum of the squared differences of the natural
logarithms divided by the tolerances 0.5 (160 um), 0.2 (250 and 350 um), and
0.15 (width); models up to 1 above the smallest misfit are equally acceptable,
and one of them is chosen at random; the position is skipped if no misfit is
below MATCH_MAX.  The surface density SD_emb of the cloud around the model may
then have any value up to EMB_MATCH_FACTOR times the local background, because
the real sources in dense regions are brighter than models shielded by the
whole observed surface density.  For the fraction MATCH_FAINTER[0] of the cores,
the contrasts are divided by a random factor between 1 and MATCH_FAINTER[1], to
sample the cores below the detection limit.  The truth table then has three
more columns: the number of the imitated source, that factor, and the misfit.

Injection.  The model stamps (background-subtracted with the true crater
background, convolved, 3" pixels) are added to the waveband images at
160-500 um and to the true surface density; 70 um is not injected.  Gaussian
noise is then added to every waveband image.

Outputs (current directory):
    <OUT_PREFIX>.<band>.<res>.fits          injected waveband images with noise
    <OUT_PREFIX>.surfdens.r13p5.fits        true surface density of the injected field
    <OUT_PREFIX>_s<seed>_truth.txt          truth table
    <OUT_PREFIX>.src.surfdens.r13p5.fits    true surface density of the injected cores alone
    <OUT_PREFIX>.src.<band>.<res>.fits      injected cores alone at 160-500 um, without noise
    <OUT_PREFIX>.foots.surfdens.r13p5.fits  true footprints of the cores at 13.5"
The last three are check images, not to be used for the extraction (they are
not written if CHECK_IMAGES = False in the configuration).  The pixels of a
footprint contain the number of the core in the truth table, 0 elsewhere; the
footprints are the masks <stamp>.mask.fits of the models, or disks of radius
R_BE for models without a mask.  Where footprints overlap, the pixel belongs to
the core with the higher surface density.
With --dryrun only the truth table and a summary are written; the stamps are
not read, only their headers.  With --check-images only the truth table and the
check images are written, for example after an injection that has already been
made with the same configuration.

Usage:
    python3 inject_simsky.py [--config inject_config_simsky] [--dryrun] [--check-images]
                             [--measure-noise] [--noise-scale S]
"""
import argparse
import importlib
import os
import shutil
import sys

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, median_filter
from scipy.signal import fftconvolve

PIX = 3.0
BEAM = {'070': 8.4, '160': 13.5, '250': 18.2, '350': 24.9, '500': 36.3}
RES = {'070': 'r8p4', '160': 'r13p5', '250': 'r18p2', '350': 'r24p9', '500': 'r36p3'}
INJECTED = ('160', '250', '350', '500')


# ----------------------------------------------------------------------------
def read_catalog(path):
    """Columns of the grid catalog, keyed by the names of its header line."""
    hdr = None
    rows = []
    for ln in open(path):
        if ln.startswith('#'):
            t = ln[1:].split()
            if t[:4] == ['n', 'i', 'j', 'k']:
                hdr = t
            continue
        if ln.strip():
            rows.append(ln.split())
    if hdr is None:
        raise SystemExit('no column header found in %s' % path)
    cat = {}
    for c, name in enumerate(hdr):
        v = [r[c] for r in rows]
        try:
            cat[name] = np.array(v, float)
        except ValueError:
            cat[name] = np.array(v)
    cat['tag'] = np.array(['i%02dj%02dk%02d' % (int(a), int(b), int(c))
                           for a, b, c in zip(cat['i'], cat['j'], cat['k'])])
    return cat


def density_ratios(path, tags):
    """Center-to-edge density ratios of the models, from the grid definition."""
    ratio = {}
    names = None
    for ln in open(path):
        f = ln.split()
        if f[:1] == ['ID']:
            names = f
        elif f and f[0].isdigit():
            if names is None:
                raise SystemExit('no column header found in %s' % path)
            i, j, k = (int(f[names.index(c)]) for c in 'ijk')
            ratio['i%02dj%02dk%02d' % (i, j, k)] = float(f[names.index('contr_rho')])
    missing = [t for t in tags if t not in ratio]
    if missing:
        raise SystemExit('%d models are missing in %s, the first one is %s' % (len(missing), path, missing[0]))
    return np.array([ratio[t] for t in tags])


def used_models(paths):
    """Model names in the truth tables of earlier runs."""
    used = set()
    for p in paths:
        for ln in open(p):
            if ln.strip() and not ln.startswith('#'):
                used.add(ln.split()[1])
    return used


def stamp_path(cfg, tag, band):
    i, j, k = int(tag[1:3]), int(tag[4:6]), int(tag[7:9])
    d = os.path.join(cfg.STAMP_ROOT, 'cSD_%02d' % i, '%s%02d' % (cfg.STAMP_J_PREFIX, j), '%02d' % k)
    if band == 'SD':
        return os.path.join(d, 'nc.surfdens.%s.r13p5x0.rs3p0as.fits' % cfg.STAMP_SUFFIX)
    return os.path.join(d, 'nc.%sum.%s.%sx0.rs3p0as.fits' % (band, cfg.STAMP_SUFFIX, RES[band]))


def disk_means(img, radii_as):
    """Mean of img over disks of the given radii, centered on every pixel."""
    good = np.isfinite(img)
    a = np.where(good, img, 0.0)
    out = []
    for r in radii_as:
        rp = r / PIX
        n = int(np.ceil(rp))
        yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
        k = (xx ** 2 + yy ** 2 <= rp ** 2).astype(float)
        s = fftconvolve(a, k, mode='same')
        w = fftconvolve(good.astype(float), k, mode='same')
        out.append(np.where(w > 0.5, s / np.maximum(w, 1e-9), np.nan))
    return np.array(out)


def noise_level(img, faint=None, size=3):
    """Robust level of the small-scale fluctuations: 1.4826 MAD of the image
    minus its size x size median filter, over the faintest fraction 'faint' of
    the image smoothed over 20 pixels (all pixels if faint is None).  A 3 x 3
    filter removes most of the sky structure, smoothed by the beam."""
    ok = np.isfinite(img)
    a = np.where(ok, img, np.nanmedian(img))
    r = a - median_filter(a, size=size)
    sel = ok.copy()
    if faint is not None:
        sm = gaussian_filter(a, 20.0)
        sel &= sm <= np.percentile(sm[ok], 100 * faint)
    v = r[sel]
    return 1.4826 * np.median(np.abs(v - np.median(v)))


def corr_fwhm(cfg, b):
    """Correlation FWHM (arcsec) of the noise of band b: NOISE_CORR_ARCSEC is a
    number, a dictionary by band, or 'beam' (the angular resolution of the band)."""
    c = cfg.NOISE_CORR_ARCSEC
    if isinstance(c, str) and c == 'beam':
        return BEAM[b]
    if isinstance(c, dict):
        return c[b]
    return float(c)


def unit_noise(shape, corr_as, rng):
    """White pixel noise convolved with a Gaussian of FWHM corr_as, normalized
    to a unit pixel standard deviation."""
    n = gaussian_filter(rng.standard_normal(shape), corr_as / 2.3548 / PIX)
    return n / n.std()


def pixel_sigma_from_ref(ref, corr_as, size):
    """Pixel standard deviation of correlated noise whose estimator level equals
    that of the reference image (estimator of noise_level with the same filter)."""
    t = unit_noise((512, 512), corr_as, np.random.default_rng(12345))
    return noise_level(ref, faint=0.2, size=size) / noise_level(t, size=size)


def bins_of(cfg, name, v):
    """Bin numbers of v and the largest number of cores per bin; numbers -1 lie outside all bins."""
    edges = getattr(cfg, name, None)
    if not edges:
        return np.zeros(np.shape(v), int), np.array([np.inf])
    b = np.digitize(v, edges) - 1
    b = np.where((b >= 0) & (b < len(edges) - 1), b, -1)
    return b, np.full(len(edges) - 1, np.ceil(cfg.N_CORES / (len(edges) - 1)))


def real_sources(cfg):
    """Pixel positions (0-based) and footprint radii (pixels) of the sources in AVOID_CATALOG."""
    path = getattr(cfg, 'AVOID_CATALOG', None)
    if not path:
        return None
    sys.path.insert(0, os.path.join(cfg.REPO, 'method'))
    from getsf_columns import GetsfTable
    t = GetsfTable(path)

    def col(name):
        v = np.asarray(t.col(name), float)
        return v if len(v) == t.nrows else v.reshape(t.nrows, -1)[:, 0]
    s = getattr(cfg, 'AVOID_BAND', '03')           # number of the 13.5" surface density image in the catalog
    return col('XCO_P') - 1, col('YCO_P') - 1, 0.5 * np.sqrt(col('FOOA' + s) * col('FOOB' + s)) / PIX


def match_targets(cfg):
    """Backgrounds (cm^-2), contrasts, and widths of the real starless sources that the injected cores imitate."""
    sys.path.insert(0, os.path.join(cfg.REPO, 'method'))
    from getsf_columns import GetsfTable
    tables = [GetsfTable(cfg.AVOID_CATALOG), GetsfTable(cfg.AVOID_CATALOG[:-len('.cat')] + '.add.cat')]

    def col(name):
        t = next(t for t in tables if name in t.names)
        v = np.asarray(t.col(name), float)
        return v if len(v) == t.nrows else v.reshape(t.nrows, -1)[:, 0]
    # numbers of the images in the catalog: 70, 160 um, surface density, 250, 350 um
    s70, s160, ssd, s250, s350 = getattr(cfg, 'MATCH_BANDS', ('01', '02', '03', '04', '05'))
    with np.errstate(all='ignore'):
        t = dict(no=col('NO').astype(int), sigma=col('PEAK_BGF' + ssd),
                 width=np.sqrt(col('AFWHM' + s250) * col('BFWHM' + s250)))
        for b, n in (('160', s160), ('250', s250), ('350', s350)):
            t[b] = col('PEAK_SRC' + n) / col('PEAK_BGF' + n)
        protostellar = ((col('SIGNM' + s70) > 5) & (col('FXP_BST' + s70) > 2 * col('FXP_ERR' + s70))
                        & (col('FXT_BST' + s70) > 2 * col('FXT_ERR' + s70)))
        ok = (~protostellar & (col('FXP_BST' + s250) > col('FXP_ERR' + s250)) & (t['250'] > 0) & (t['350'] > 0)
              & (t['sigma'] > 0) & (t['width'] > 0))
    return {k: v[ok] for k, v in t.items()}


def misfit(cat, sfx, nodes, target, faint, intensity):
    """Differences of the models from a real source in contrasts and width, for the given background intensities."""
    with np.errstate(all='ignore'):
        q = (np.log(cat['FWHM250' + sfx][nodes] / target['width']) / 0.15) ** 2
        for b, tol in (('160', 0.5), ('250', 0.2), ('350', 0.2)):
            if b == '160' and target[b] < 0.02:           # not measured reliably
                continue
            contrast = np.maximum(cat['IC' + b + sfx][nodes] / intensity[b], 1e-4)
            q = q + (np.log(contrast / (target[b] / faint)) / tol) ** 2
    return np.where(np.isfinite(q), q, np.inf)


def write_fits(path, data, hdr):
    """Write a float32 image keeping BSCALE = 1 and BZERO = 0, which getsf and
    hires require; astropy drops them on writing, so they are added afterward."""
    fits.writeto(path, data.astype(np.float32), hdr, overwrite=True)
    with fits.open(path, mode='update') as f:
        f[0].header['BSCALE'] = 1.0
        f[0].header['BZERO'] = 0.0


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--config', default='inject_config_simsky')
    ap.add_argument('--dryrun', action='store_true')
    ap.add_argument('--check-images', action='store_true',
                    help='write only the truth table and the images of the cores alone and of their footprints')
    ap.add_argument('--measure-noise', action='store_true',
                    help='only print the noise levels of the reference images and the noise to be added')
    ap.add_argument('--noise-scale', type=float, default=None,
                    help='override NOISE_SCALE of the configuration (0 for noiseless images)')
    a = ap.parse_args()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    cfg = importlib.import_module(a.config)
    rng = np.random.default_rng(cfg.RANDOM_SEED)
    out_truth = '%s_s%d_truth.txt' % (cfg.OUT_PREFIX, cfg.RANDOM_SEED)
    nscale = getattr(cfg, 'NOISE_SCALE', 1.0) if a.noise_scale is None else a.noise_scale
    nfilt_cfg = getattr(cfg, 'NOISE_FILTER', 'auto')

    def nfilt_of(b):
        """Median-filter size of the noise estimator for band b: 'auto' adapts it
        to the correlation length of the noise (2 round(FWHM/PIX) + 1, at least 3),
        because images resampled from coarser pixels have no fluctuations between
        neighboring pixels, and a 3 x 3 filter then measures no noise at all."""
        if nfilt_cfg == 'auto':
            return max(3, 2 * int(round(corr_fwhm(cfg, b) / PIX)) + 1)
        return int(nfilt_cfg)

    def added_sigma(b):
        """Pixel standard deviation (MJy/sr) of the noise added to band b."""
        if not nscale:
            return 0.0
        if getattr(cfg, 'NOISE_SIGMA', None) and b in cfg.NOISE_SIGMA:
            return nscale * cfg.NOISE_SIGMA[b]
        if getattr(cfg, 'NOISE_REF_PATHS', None) and b in cfg.NOISE_REF_PATHS:
            ref = fits.getdata(cfg.NOISE_REF_PATHS[b]).astype(float)
            sig = pixel_sigma_from_ref(ref, corr_fwhm(cfg, b), nfilt_of(b))
            if not sig > 0:
                raise SystemExit('noise level of the reference image of band %s is zero: '
                                 'use a larger NOISE_FILTER or give NOISE_SIGMA' % b)
            return nscale * sig
        return 0.0

    if a.measure_noise:
        print('NOISE_SCALE %g; NOISE_FILTER %s' % (nscale, nfilt_cfg))
        print('band  ref level 3x3  ref level (filter)  filter  correlation FWHM (arcsec)'
              '  pixel sigma added (MJy/sr)')
        for b in cfg.FIELD_PATHS:
            r3 = rf = np.nan
            if getattr(cfg, 'NOISE_REF_PATHS', None) and b in cfg.NOISE_REF_PATHS:
                ref = fits.getdata(cfg.NOISE_REF_PATHS[b]).astype(float)
                r3, rf = noise_level(ref, 0.2, 3), noise_level(ref, 0.2, nfilt_of(b))
            print(' %s   %11.4g   %13.4g     %3d     %11.1f                %11.4g'
                  % (b, r3, rf, nfilt_of(b), corr_fwhm(cfg, b), added_sigma(b)))
        return

    sig, sig_hdr = fits.getdata(cfg.TRUE_SIGMA_PATH, header=True)
    sig = sig.astype(float)
    blanks = getattr(cfg, 'KEEP_BLANK_PIXELS', False)
    if blanks:
        sig = np.where(sig > 0, sig, np.nan)
    ny, nx = sig.shape
    print('true surface density %s: %d x %d pixels, median %.3g cm^-2'
          % (os.path.basename(cfg.TRUE_SIGMA_PATH), nx, ny, np.nanmedian(sig)))
    radii = np.array(cfg.LOCAL_RADII_ARCSEC, float)
    loc = disk_means(sig, radii)

    cat = read_catalog(cfg.BES_CATALOG)
    sfx = cfg.STAMP_SUFFIX
    fw = cat['FWHMSD' + sfx]; ic = cat['ICSD' + sfx]
    mrange = getattr(cfg, 'M_BE_RANGE', (0.0, np.inf))
    use = (np.isfinite(fw) & (fw >= cfg.FWHM_RANGE[0]) & (fw <= cfg.FWHM_RANGE[1]) & (ic > 0)
           & (cat['M_BE'] >= mrange[0]) & (cat['M_BE'] <= mrange[1]))
    drange = getattr(cfg, 'DENSITY_RATIO_RANGE', None)
    if drange:
        dr = density_ratios(cfg.GRID_TABLE, cat['tag'])
        use &= (dr >= drange[0]) & (dr <= drange[1])
    exclude = used_models(getattr(cfg, 'EXCLUDE_TRUTH', ()))
    if exclude:
        use &= ~np.isin(cat['tag'], sorted(exclude))
    nodes = np.where(use)[0]
    scale = np.array([np.argmin(np.abs(np.log(radii / r))) for r in cat['R_BE_as']])
    print('grid: %d nodes, %d with FWHMSD%s in [%g, %g] arcsec and M_BE in [%g, %g] Msun'
          % (len(cat['tag']), len(nodes), sfx, *cfg.FWHM_RANGE, *mrange))
    if drange:
        print('      center-to-edge density ratios limited to [%g, %g]' % tuple(drange))
    if exclude:
        print('      %d models of earlier runs excluded' % len(exclude))

    half = {}                                      # stamp half-widths (pixels)

    def halfwidth(n):
        if n not in half:
            p = stamp_path(cfg, cat['tag'][n], 'SD')
            try:
                half[n] = (fits.getheader(p)['NAXIS1'] - 1) // 2
            except Exception:
                half[n] = -1
        return half[n]

    edge = int(round(cfg.EDGE_MARGIN_ARCSEC / PIX))
    lo_r, hi_r = np.log10(cfg.PEAK_RATIO_RANGE)
    lnmatch = np.log(cfg.EMB_MATCH_FACTOR)
    srange = getattr(cfg, 'LOCAL_SIGMA_RANGE', None)
    if srange:
        print('      true background limited to [%g, %g] cm^-2' % tuple(srange))
    mbin, mquota = bins_of(cfg, 'MASS_BINS', cat['M_BE'][nodes])
    cbin, cquota = bins_of(cfg, 'RATIO_BINS', dr[nodes] if drange else np.zeros(len(nodes)))
    mcount, ccount, scount = np.zeros(len(mquota), int), np.zeros(len(cquota), int), None
    real = real_sources(cfg)
    if real:
        print('      %d real sources avoided' % len(real[0]))
    matching = getattr(cfg, 'MATCH_SOURCES', False)
    if matching:
        targets = match_targets(cfg)
        local = {}
        for b in ('160', '250', '350'):
            a_ = fits.getdata(cfg.FIELD_PATHS[b]).astype(float)
            local[b] = disk_means(np.where(a_ > 0, a_, np.nan), [30.0])[0]
        print('      %d real starless sources can be imitated' % len(targets['no']))
        details = []
    uses = np.zeros(len(cat['tag']), int)
    placed = []                                    # (n, y, x, local Sigma, ratio)
    px, py, pf = [], [], []
    tries = 0
    while len(placed) < cfg.N_CORES and tries < cfg.MAX_TRIES:
        tries += 1
        y, x = int(rng.integers(edge, ny - edge)), int(rng.integers(edge, nx - edge))
        if px:
            d = np.hypot(np.array(px) - x, np.array(py) - y) * PIX
            if d.min() < cfg.MIN_SEP_ARCSEC:
                continue
        s_loc = loc[:, y, x][scale[nodes]]
        if not np.all(np.isfinite(s_loc)):
            continue
        ratio = ic[nodes] / s_loc
        shield = np.log(cat['SD_emb'][nodes] / s_loc)
        ok = (((shield <= lnmatch) if matching else (np.abs(shield) <= lnmatch))
              & (ratio >= cfg.PEAK_RATIO_RANGE[0]) & (ratio <= cfg.PEAK_RATIO_RANGE[1])
              & (uses[nodes] < cfg.MAX_USES_PER_NODE))
        if srange:
            ok &= (s_loc >= srange[0]) & (s_loc <= srange[1])
        sbin, squota = bins_of(cfg, 'SIGMA_BINS', s_loc)
        if scount is None:
            scount = np.zeros(len(squota), int)
        for b, count, quota in ((mbin, mcount, mquota), (cbin, ccount, cquota), (sbin, scount, squota)):
            ok &= (b >= 0) & (count[b] < quota[b])
        if real:
            d = np.hypot(real[0] - x, real[1] - y) * PIX
            gap = (d / getattr(cfg, 'AVOID_FACTOR', 1.0) - real[2] * PIX).min()
            ok &= fw[nodes] <= gap
        if not ok.any():
            continue
        if matching:
            place = loc[1, y, x]                   # background averaged over 30", as the intensities
            near = np.flatnonzero(np.abs(np.log(targets['sigma'] / place)) <= np.log(cfg.MATCH_WINDOW))
            here = {b: local[b][y, x] for b in local}
            if not len(near) or not all(np.isfinite(v) for v in here.values()):
                continue
            q = rng.choice(near)
            faint = (np.exp(rng.uniform(0, np.log(cfg.MATCH_FAINTER[1])))
                     if rng.uniform() < cfg.MATCH_FAINTER[0] else 1.0)
            fit = np.where(ok, misfit(cat, sfx, nodes, {k: v[q] for k, v in targets.items()}, faint, here), np.inf)
            if not fit.min() < cfg.MATCH_MAX:
                continue
            cand = np.where(fit <= fit.min() + 1)[0]
        else:
            target = rng.uniform(lo_r, hi_r)
            dl = np.abs(np.log10(ratio) - target)
            win = ok & (dl <= cfg.RATIO_WINDOW_DEX)
            cand = np.where(win)[0] if win.any() else np.where(ok & (dl == dl[ok].min()))[0]
        rng.shuffle(cand)
        for c in cand:
            n = nodes[c]
            h = halfwidth(n)
            if h < 0 or y - h < 0 or x - h < 0 or y + h >= ny or x + h >= nx:
                continue
            if px:
                d = np.hypot(np.array(px) - x, np.array(py) - y) * PIX
                if np.any(d < fw[n] + np.array(pf)):
                    continue
            placed.append((n, y, x, s_loc[c], ratio[c]))
            if matching:
                details.append((targets['no'][q], faint, fit[c]))
            px.append(x); py.append(y); pf.append(fw[n]); uses[n] += 1
            mcount[mbin[c]] += 1; ccount[cbin[c]] += 1; scount[sbin[c]] += 1
            break
    print('placed %d cores after %d tries' % (len(placed), tries))
    if not placed:
        raise SystemExit('nothing placed')

    # ------------------------------------------------------------------ truth
    P = placed
    nn = np.array([p[0] for p in P])
    sl = np.array([p[3] for p in P]); rr = np.array([p[4] for p in P])
    with open(out_truth, 'w') as f:
        f.write('# Injection truth table -- simulated region %s  seed=%d\n'
                % (os.path.basename(os.path.dirname(cfg.TRUE_SIGMA_PATH)), cfg.RANDOM_SEED))
        f.write('# grid %s, stamps %s; %d cores placed after %d tries\n'
                % (cfg.STAMP_ROOT, sfx, len(P), tries))
        f.write('# minimum separation %.0f" (and >= FWHM_a + FWHM_b); SD_emb within a factor %.3f'
                ' of the local true background; peak ratio in [%g, %g]\n'
                % (cfg.MIN_SEP_ARCSEC, cfg.EMB_MATCH_FACTOR, *cfg.PEAK_RATIO_RANGE))
        f.write('# local_Sigma = mean true surface density of the field (13.5") over the disk of radius'
                ' r_loc_as; peak_ratio = ICSD%s / local_Sigma; x_pix, y_pix 1-based\n' % sfx)
        f.write('# id    model         x_pix  y_pix  local_Sigma  SD_emb       T_BE   rho_BE       M_BE'
                '    R_BE_as  FWHM_SD  scale  peak_ratio  r_loc_as  M_SED4%s%s\n'
                % (sfx, '  source  fainter  misfit' if matching else ''))
        f.write('#' + '-' * 140 + '\n')
        for k, (n, y, x, s, r) in enumerate(P, 1):
            f.write('  %03d  %s  %5d  %5d    %.3e    %.3e    %5.2f  %.3e  %7.4f  %7.2f  %6.2f  1'
                    '     %6.3f    %6.1f  %.4e%s\n'
                    % (k, cat['tag'][n], x + 1, y + 1, s, cat['SD_emb'][n], cat['T_BE'][n],
                       cat['rho_BE'][n], cat['M_BE'][n], cat['R_BE_as'][n], fw[n], r,
                       radii[scale[n]], cat['M_SED4' + sfx][n],
                       '  %6d  %7.2f  %6.2f' % details[k - 1] if matching else ''))
    pc = lambda v: '%.3g (10th %.3g, 90th %.3g)' % (np.median(v), *np.percentile(v, [10, 90]))
    print('  true mass M_BE (Msun):          ' + pc(cat['M_BE'][nn]))
    print('  reported mass M_SED4%s (Msun): ' % sfx + pc(cat['M_SED4' + sfx][nn]))
    print('  local true background (cm^-2):  ' + pc(sl))
    print('  peak ratio:                     ' + pc(rr))
    print('  size FWHM_SD (arcsec):          ' + pc(fw[nn]))
    if drange:
        print('  center-to-edge density ratio:   ' + pc(dr[nn]))
    for name, v in (('MASS_BINS', cat['M_BE'][nn]), ('RATIO_BINS', dr[nn] if drange else None), ('SIGMA_BINS', sl)):
        if getattr(cfg, name, None):
            print('  cores per bin, %-11s     ' % name
                  + '  '.join('%g-%g: %d' % (lo, hi, ((v >= lo) & (v < hi)).sum())
                              for lo, hi in zip(getattr(cfg, name)[:-1], getattr(cfg, name)[1:])))
    print('  distinct grid nodes: %d' % len(set(nn)))
    print('truth table written: %s' % out_truth)
    if a.dryrun:
        return

    # ------------------------------------------------------------- injection
    def add(img, stamp, y, x):
        h = (stamp.shape[0] - 1) // 2
        img[y - h:y + h + 1, x - h:x + h + 1] += np.nan_to_num(stamp)

    if a.check_images or getattr(cfg, 'CHECK_IMAGES', True):
        out = cfg.OUT_PREFIX + '.src.surfdens.r13p5.fits'
        src, foots, highest = (np.zeros(sig.shape) for _ in range(3))
        nomask, empty = 0, []
        for num, (n, y, x, _, _) in enumerate(P, 1):
            stamp = np.nan_to_num(fits.getdata(stamp_path(cfg, cat['tag'][n], 'SD')).astype(float))
            add(src, stamp, y, x)
            h = (stamp.shape[0] - 1) // 2
            mpath = stamp_path(cfg, cat['tag'][n], 'SD')[:-len('.fits')] + '.mask.fits'
            mask = fits.getdata(mpath) > 0 if os.path.exists(mpath) else None
            if mask is None or mask.shape != stamp.shape:
                nomask += 1
                yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
                mask = np.hypot(xx, yy) * PIX <= cat['R_BE_as'][n]
            part = (slice(y - h, y + h + 1), slice(x - h, x + h + 1))
            mine = mask & ((foots[part] == 0) | (stamp > highest[part]))
            foots[part] = np.where(mine, num, foots[part])
            highest[part] = np.where(mine, stamp, highest[part])
        for num in range(1, len(P) + 1):
            if not (foots == num).any():
                empty.append(num)
        chk = fits.getheader(cfg.TRUE_SIGMA_PATH)
        chk['HISTORY'] = 'inject_simsky.py: injected cores alone (seed %d)' % cfg.RANDOM_SEED
        write_fits(out, src, chk)
        chk = fits.getheader(cfg.TRUE_SIGMA_PATH)
        chk['BUNIT'] = 'core number'
        chk['HISTORY'] = 'inject_simsky.py: footprints of the injected cores (seed %d)' % cfg.RANDOM_SEED
        write_fits(cfg.OUT_PREFIX + '.foots.surfdens.r13p5.fits', foots, chk)
        print('  check images of the surface density written; %d cores without a mask image (disks of radius'
              ' R_BE used); footprints cover %.1f%% of the image' % (nomask, 100 * np.mean(foots > 0)))
        if empty:
            print('  cores hidden completely by the footprints of others: ' + ' '.join(map(str, empty)))
        for b in INJECTED:
            src = np.zeros(sig.shape)
            for n, y, x, _, _ in P:
                add(src, fits.getdata(stamp_path(cfg, cat['tag'][n], b)).astype(float), y, x)
            chk = fits.getheader(cfg.FIELD_PATHS[b])
            chk['HISTORY'] = 'inject_simsky.py: injected cores alone (seed %d)' % cfg.RANDOM_SEED
            write_fits('%s.src.%s.%s.fits' % (cfg.OUT_PREFIX, b, RES[b]), src, chk)
        print('  check images at 160-500 um written')
    if a.check_images:
        return

    sd = np.nan_to_num(sig) if blanks else sig.copy()
    for n, y, x, _, _ in P:
        add(sd, fits.getdata(stamp_path(cfg, cat['tag'][n], 'SD')).astype(float), y, x)
    sig_hdr['HISTORY'] = 'inject_simsky.py: %d models of %s added (seed %d)' % (len(P), sfx, cfg.RANDOM_SEED)
    write_fits('%s.surfdens.r13p5.fits' % cfg.OUT_PREFIX, sd, sig_hdr)

    for b, path in cfg.FIELD_PATHS.items():
        img, hdr = fits.getdata(path, header=True)
        img = img.astype(float)
        blank = ~np.isfinite(img) | (img == 0) if blanks else None
        original = img.copy() if blanks else None
        if b in INJECTED:
            for n, y, x, _, _ in P:
                add(img, fits.getdata(stamp_path(cfg, cat['tag'][n], b)).astype(float), y, x)
        level = added_sigma(b)
        if level > 0:
            img += level * unit_noise(img.shape, corr_fwhm(cfg, b), rng)
            hdr['NOISE'] = (level, 'pixel std of added noise (MJy/sr)')
        if blanks:
            img[blank] = original[blank]
        out = '%s.%s.%s.fits' % (cfg.OUT_PREFIX, b, RES[b])
        if getattr(cfg, 'COPY_MASKS', False):
            shutil.copyfile(path[:-len('.fits')] + '.omask.fits', out[:-len('.fits')] + '.omask.fits')
        print('  %s um: %s, noise %s MJy/sr' % (b, 'injected' if b in INJECTED else 'not injected',
                                              '%.4g' % level if level else 'none'))
        hdr['HISTORY'] = 'inject_simsky.py: %d models (seed %d)' % (len(P) if b in INJECTED else 0,
                                                                    cfg.RANDOM_SEED)
        write_fits(out, img, hdr)
    print('images written with prefix %s' % cfg.OUT_PREFIX)


if __name__ == '__main__':
    main()
