#!/usr/bin/env python3
"""
getsf_stamps.py -- extraction of every grid model by getsf in its own stamp,
on the hires surface density at 13.5" (single image), with noise added (and
optionally a fluctuating background), without and with the hicorrect correction.

For every node and realization r:
  1. <work>/<node>/r<r>/+images/hi.surface.density.r13p5.fits =
     the model's hires image <node>/+hires/+results/hi.surface.density.r13p5.fits,
     with its zeroed border strips (made by hires) and other zero or masked
     pixels treated as missing, extended, if smaller than 4.2 maxsize (the
     largest scales of getsf), with its own azimuthally averaged radial
     profile, which also refills the missing pixels;
     + Gaussian noise correlated over NOISE_CORR_AS, pixel standard deviation
       NOISE_SIGMA (cm^-2; 1.1e20 was measured in the hires surface density of
       the injection run 261130_a2);
     + with --fluct > 0, a scale-free background of zero mean (power spectrum
       k^-3, convolved with the 13.5" beam, standard deviation --fluct times the
       envelope level, measured in the annulus 1.2-1.5 R_BE);
     then a zeroed strip of the original width (at least 3 pixels) is made
     again along the new borders; the model's own hires image is not modified;
  2. the observational mask is 1 inside that strip and 0 in it, written to
     +images under the names of both images (.omask.fits and
     .correct.omask.fits; rewritten after hicorrect with the exact headers of
     their images);
     with --hires old, hicorrect <image> -g0=G0 in +images gives
     hi.surface.density.r13p5.correct.fits; with --hires new (default), the
     corrected image is the one that hires made with the corrected temperatures,
     <node>/+hires/+results/hi.surface.density.r13p5.correct.fits (hires complete),
     and the uncorrected one is hi.surface.density.r13p5.fits written by the same
     run (identified by hi.surface.density.r13p5.cfactor.fits, since 8 December
     2026), else hi.surface.density.r13p5.nocorr.fits (hires of 6-7 December),
     else hi.surface.density.r13p5.fits; the corrected image is prepared like the uncorrected one,
     and its added noise and fluctuations are those of the uncorrected image
     multiplied by the ratio R of the two noiseless images (clipped to 1-3), as
     the correction would amplify them;
  3. getsf in <work>/<node>/r<r>/<version>/runs for the versions uncorrected and
     hicorrected, with the configuration written from the template below (one
     image, wavelength code 161, maxsize = the footprint radius of the model,
     the equivalent radius of the nonzero area of its true footprint mask
     nc.surfdens.bsl.r13p5x0.rs3p0as.mask.fits (R_BE if it is missing), at least
     MAXSIZE_MIN); its single-wavelength extraction goes to r<r>/<version>/161;
  4. the catalogs *.ok.cat and *.ok.add.cat of each run are copied to
     <harvest>/<i>_<j>_<k>_r<r>_<version>.<suffix> (default <work>/+harvest),
     and the run folders are deleted with --clean.
<work> is a separate folder with the same structure as the grid,
<work>/cSD_<i>/<jprefix><j>/<k>; nothing is written in the grid itself.
Hole models (density at R_BE below that of the envelope; column 'hole' of
bes_grid_final3.txt) are excluded, and so are models whose image would exceed
--max-side pixels.
Models too faint to be detected are skipped: before the run, by their catalog
peak (--min-peak-noise, --min-ratio); after the images are prepared, by the
signal-to-noise ratio of the core measured in the uncorrected image
(--min-snr; hicorrect sets negative values to zero, so the noise of the
corrected image cannot be measured reliably); such nodes are listed in
<harvest>/skipped_faint.txt.
Nodes already harvested are skipped, so the script can be interrupted and
restarted.

Usage:
    python3 getsf_stamps.py <grid_root> --work <dir> [--harvest <dir>] [--catalog FILE]
            [--nodes all|subset|pilot|FILE] [--nsubset 300] [--rbe-max 150] [--npilot 40]
            [--realizations 1]
            [--max-mb 1.0] [--maxsize auto|80] [--clean] [--dry] [--quiet] [--enter]
            [--shard K/N] [--hires new|old]
Parallel runs: start the same command with --shard 1/N, ..., --shard N/N in N
terminals; they share the work folder and the harvest folder but never a node.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter

PIX = 3.0
BEAM = 13.5
FLUCT_REL = 0.0      # relative std of added background fluctuations (--fluct); none by default
NOISE_SIGMA = 1.1e20
NOISE_CORR_AS = 6.0
G0 = 10
SEED = 4001
IMAGE = 'hi.surface.density.r13p5'

CFG = """#______________________________________________________________________________________________________________________________________
#
# GETSF • Multi-Scale Multi-Wavelength Source & Filament Extraction • Alexander Men’shchikov, DAp IRFU CEA Saclay
#______________________________________________________________________________________________________________________________________
#                    |                                   !
# VALUES             | PARAMETERS                        ! COMMENT  NB: default beams are for Herschel fast (60"/s) parallel mode
#____________________|___________________________________!_____________________________________________________________________________
#                    |                                   !
 besphere 260        | prefix distance ................. ! prefix for naming files (never use ~=.?), distance (pc) to objects
 1                   | nwmax ............{{ nwmax < 100 }} ! maximum number of wavelengths specified in this configuration file
 1 1                 | nwaves nw[i] .................... ! number of waveblengths and their indices to process
 161 13.5 {maxsize} {maxsize} n ora | ................................ ! [-]wave, beam, [+]maxsize("FWHM), skmax, weight, apcorr, [+]aprad(")
 {imgdir} ../161 | ... ! paths to prepared images and to single-wavelength extractions
 {image} | .................... ! name of the observed image  (only used for measurements)
 y n        | sources filaments ............. ! extract sources and/or filaments {{y|n}}
 y 1 1 50   | separate its1 itf1 niter ...... ! separate components and backgrounds; restart iterations, niter
 y 1 1      | flatten itsd1 itfd1 ........... ! flatten background-subtracted components; restart iterations
 y          | complete ...................... ! complete separation and flattening
 y          | combine ....................... ! combine decomposed structures over wavelengths
 y 2        | detect skelsig ................ ! detect structures; minimum detection significance for skeletons
 y 1 1 50 n | measure goodmin itn itx sproima ! measure structures; minimum goodness; iterations numbers; profile sources
 y          | visualize ..................... ! visualize sources
 5          | nsigmacombos (!expert) ........ ! number of sigmas for combining sources in single scales
 2          | nsigmacombof (!expert) ........ ! number of sigmas for combining filaments in single scales
 1          | nwavesdetect .................. ! required minimum number of wavelengths for source detection
 2 y        | savespace delete .............. ! space saving level {{0|1|2}}: clean up more files; auto delete {{?|n|y}}
 0          | verbosity ..................... ! verbosity level {{0|1|2}} for the screen and log file output
#______________________________________________________________________________________________________________________________________
"""


def read_catalog(path):
    hdr, rows = None, []
    for ln in open(path):
        if ln.startswith('#'):
            t = ln[1:].split()
            if t[:4] == ['n', 'i', 'j', 'k']:
                hdr = t
            continue
        if ln.strip():
            rows.append(ln.split())
    c = {n: i for i, n in enumerate(hdr)}
    out = []
    for r in rows:
        out.append(dict(i=int(r[c['i']]), j=int(r[c['j']]), k=int(r[c['k']]),
                        R_BE_as=float(r[c['R_BE_as']]), SD_emb=float(r[c['SD_emb']]),
                        M_BE=float(r[c['M_BE']]) if 'M_BE' in c else np.nan,
                        fwhm=float(r[c['FWHMSDbsl']]), peak=float(r[c['ICSDbsl']])))
    return out


MAXSIZE_MIN = 20.0    # arcsec, about 1.5 beams


MASK = 'nc.surfdens.bsl.r13p5x0.rs3p0as.mask.fits'


def mask_radius(node_dir):
    """Footprint radius (arcsec) of a model: the equivalent radius sqrt(A/pi) of
    the nonzero area A of its true footprint mask (MASK, at 13.5" resolution)."""
    p = os.path.join(node_dir, MASK)
    if not os.path.exists(p):
        return np.nan
    m = fits.getdata(p)
    area = np.count_nonzero(np.isfinite(m) & (m > 0))
    return float(np.sqrt(area / np.pi) * PIX) if area else np.nan


def subset(nodes, nwant):
    """A subset of about nwant nodes spread evenly over the grid: equal shares
    per envelope level (SD_emb), and within each level chosen by farthest-point
    sampling in (log M_BE, log FWHM), so that masses and sizes are covered
    uniformly.  Deterministic."""
    levels = sorted(set(n['i'] for n in nodes))
    size = {lv: sum(n['i'] == lv for n in nodes) for lv in levels}
    share, left, rest = {}, nwant, list(levels)
    while rest:                          # levels with too few nodes give their share to the others
        per = left / len(rest)
        small = [lv for lv in rest if size[lv] <= per]
        if not small:
            for lv in rest:
                share[lv] = int(round(per))
            break
        for lv in small:
            share[lv] = size[lv]; left -= size[lv]; rest.remove(lv)
    out = []
    for lv in levels:
        c = [n for n in nodes if n['i'] == lv]
        per = share[lv]
        if len(c) <= per:
            out += c
            continue
        X = np.array([[np.log10(n['M_BE']), np.log10(n['fwhm'])] for n in c])
        X = (X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1)
        chosen = [int(np.argmin(np.sum(X ** 2, 1)))]        # start at the center
        d = np.sum((X - X[chosen[0]]) ** 2, 1)
        while len(chosen) < per:
            k = int(np.argmax(d))
            chosen.append(k)
            d = np.minimum(d, np.sum((X - X[k]) ** 2, 1))
        out += [c[k] for k in sorted(chosen)]
    return out


def grid_holes(path):
    """Hole flags of the grid nodes from bes_grid_final3.txt (column 'hole': 1 if
    the volume density at R_BE is below that of the envelope)."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    lines = open(path).read().split('\n')
    hdr = lines[0].split()
    ih, ii, ij, ik = hdr.index('hole'), hdr.index('i'), hdr.index('j'), hdr.index('k')
    for l in lines[1:]:
        f = l.split()
        if len(f) > ih:
            out[(int(f[ii]), int(f[ij]), int(f[ik]))] = int(f[ih])
    return out


def scale_free(shape, rng):
    """Gaussian random field with power spectrum k^-3, convolved with the beam, unit std."""
    ny, nx = shape
    ky = np.fft.fftfreq(ny)[:, None]; kx = np.fft.fftfreq(nx)[None, :]
    k = np.hypot(kx, ky); k[0, 0] = np.inf
    amp = k ** -1.5
    f = np.fft.ifft2(amp * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))).real
    f = gaussian_filter(f, BEAM / 2.3548 / PIX)
    f -= f.mean()
    return f / f.std()


def envelope_level(img, r_be_pix):
    """Envelope level of a model image: the median of the finite pixels in the
    annulus 1.2-1.5 R_BE (limited to the image); if that annulus holds fewer than
    20 finite pixels (large models, or blank image margins), the median of the
    finite pixels in the outer 30% of the radius that still has finite pixels;
    failing that, the 20th percentile of all finite pixels.  Returns the level
    and the rule used."""
    ny, nx = img.shape
    y, x = np.mgrid[:ny, :nx]
    r = np.hypot(x - (nx - 1) / 2, y - (ny - 1) / 2)
    fin = np.isfinite(img)
    if not fin.any():
        return np.nan, 'no finite pixels'
    rmax = min(nx, ny) / 2 - 1
    lo = min(1.2 * r_be_pix, 0.7 * rmax)
    hi = min(max(1.5 * r_be_pix, lo + 3), rmax)
    m = (r >= lo) & (r <= hi) & fin
    if m.sum() >= 20:
        return float(np.median(img[m])), 'annulus 1.2-1.5 R_BE'
    rf = r[fin].max()
    m = fin & (r >= 0.7 * rf)
    if m.sum() >= 20:
        return float(np.median(img[m])), 'outer 30% of the finite area'
    return float(np.percentile(img[fin], 20)), '20th percentile'


def pad_to(img, hdr, npix, value):
    """Embed img symmetrically in an npix x npix image (if smaller) filled with
    value, shifting CRPIX1/2 of the header accordingly."""
    ny, nx = img.shape
    py, px = max(0, npix - ny), max(0, npix - nx)
    if not (py or px):
        return img, hdr, 0, 0
    y0, x0 = py // 2, px // 2
    out = np.pad(img, ((y0, py - y0), (x0, px - x0)), mode='constant', constant_values=value)
    hdr = hdr.copy()
    for k, d in (('CRPIX1', x0), ('CRPIX2', y0)):
        if k in hdr:
            hdr[k] = hdr[k] + d
    return out, hdr, y0, x0


def extend_radially(img, hdr, npix):
    """Embed img in an npix x npix image (if smaller), filling the added pixels
    with the azimuthally averaged radial profile of img at their distance from
    the center (rings 1 pixel wide), and beyond the largest radius of img with
    the profile value there; CRPIX1/2 are shifted accordingly.  The extension
    thus continues the envelope of the model smoothly, without a step at the
    edges of the original stamp."""
    ny, nx = img.shape
    py, px = max(0, npix - ny), max(0, npix - nx)
    if not (py or px):
        return img, hdr, 0
    y0, x0 = py // 2, px // 2
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    y, x = np.mgrid[:ny, :nx]
    ri = np.floor(np.hypot(x - cx, y - cy) + 0.5).astype(int)
    fin = np.isfinite(img)
    nr = ri.max() + 1
    s = np.bincount(ri[fin], img[fin], nr); c = np.bincount(ri[fin], minlength=nr)
    prof = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    good = np.isfinite(prof)
    prof = np.interp(np.arange(nr), np.arange(nr)[good], prof[good])
    NY, NX = ny + py, nx + px
    Y, X = np.mgrid[:NY, :NX]
    R = np.hypot(X - (cx + x0), Y - (cy + y0))
    out = np.interp(R, np.arange(nr), prof)
    out[y0:y0 + ny, x0:x0 + nx] = np.where(fin, img, out[y0:y0 + ny, x0:x0 + nx])
    hdr = hdr.copy()
    for k, d in (('CRPIX1', x0), ('CRPIX2', y0)):
        if k in hdr:
            hdr[k] = hdr[k] + d
    return out, hdr, y0


def outer_ring(img):
    """Median of the finite pixels of the outermost 2-pixel frame."""
    m = np.zeros(img.shape, bool)
    m[:2, :] = m[-2:, :] = m[:, :2] = m[:, -2:] = True
    v = img[m & np.isfinite(img)]
    return float(np.median(v)) if v.size else np.nan


def measured_snr(img, fwhm_as, strip=0):
    """Detectability of the core in a prepared image, as getsf will see it:
    the central excess (mean of the 3 x 3 central pixels minus the median of
    the annulus 2-3 FWHM) divided by the noise measured in the image corners,
    outside the inscribed circle and farthest from the core (1.4826 MAD of the
    image minus its 7 x 7 median filter there; the annulus if the corners have
    fewer than 20 pixels).  The noise is thus the actual one of the image,
    including any amplification by hicorrect, and not affected by the core."""
    from scipy.ndimage import median_filter
    ny, nx = img.shape
    cy, cx = (ny - 1) // 2, (nx - 1) // 2
    y, x = np.mgrid[:ny, :nx]
    r = np.hypot(x - cx, y - cy) * PIX
    rmax = (min(nx, ny) / 2 - 1) * PIX
    lo, hi = min(2 * fwhm_as, 0.6 * rmax), min(3 * fwhm_as, rmax)
    ann = (r >= lo) & (r <= hi) & np.isfinite(img)
    if ann.sum() < 20:
        return np.nan, np.nan, np.nan
    a = np.where(np.isfinite(img), img, np.nanmedian(img))
    inside = np.zeros(img.shape, bool)
    inside[strip:ny - strip, strip:nx - strip] = True
    corners = (r > rmax) & np.isfinite(img) & inside
    res = (a - median_filter(a, size=7))[corners if corners.sum() >= 20 else ann]
    sig = 1.4826 * np.median(np.abs(res - np.median(res)))
    exc = float(np.mean(a[cy - 1:cy + 2, cx - 1:cx + 2]) - np.median(a[ann]))
    return exc / sig if sig > 0 else np.nan, exc, sig


def write_fits(path, data, hdr):
    fits.writeto(path, data.astype(np.float32), hdr, overwrite=True)
    with fits.open(path, mode='update') as f:
        f[0].header['BSCALE'] = 1.0
        f[0].header['BZERO'] = 0.0


ANSI = re.compile(r'\x1b\[[0-9;?]*[ -/]*[@-~]|\x1b[()][0-9A-Za-z]|\x1b[%#][0-9A-Za-z@]|\x1b[=>78DEHMc]|\r')


SCREEN = True
ENTER = False         # --enter: press Enter at prompts (getsf has its own timeouts)
IDLE_ENTER = 1.5      # seconds without output after a partial line (a prompt): press Enter
IDLE_FALLBACK = 60.0  # seconds without any output: press Enter once more


def run(cmd, cwd, log):
    """Run cmd in cwd on a pseudo-terminal, so that its stty calls and keyboard
    reads work as in an interactive shell; its prompts time out by themselves,
    and what is typed on the keyboard (Enter) is passed on to it.
    With ENTER (--enter), Enter is pressed whenever it waits at a prompt: after
    IDLE_ENTER seconds without output following an unfinished line, and after
    IDLE_FALLBACK seconds without any output.  The output is
    shown on the screen as it comes (unless --quiet), and appended to log with
    the terminal control sequences of the highlighting removed."""
    import pty
    import select
    with open(log, 'a') as f:
        f.write('\n$ %s   (in %s)\n' % (' '.join(cmd), cwd)); f.flush()
        pid, fd = pty.fork()
        if pid == 0:                                  # child: the pty is its terminal
            try:
                os.chdir(cwd)
                os.execvp(cmd[0], cmd)
            finally:
                os._exit(127)
        os.set_blocking(fd, False)
        partial, last, answered = b'', time.time(), False
        kbd = [sys.stdin] if sys.stdin is not None and sys.stdin.isatty() else []
        while True:
            r, _, _ = select.select([fd] + kbd, [], [], 0.5)
            if kbd and sys.stdin in r:                # keyboard input -> the program
                try:
                    key = os.read(sys.stdin.fileno(), 1024)
                except OSError:
                    key = b''
                if key:
                    try:
                        os.write(fd, key.replace(b'\n', b'\r'))
                    except OSError:
                        pass
                else:
                    kbd = []
                r = [x for x in r if x is not sys.stdin]
            if r:
                try:
                    data = os.read(fd, 65536)
                except (OSError, BlockingIOError):
                    data = b''
                if not data:
                    break
                last = time.time()
                text = data.decode('utf-8', 'replace')
                if SCREEN:
                    sys.stdout.write(text); sys.stdout.flush()
                f.write(ANSI.sub('', text)); f.flush()
                tail = data.rsplit(b'\n', 1)
                partial = tail[-1] if len(tail) > 1 else partial + data
                answered = False
                continue
            idle = time.time() - last
            done, status = os.waitpid(pid, os.WNOHANG)
            if done:
                break
            pending = ANSI.sub('', partial.decode('utf-8', 'replace')).strip()
            if ENTER and ((pending and not answered and idle > IDLE_ENTER) or idle > IDLE_FALLBACK):
                try:
                    os.write(fd, b'\r')
                except (OSError, BlockingIOError):
                    pass
                answered, last = True, time.time()
        try:
            os.close(fd)
        except OSError:
            pass
        try:
            _, status = os.waitpid(pid, 0)
        except ChildProcessError:
            return 0
        return os.waitstatus_to_exitcode(status)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root')
    ap.add_argument('--work', required=True, help='separate folder mirroring the grid structure')
    ap.add_argument('--harvest', default=None, help='default <work>/+harvest')
    ap.add_argument('--catalog', default=None)
    ap.add_argument('--jprefix', default='M_')
    ap.add_argument('--nodes', default='pilot', help="'all', 'subset', 'pilot', or a file of 'i j k' lines")
    ap.add_argument('--npilot', type=int, default=40)
    ap.add_argument('--nsubset', type=int, default=300, help="number of nodes of --nodes subset")
    ap.add_argument('--rbe-max', type=float, default=150.0,
                    help='exclude models with R_BE larger than this (arcsec); such cores are not observed')
    ap.add_argument('--realizations', type=int, default=1)
    ap.add_argument('--max-mb', type=float, default=1.0, help='skip nodes whose hires image is larger')
    ap.add_argument('--maxsize', default='auto',
                    help="getsf maxsize (arcsec), or 'auto' = the footprint radius of the model"
                         " (from its true footprint mask, at least %g)" % MAXSIZE_MIN)
    ap.add_argument('--fluct', type=float, default=FLUCT_REL)
    ap.add_argument('--hires', choices=('new', 'old'), default='new',
                    help="new: the corrected image made by hires itself (hires complete, which also writes the "
                         "uncorrected one); old: hicorrect applied here to the uncorrected image")
    ap.add_argument('--min-peak-noise', type=float, default=5.0,
                    help='skip models whose central surface density ICSDbsl is below this many noise sigmas')
    ap.add_argument('--min-snr', type=float, default=10.0,
                    help='skip a node if the S/N of its core measured in the uncorrected image is lower'
                         ' (0 to disable)')
    ap.add_argument('--grid-table', default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                          '..', 'data', 'grid', 'bes_grid_final3.txt'),
                    help='grid table with the hole flags (hole models are excluded)')
    ap.add_argument('--max-side', type=int, default=10 ** 6,
                    help='exclude models needing images larger than this many pixels across')
    ap.add_argument('--min-ratio', type=float, default=0.2,
                    help='skip models whose ICSDbsl is below this fraction of the envelope SD_emb')
    ap.add_argument('--noise', type=float, default=NOISE_SIGMA)
    ap.add_argument('--clean', action='store_true')
    ap.add_argument('--shard', default=None,
                    help="K/N: process only every N-th selected node starting from the K-th, for N"
                         " parallel runs (each in its own terminal, K = 1..N)")
    ap.add_argument('--dry', action='store_true', help='only list the nodes and image sizes')
    ap.add_argument('--quiet', action='store_true', help='do not show the output of hicorrect and getsf')
    ap.add_argument('--enter', action='store_true', help='press Enter at the prompts of getsf')
    a = ap.parse_args()
    sys.stdout.reconfigure(line_buffering=True)      # immediate output also through a pipe (tee)
    global SCREEN, ENTER
    SCREEN, ENTER = not a.quiet, a.enter
    root = os.path.abspath(a.root)
    work = os.path.abspath(a.work)
    if work == root or work.startswith(root + os.sep):
        raise SystemExit('the work folder must be outside the grid')
    harvest = os.path.abspath(a.harvest or os.path.join(work, '+harvest'))
    os.makedirs(harvest, exist_ok=True)
    shard, nshard = (int(v) for v in a.shard.split('/')) if a.shard else (1, 1)
    if not 1 <= shard <= nshard:
        raise SystemExit('--shard K/N needs 1 <= K <= N')
    log = os.path.join(harvest, 'getsf_stamps%s.log' % ('' if nshard == 1 else '_%dof%d' % (shard, nshard)))
    nodes = read_catalog(a.catalog or os.path.join(root, 'bes_model_grid_final3_catalog'))

    def rel(n):
        return os.path.join('cSD_%02d' % n['i'], '%s%02d' % (a.jprefix, n['j']), '%02d' % n['k'])

    def ndir(n):
        return os.path.join(root, rel(n))

    for n in nodes:
        rf = mask_radius(ndir(n))
        n['rfoot'] = rf
        n['maxsize'] = max(MAXSIZE_MIN, rf if np.isfinite(rf) else n['R_BE_as'])
        p = os.path.join(ndir(n), '+hires', '+results', IMAGE + '.fits')
        if a.hires == 'new':
            # the uncorrected image of hires complete: no suffix when the run wrote the factors (since 8 December 2026),
            # .nocorr for the versions of 6-7 December
            pc = os.path.join(ndir(n), '+hires', '+results', IMAGE + '.cfactor.fits')
            pn = os.path.join(ndir(n), '+hires', '+results', IMAGE + '.nocorr.fits')
            p = pn if (not os.path.exists(pc) and os.path.exists(pn)) else p
        n['img'] = p
        n['mb'] = os.path.getsize(p) / 1e6 if os.path.exists(p) else np.nan
    holes = grid_holes(a.grid_table)
    for n in nodes:
        n['hole'] = holes.get((n['i'], n['j'], n['k']), 0)
        need = int(np.ceil(4.0 * n['maxsize'] * 1.05 / PIX))
        n['side'] = need
    print('%d models with R_BE > %g" excluded (--rbe-max)'
          % (sum(n['R_BE_as'] > a.rbe_max for n in nodes), a.rbe_max))
    nh = sum(n['hole'] for n in nodes)
    print('%d hole models (density at R_BE below that of the envelope) excluded' % nh)
    nb = sum(1 for n in nodes if n['side'] > a.max_side)
    print('%d models needing images larger than %d pixels excluded (--max-side)' % (nb, a.max_side))
    bright = lambda n: (n['peak'] >= a.min_peak_noise * a.noise and n['peak'] >= a.min_ratio * n['SD_emb']
                        and not n['hole'] and n['side'] <= a.max_side and n['R_BE_as'] <= a.rbe_max)
    have = [n for n in nodes if np.isfinite(n['mb']) and n['mb'] <= a.max_mb and bright(n)]
    print('%d nodes bright enough: central surface density ICSDbsl >= %g x noise and >= %g x SD_emb'
          % (sum(bright(n) for n in nodes), a.min_peak_noise, a.min_ratio))
    if a.nodes == 'all':
        sel = have
    elif a.nodes == 'subset':
        sel = subset(have, a.nsubset)
    elif a.nodes == 'pilot':
        rng = np.random.default_rng(SEED)
        # stratified: equal numbers per envelope level, spread in size
        sel = []
        levels = sorted(set(n['i'] for n in have))
        per = max(1, a.npilot // len(levels))
        for lv in levels:
            c = sorted([n for n in have if n['i'] == lv], key=lambda n: n['fwhm'])
            if c:
                idx = np.unique(np.linspace(0, len(c) - 1, per).round().astype(int))
                sel += [c[i] for i in idx]
    else:
        want = set(tuple(int(v) for v in ln.split()[:3]) for ln in open(a.nodes)
                   if ln.strip() and ln[0] != '#')
        sel = [n for n in have if (n['i'], n['j'], n['k']) in want]
    mb = np.array([n['mb'] for n in nodes], float)
    print('%d nodes; %d with a hires image; %d of them bright enough and <= %.1f MB; %d selected'
          % (len(nodes), np.isfinite(mb).sum(), len(have), a.max_mb, len(sel)))
    print('hires image sizes (MB): median %.2f, 90th %.2f, max %.2f'
          % (np.nanmedian(mb), np.nanpercentile(mb, 90), np.nanmax(mb)))
    if a.dry:
        for n in sel:
            print('  %02d %02d %02d  %.2f MB  FWHM %.1f"  R_BE %.1f"  footprint radius %.1f"  maxsize %.0f"'
                  % (n['i'], n['j'], n['k'], n['mb'], n['fwhm'], n['R_BE_as'], n['rfoot'], n['maxsize']))
        return

    sk = os.path.join(harvest, 'skipped_faint.txt')
    skipped = set(' '.join(l.split()[:2]) for l in open(sk)) if os.path.exists(sk) else set()
    if nshard > 1:                       # every K-th node, so that parallel runs never share one
        sel = sel[shard - 1::nshard]
        print('shard %d of %d: %d nodes; log %s' % (shard, nshard, len(sel), log))
    for c, n in enumerate(sel, 1):
        tag = '%02d_%02d_%02d' % (n['i'], n['j'], n['k'])
        for r in range(1, a.realizations + 1):
            done = os.path.join(harvest, '%s_r%d_hicorrected.ok.cat' % (tag, r))
            if os.path.exists(done) or ('%s r%d' % (tag, r)) in skipped:
                continue
            t0 = time.time()
            print('[%d/%d] %s r%d started %s (hires image %.2f MB); progress in %s'
                  % (c, len(sel), tag, r, time.strftime('%H:%M:%S'), n['mb'], log))
            rdir = os.path.join(work, rel(n), 'r%d' % r)
            idir = os.path.join(rdir, '+images')
            os.makedirs(idir, exist_ok=True)
            om = os.path.join(os.path.dirname(n['img']), IMAGE + '.omask.fits')
            if not os.path.exists(om):
                print('  %s r%d: no observational mask %s; skipped' % (tag, r, om), flush=True)
                continue
            img, hdr = fits.getdata(n['img'], header=True)
            img = img.astype(float)
            if a.hires == 'new':
                pc = os.path.join(os.path.dirname(n['img']), IMAGE + '.correct.fits')
                if not os.path.exists(pc):
                    print('  %s r%d: no corrected hires image %s (run hires complete); skipped' % (tag, r, pc),
                          flush=True)
                    continue
                imc, hdc = fits.getdata(pc, header=True)
                imc = imc.astype(float)
                for k in ('CREATOR', 'HIG0', 'HIG0SRC', 'HIG0P16', 'HIG0P84'):
                    hdc.remove(k, ignore_missing=True)      # a copy with noise added, not a hicorrect product
            mk0 = fits.getdata(om).astype(float)
            # hires zeroes strips of a few pixels along the image borders (and the
            # mask there): they are treated as missing, refilled by the radial
            # extension below, and recreated with the same width at the new borders
            bad = ~np.isfinite(img) | (img == 0) | ~(mk0 > 0)
            strip = 0
            while strip < min(img.shape) // 2 and bad[strip, :].all() and bad[-1 - strip, :].all() \
                    and bad[:, strip].all() and bad[:, -1 - strip].all():
                strip += 1
            strip = max(strip, 3)
            img[bad] = np.nan
            if a.hires == 'new':
                imc[bad] = np.nan
            level, rule = envelope_level(img, n['R_BE_as'] / PIX)
            if not np.isfinite(level) or level <= 0:
                fin = img[np.isfinite(img)]
                print('  %s: envelope level %s from the %s (image %dx%d, values min %.3g median %.3g'
                      ' max %.3g); SD_emb = %.3g of the catalog used instead'
                      % (tag, level, rule, img.shape[1], img.shape[0], fin.min(), np.median(fin),
                         fin.max(), n['SD_emb']), flush=True)
                level, rule = n['SD_emb'], 'catalog SD_emb'
            if rule not in ('annulus 1.2-1.5 R_BE', 'catalog SD_emb'):
                print('  %s: envelope level from the %s (image %dx%d, R_BE %.1f pixels, %d NaN)'
                      % (tag, rule, img.shape[1], img.shape[0], n['R_BE_as'] / PIX,
                         (~np.isfinite(img)).sum()), flush=True)
            # the image must cover the largest scales of getsf (4 maxsize): smaller
            # stamps are first extended with their own radial profile, and the
            # fluctuations and noise are then added over the whole image
            ms = n['maxsize'] if a.maxsize == 'auto' else float(a.maxsize)
            need = int(np.ceil(4.0 * ms * 1.05 / PIX))
            need += (need - img.shape[0]) % 2                # keep the center on a pixel
            need = max(need, img.shape[0])
            img, hdr, y0 = extend_radially(img, hdr, need)
            if a.hires == 'new':
                imc, hdc, _ = extend_radially(imc, hdc, need)
                ratio = np.where(np.isfinite(imc) & np.isfinite(img) & (img > 0), imc / np.where(img > 0, img, 1.0),
                                 1.0)
                ratio = np.clip(np.nan_to_num(ratio, nan=1.0), 1.0, 3.0)
                if y0:
                    hdc['PADDED'] = (y0, 'pixels added on each side (radial profile)')
            if y0:
                hdr['PADDED'] = (y0, 'pixels added on each side (radial profile)')
            # random numbers fixed by the node and realization, the same in any shard or order
            rng = np.random.default_rng([SEED, n['i'], n['j'], n['k'], r])
            fl = a.fluct * level * scale_free(img.shape, rng) if a.fluct > 0 else 0.0
            nz = gaussian_filter(rng.standard_normal(img.shape), NOISE_CORR_AS / 2.3548 / PIX)
            nz *= a.noise / nz.std()
            hdr['FLUCTREL'] = (a.fluct, 'relative std of added fluctuations')
            hdr['ENVLEVEL'] = (level, 'envelope level (cm^-2)')
            hdr['NOISE'] = (a.noise, 'pixel std of added noise (cm^-2)')
            out = img + fl + nz
            mk = np.ones(out.shape)
            for arr in (out, mk):
                arr[:strip, :] = 0; arr[-strip:, :] = 0; arr[:, :strip] = 0; arr[:, -strip:] = 0
            hdr['STRIP'] = (strip, 'zeroed border strip (pixels), as made by hires')
            write_fits(os.path.join(idir, IMAGE + '.fits'), out, hdr)
            # the observational mask of the model image, under the names getsf
            # expects for the uncorrected and the corrected image
            for nm in (IMAGE + '.omask.fits', IMAGE + '.correct.omask.fits'):
                write_fits(os.path.join(idir, nm), mk, hdr)
            if a.hires == 'new':
                for k in ('FLUCTREL', 'ENVLEVEL', 'NOISE', 'STRIP'):
                    hdc[k] = hdr[k]
                hdc['NOISEAMP'] = ('ratio', 'added noise times corrected/uncorrected')
                outc = imc + (fl + nz) * ratio
                outc[mk == 0] = 0.0
                write_fits(os.path.join(idir, IMAGE + '.correct.fits'), outc, hdc)
                write_fits(os.path.join(idir, IMAGE + '.correct.omask.fits'), mk, hdc)
            elif run(['hicorrect', IMAGE + '.fits', '-g0=%g' % G0], idir, log) != 0 or \
                    not os.path.exists(os.path.join(idir, IMAGE + '.correct.fits')):
                print('  %s r%d: hicorrect failed, see %s' % (tag, r, log)); continue
            # getsf compares the header cards of an image and its mask literally,
            # and hicorrect writes CRPIX# in another format (1.6000000000000E+02,
            # not 160.0): each mask is rewritten with the unmodified header of its image
            for img_nm in (IMAGE, IMAGE + '.correct'):
                ih = fits.getheader(os.path.join(idir, img_nm + '.fits'))
                for k in ('BSCALE', 'BZERO'):
                    ih.remove(k, ignore_missing=True)
                fits.writeto(os.path.join(idir, img_nm + '.omask.fits'), mk.astype(np.float32), ih,
                             overwrite=True)
                with fits.open(os.path.join(idir, img_nm + '.omask.fits'), mode='update') as f:
                    f[0].header['BSCALE'] = 1.0
                    f[0].header['BZERO'] = 0.0
            # skip the node if the core is not clearly above the noise of the
            # uncorrected image; the S/N of the corrected image is only reported,
            # because hicorrect sets negative values (noise at the low-Sigma
            # borders) to zero, which makes the noise measured there too low
            snr = {}
            for ver, name in (('uncorrected', IMAGE), ('hicorrected', IMAGE + '.correct')):
                snr[ver] = measured_snr(fits.getdata(os.path.join(idir, name + '.fits')).astype(float),
                                        n['fwhm'], strip + 1)
            low = snr['uncorrected'][0]
            msg = ', '.join('%s %.1f (excess %.3g, noise %.3g)' % (k, *v) for k, v in snr.items())
            if a.min_snr > 0 and not (low >= a.min_snr):
                print('  %s r%d: measured S/N %s below %g; skipped' % (tag, r, msg, a.min_snr), flush=True)
                open(os.path.join(harvest, 'skipped_faint.txt'), 'a').write('%s r%d %s\n' % (tag, r, msg))
                if a.clean:
                    shutil.rmtree(rdir, ignore_errors=True)
                continue
            print('    measured S/N: %s' % msg)
            for ver, name in (('uncorrected', IMAGE), ('hicorrected', IMAGE + '.correct')):
                wdir = os.path.join(rdir, ver, 'runs')       # '../161' is then rdir/<ver>/161
                os.makedirs(wdir, exist_ok=True)
                open(os.path.join(wdir, '+getsf.cfg'), 'w').write(
                    CFG.format(maxsize='%.0f' % ms, imgdir=idir, image=name))
                print('    getsf %s ...' % ver)
                run(['getsf'], wdir, log)
                cats = glob.glob(os.path.join(wdir, '**', '+catalogs', '*.s.sources.ok*.cat'), recursive=True)
                for cp in cats:
                    suf = 'ok.add.cat' if cp.endswith('.ok.add.cat') else 'ok.cat'
                    shutil.copy(cp, os.path.join(harvest, '%s_r%d_%s.%s' % (tag, r, ver, suf)))
                if not cats:
                    print('  %s r%d %s: no catalog, see %s' % (tag, r, ver, log))
            if a.clean:
                shutil.rmtree(rdir, ignore_errors=True)
            print('[%d/%d] %s r%d done in %.1f min' % (c, len(sel), tag, r, (time.time() - t0) / 60), flush=True)


if __name__ == '__main__':
    main()
