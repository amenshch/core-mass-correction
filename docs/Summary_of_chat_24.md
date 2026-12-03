# Summary of chat 24 (2026-11-26 to 2026-12-03)

Return to the mass correction method after the hires correction paper (hires2_correction.tex), in a new clean repository, with three research threads: masses, core sizes (deconvolution), and backgrounds under cores.

## 1. Setup

- Repository: `amenshch/core-mass-correction` (public), laptop clone `/Users/amenshch/Astronomy/+GITHUB/core-mass-correction`.
  Layout: `method/` (pipeline, `paths.py`), `grid/`, `inject/`, `tests/`, `data/{grid,clouds,injections,results,subfield}`, `latex/`, `docs/`.
- Delivery: Claude commits locally and sends `git format-patch` files; the user applies them with `git am` and pushes.
  The user's shell aliases `cp`, `mv`, `rm` interactively, so scripts use `\cp`, `\mv`, `\rm`.
- Pipeline: `method/mass_correction_pipeline_7.py`; `C_M`, `M_CORR` = four observables (Sigma, zeta, phi, theta); `C_M_3D`, `M_CORR_3D` = three observables.
  Fix of 2026-12-03: the 13.5" surface density band is identified by its units and a smallest measured width below 25" (was 16"; noiseless runs failed).
- Grids (`docs/grid_versions.md`): 260908 = final3 grid with corrected opacity (kappa_0 = 10), 260910 = subdivision grid; the tables in `data/grid/` are from these.
  The opacity fix raised the SED masses by 7.6%; four-observable leave-one-out results are unchanged (median 1.009, scatter 1.13).
  Seven-cloud medians of C_M (four observables, 260908): 1.11-1.21.
  All grid-dependent numbers of the method paper (rt_mass_correction.tex) still need regenerating.
- hires now runs hicorrect at every resolution (`hires +hires.cfg complete -g0=<G0>`); outputs `hi.surface.density.r13p5.correct.fits`, G0 in the keywords HIG0, HIG0SRC.

## 2. Injection tests

| Run | Field | Noise (pixel std, MJy/sr, 70/160/250/350/500 um) | Notes |
|---|---|---|---|
| 261128_hires_s2030 | Aquila sub-field | real | 485 cores; only 19% detected (faint relative to the dense structured background, crowding) |
| 261129_simsky_s3001 | simulated region (cloud + 7 filaments) | 8.5/4.7/1.0/0.31/0.11 (too strong) | 300 cores, seed 3001 |
| 261130_simsky_s3001_a | same | 70/160/250 only (estimator bug) | discard |
| 261130_simsky_s3001_a2 | same | 6.1/2.4/0.91/0.44/0.28, correlated over native map pixels | realistic noise |
| 261130_simsky_s3001_b | same | none | uncorrected extraction still to come |

- Simulated region: `261007_simsky6_RT_enh_cirrdepth=2` of the hires paper, 1793 x 1793 pixels of 3", G0 = 10, true surface density without cores `data/injections/261129_simsky/simsky6.w40.surfdens.r13p5.fits`.
- Injection: `inject/inject_simsky.py` places grid-260908 `bsl` stamps where SD_emb matches the true local background within 2^0.5, peak ratios 0.5-3 (log-uniform), at least 90" apart, M_BE 0.1-40 Msun.
- Analysis: `tests/analyse_simsky.py` (detection, selection, masses), `tests/results_injection/`.

### Results (hicorrected, cores with a corrected mass; scatter = 10^std(log ratio))

| Mass / M_BE | a2 median | a2 scatter | b (noiseless) median | b scatter |
|---|---|---|---|---|
| surface density (FXT_ALT03) | 0.93 | 1.78 | 0.94 | 1.86 |
| SED, SPIRE only | 0.72 | 1.85 | 0.74 | 1.87 |
| SED, four bands (reported) | 0.73 | 1.92 | 0.74 | 2.02 |
| corrected, four observables | 0.82 | 1.94 | 0.84 | 2.05 |

- Detection 95% (a2) and 99% (b); background and size measured well (medians 0.96-1.02).
- Uncorrected versus hicorrected (a2, 220 cores in both): the surface density mass rises from 0.64 to 0.93 (closer to the truth for 95% of the cores); SED-based masses do not change, because C_M barely depends on Sigma (1.144 versus 1.137).
- The scatter of about 2 is set by the extraction, not by the noise (noiseless run b gives the same); the SED masses are about 25% low because the 350-500 um fluxes are low and the temperatures slightly high.
- Faint cores (peak ratio 0.5-1) are the weak point (four-observable scatter 2.2-2.6).

## 3. Thread A: masses

- Proposal (not yet decided): base the mass correction on hicorrected surface density masses (FXT_ALT03) instead of SED masses.
- Model-to-getsf mismatch: for the same nodes, getsf in the injections measures phi x1.23, zeta x1.36 and width x1.28 relative to the grid recovery tables (true Sigma convolved, interpolated background); the C_M calibration and the size inversion are therefore biased.
- Remedy in progress: `grid/getsf_stamps.py` extracts every grid model with getsf in its own stamp, single image (the model's hires Sigma at 13.5", wavelength code 161), uncorrected and hicorrected (hicorrect -g0=10).
  - Work folder `+SIMULATIONS_IMAGES/261202_RT_BES_radmc3d_getsf/` mirroring the grid; catalogs in `+harvest/`.
  - Stamps extended with their own radial profile to 4.2 maxsize; maxsize = equivalent radius of the true footprint mask `nc.surfdens.bsl.r13p5x0.rs3p0as.mask.fits` (at least 20"); observational mask copied and extended.
  - Noise only (1.1e20 cm^-2 per pixel, correlated over 6"); `--fluct` adds background fluctuations.
  - Faint nodes skipped: catalog peak ICSDbsl (13.5" convolved) >= 5 noise and >= 0.2 SD_emb, then the S/N measured in both prepared images (noise in the image corners) >= 10 (`skipped_faint.txt`).
  - getsf runs on a pseudo-terminal (stty and prompts work; keyboard Enter is passed through; no automatic Enter); screen output kept, log stripped of escape codes.
  - Pilot of about 36 nodes running on the laptop; Feynman unavailable.
- Pending: harvest the pilot, build getsf-consistent recovery tables, recalibrate C_M (and decide SED versus surface density masses), regenerate the paper numbers.

## 4. Thread B: core sizes (deconvolution)

- Earlier work: chat 14 grid inversion (true size = volume density half-maximum width h, axis FWHM_pc of `bes_grid_final3.txt`); Men'shchikov 2023 (Gaussian deconvolution fails); Men'shchikov & Zhang 2026 (filaments: circular problem, h versus H).
- `tests/size_deconv_v7.py` (pipeline 7, 260908): grid leave-one-out reproduces chat 14 (grid inversion 0.980, 0.049 dex; Gaussian 0.755, 0.151 dex; R_BE inversion 1.013, 0.116 dex), and the inversion stays better in the least resolved bin.
  On the simulated-region injections it does not transfer (h overestimated by 1.11-1.20, R_BE by 1.85), because of the model-to-getsf mismatch above; the plain measured width is best there (0.98-1.03) for these resolved cores.
- True sizes harvested (`grid/harvest_true_sizes.py`, `data/grid/true_sizes_{final3,subdivision}.txt`) from the unconvolved `nc.surfdens.bsl.rs3p0as.fits`: H/h median 0.97 (0.82-1.02); 530 models have H < 6" (unresolved by the 3" pixels).
- Pending: recalibrate on the getsf stamp extractions; injection with compact cores (true widths 5-20"); multi-resolution sizes (hires 8.4-36.3"; hicorrect not yet run on the grid's hires images).

## 5. Thread C: backgrounds under cores

- `tests/background_curvature.py`: in the simulated cloud the true background is nearly planar across the footprints (inside/edge 0.96-1.03); its shape changes masses by less than 20% for 3% of the cores.
  The error of the background getsf subtracts is larger (|dG| > 20% of M_BE for 28-38%); removing it reduces the surface density mass scatter from 1.79 to 1.54 (a2).
- `tests/background_kriging.py`: ring median (outside the footprint, other sources masked) gives mass scatter 1.60 (a2) and 1.62 (b) against 1.79 and 1.86 for getsf and 1.53 and 1.59 for the true background; its background is biased low by about 5%.
  Plane, quadratic, and kriging fits are worse (the fluctuations inside a footprint are not predictable from the ring).
- Possible getsf improvement and paper; pending: variants of the ring estimator, calibration of its bias, and a real-cloud test (Aquila injections with the non-injected extraction as reference).

## 6. Gotchas

- Astropy drops BSCALE = 1, BZERO = 0 when writing float images; hires and getsf need them (scripts add them back).
- Resampled SPIRE images have no pixel-to-pixel noise: noise estimators need filters matched to the correlation length.
- getsf needs `<image>.omask.fits` for every image, images at least 4 maxsize across, and reads its confirmations from the terminal.
- The recovery tables tabulate each node at a series of trial truncation radii; their phi w/2 is not the model footprint.
