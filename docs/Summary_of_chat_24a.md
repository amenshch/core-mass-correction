# Summary of chat 25 (2026-12-04 to 2026-12-09)

Improved hires: the correction is applied inside hires at its coarse fits, implemented in Bash hires, Fortran/Python hicorrect, and getsf utilities, then described in the hicorrect paper (`latex/hicorrect/hires_correction.tex`) and the getsf guide (`latex/hires_guide/getsf.guide.tex`).
Goal of the user: hires in agreement with the RT models; no hurry to submit.

## 1. Conventions (repository and delivery)

- Repository `amenshch/core-mass-correction`, laptop clone `/Users/amenshch/Astronomy/+GITHUB/core-mass-correction`.
- Claude builds patches on fresh branches from `origin/main` (`git switch -c syncNN origin/main`; `git reset --hard` is denied), numbered with `git format-patch --start-number N`; the user applies them with `git am ~/Downloads/<name>.patch` and pushes.
- `git am` whitespace warnings (lines of five spaces in Fortran data blocks) are harmless; `--whitespace=fix` is optional.
- Scripts use `\cp`, `\mv`, `\rm` (the user's shell aliases them).
- No free parameters for users: thresholds are tested and fixed in the code.
- Noise estimation belongs to hires (getsf utilities), not to hicorrect.
- Final numbers in the paper are green (`\add`); provisional ones magenta (`\draftnote`). Each number block has a `%%%%% NUMBERS (date)` provenance comment.
- The user runs validate_calib3.py from the repository copy (`hicorrect/validate_calib3.py`), not the old `+CLAUDE_PROJECTS/.../+HIRES` copy.

## 2. Method (improved hires)

- At each coarse level j (fits 160-250, 160-350, 160-500 um at 18.2, 24.9, 36.3"), D = I/(kappa eta mu m_H B(T_j)) is multiplied by F_j before the convolution: Delta = f D - G*(f D). Factor smoothing broadens compact cores (rejected).
- Blending of the terms (option 3): Delta = Delta_base + w (Delta_fine - Delta_base), w = clip((|Delta_unc|/sigma - 3)/3, 0, 1), fixed a = 3, b = 6; sigma = 1.4826 MAD of Delta_unc over the fainter half of the base image. If the MAD is zero (noiseless models), the term is not blended (patch 0046).
- Ratio filter: corrected = nocorr x median3x3(correct/nocorr) (`imgstat median 1`).
- Corrected temperatures: at the longest fitted waveband, B_500(T_C) = B_500(T_U)/F, as hicorrect (patch 0049).
- Temperature filtering (patches 0054, 0055, 0056; FINAL, user confirmed Aquila "looks perfect"): T = T_filtered + w dT_avg, dT_avg = (T_fit - T_filtered) averaged within a radius of 0.75 beam (imgstat mean, raddif), w = clip((|dT_avg|/sigma - 3)/3, 0, 1), sigma = 1.4826 MAD of dT_avg over the fainter half of the base image; noiseless images keep unfiltered temperatures. Python tests (/tmp/hx/tfilt.py, tfilt_grid.py): Aquila spike groups (1-2 px) vs old factor >10%: blend 98, 0.5 beam 17, 0.75 beam 4, 1 beam 1; noisy simulated region barely resolved cores peak/mass: full 0.44/0.53, 0.5 beam 0.55/0.61, 0.75 beam 0.51/0.59; Aquila corrected noise 1.16-1.17%. Grid (noiseless) gains unaffected by the radius: analytic models compact mass 0.47 -> 0.63.

## 3. Field factor and dense calibration of the finer fits (patch 0040)

- `grid/harvest_gfield.py`, `hicorrect/make_gfield.py`, `data/gfield/gfield_G0=*.npz`.
- 160-250 analytic relation overcorrected by up to 30-36% at G0 = 10 (uniform bodies give lower Sigma_F than the models at 160-250 um; the cause in the models is not tested).
- Dense part (160-350, 160-250): half-cosine blend to the grid curve between 10^21.7 and 10^22, grid curve above, held non-decreasing.

## 4. hires outputs and keywords

- One run gives `hi.surface.density.r*.correct.fits`, uncorrected `hi.surface.density.r*.fits`, `hi.surface.density.r*.cfactor.fits`, temperatures and `~` images for both. HI* keywords kept through modfits, operate, imgstat.
- validate_calib3.py writes `<output>.skipped.txt` (patch 0052).

## 5. Paper (hires_correction.tex), state on 9 December

- 21 pages; main text plus references end on p12; appendices about half a page over (accepted). Appendix D "Correction within the improved hires"; F.3 "Other sources of uncertainty" (paragraph titles commented out by the user; labels kept).
- Current numbers are from the improved hires before 0054 (to be replaced): Table 2 impr. columns; simulated region 26 barely resolved cores width 1.04 (vs 1.29), masses 0.47 -> 0.56; Aquila median factor 1.70, 98% 1.20-2.31, total x1.89 (1.63 at G0 = 10), pixel counts x1.8/5.2/9.2, T_C median 12.2 K (9.4-18.6), noise 0.9% vs 0.8%; Table 1 improved row 0.98 (0.90-1.02), 0.95 (0.68-1.10), -0.13, 0.01.

## 6. Pending (user rerunning hires with 0056 on 9 December)

- When pushed: subdivision grid validate3_finRTlaw_new.txt (+ .nodes, .footprint, .skipped), filament images, simulated region (correct, uncorrected, r13p5 cfactor), Aquila (correct, uncorrected, cfactor, temperatures, G0 = 10 run).
- Then update Table 1, Table 2, Sect. 4.5, Sect. 5.1, Sect. 6, Appendix D (describe the temperature blending with the 0.75-beam averaging), the getsf guide Sect. 4.5 (step 1 of the noise suppression), and fig_aquila (tlo about 9 K).
