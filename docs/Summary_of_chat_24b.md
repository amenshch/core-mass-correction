# Summary of chat 24a (2026-12-04 to 2026-12-11)

Improved hires: the correction is applied inside hires at its coarse fits, implemented in Bash hires, Fortran/Python hicorrect, and getsf utilities, then described in the hicorrect paper (`latex/hicorrect/hires_correction.tex`) and the getsf guide (`latex/hires_guide/getsf.guide.tex`).
Goal of the user: hires in agreement with the RT models; no hurry to submit.

## 1. Conventions (repository and delivery)

- Repository `amenshch/core-mass-correction`, laptop clone `/Users/amenshch/Astronomy/+GITHUB/core-mass-correction`.
- Claude builds patches on fresh branches from `origin/main` (`git switch -c syncNN origin/main`; `git reset --hard` is denied), numbered with `git format-patch --start-number N`; the user applies them with `git am ~/Downloads/<name>.patch` and pushes. The last patch is 0068; the next is 0069.
- `git am` whitespace warnings are harmless. "does not match index" means local uncommitted edits: `git stash`, apply, `git stash pop`.
- Scripts use `\cp`, `\mv`, `\rm` (the user's shell aliases them).
- No free parameters for users: thresholds are tested and fixed in the code.
- Noise estimation belongs to hires (getsf utilities), not to hicorrect.
- Final numbers in the paper are green (`\add`); provisional ones magenta (`\draftnote`). Each number block has a `%%%%% NUMBERS (date)` provenance comment.
- The user runs validate_calib3.py from the repository copy (`hicorrect/validate_calib3.py`) and pushes its outputs (validate3_finRTlaw_new.txt, .nodes.txt, .footprint.txt) to `latex/hicorrect/`.
- The user edits small things himself (e.g. fig_aquila; renaming the guide placeholders RRR -> OOO for output resolutions and OOO -> FFF for the three fit resolutions, to match O of the paper).

## 2. Method (improved hires): FINAL after patch 0065 (user, 11 December)

- At each coarse level j (fits 160-250, 160-350, 160-500 um at 18.2, 24.9, 36.3"), D = I/(kappa eta mu m_H B(T_j)) is multiplied by F_j before the convolution: Delta = f D - G*(f D).
- Temperature filtering (0054-0056): T = T_filtered + w dT_avg, dT_avg = (T_fit - T_filtered) averaged within 0.75 beam, w = clip((|dT_avg|/sigma - 3)/3, 0, 1), sigma = 1.4826 MAD of dT_avg over the fainter half of the base image; noiseless images keep unfiltered temperatures.
- Blending of the terms (0059, 0060): Delta = Delta_base + w (Delta_fine - Delta_base), w = clip((|dsig|/sigma - 3)/3, 0, 1), dsig = Delta_unc averaged within 0.75 beam of its level; sigma = 1.4826 MAD over the fainter half of the pixel-scale residual Delta_unc - dsig. Noiseless: not blended (0046).
- Fainter half (0061): median and mask only inside the observational mask.
- Ratio filter (0062): ratio corrected/uncorrected clipped at 1, then median 3x3.
- Term floor (0065): each differential term >= -0.75 max(accumulated image of coarser levels, 0), computed as max(term + 0.75 A, 0) - 0.75 A, for corrected and uncorrected images, in all variants. Fixes negative surface densities next to very bright peaks (W3W4W5 at (208,197): -1.5e21 -> about +3e20; also present without correction). Changes no pixel of noiseless models. User confirmed it works.
- Corrected temperatures at the longest waveband, B_500(T_C) = B_500(T_U)/F (0049); verified on Aquila to 7e-5 K.
- Rejected: local noise map for the terms (0058, reverted); noise in intensity units. imgstat `noise <npts>` (0057) kept but unused.
- Field-size tests: cutout 625 vs 975 field, 1660x1660, full Aquila map (4700x8300): differences up to about 6%.
- Python test tools: /tmp/hx/tfilt.py, /tmp/hx/sim_setup.py (scoring of the 87 simulated cores). Gotchas: crops for Python tests must have odd sizes; do not overwrite the global `c` in the test namespace.

## 3. Paper (hires_correction.tex): numbers FINAL (patches 0064, 0067, 0068), 21 pages

- Table 1 (filaments), impr. columns: crest 0.95, 0.85, 0.84, 0.84, 0.81, 0.83, 0.89; Lambda 1.01, 0.97, 0.94, 0.94, 0.93, 0.93, 0.95; H 54, 59, 56, 57, 59, 53, 89; alpha 0.89, 0.86, 0.84, 0.86, 0.88, 1.01, 0.76.
- Table 2, Improved row: 0.99 (0.91-1.03), 1.00 (0.71-1.15), -0.11, 0.02. Sect. 5.1: same total as F_13.5 D_13.5, mass higher by 2%, center 11% instead of 13%, ring weaker by about 40%.
- Simulated region (Sect. 4.5, Conclusions): 26 barely resolved cores, width 1.03 (vs 1.25 with F_13.5 afterwards), masses 0.53 -> 0.61.
- Aquila (Sect. 6): median factor 1.70, 98% within 1.20-2.31, total x1.89 (1.63 at G0 = 10), pixel counts x1.8/5.2/8.9, T_C median 12.2 K (9.4-18.6; minimum 8.0 K), T_U median 15.0 K. Appendix D.2: noise 0.9% vs 0.8% (green), plus two sentences on the term floor.
- Guide (patches 0063, 0066): Sect. 4.5 describes the three noise steps and the term floor; 32 pages.

## 4. Pending

- The user remakes fig_aquila (temperature colorbar lower limit; T_C minimum is 8.0 K).
- Final read-through of the paper; submission when the user decides.
