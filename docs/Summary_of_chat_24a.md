# Summary of chat 24a (2026-12-04 to 2026-12-18)

Improved hires: the correction is applied inside hires at its coarse fits, implemented in Bash hires, Fortran/Python hicorrect, and getsf utilities, then described in the hicorrect paper (`latex/hicorrect/hires_correction.tex`) and the getsf guide (`latex/hires_guide/getsf.guide.tex`).
Goal of the user: hires in agreement with the RT models; no hurry to submit.
Later work on the paper continued in other chats (many "hicorrect paper" commits after 0070); this summary covers only this chat.

## 1. Conventions (repository and delivery)

- Repository `amenshch/core-mass-correction`, laptop clone `/Users/amenshch/Astronomy/+GITHUB/core-mass-correction`.
- Claude builds patches on fresh branches from `origin/main` (`git switch -c syncNN origin/main`; `git reset --hard` is denied), numbered with `git format-patch --start-number N`; the user applies them with `git am ~/Downloads/<name>.patch` and pushes. The last patch of this chat is 0070 (applied as b04dd0a); the next is 0071.
- `git am` whitespace warnings are harmless. "does not match index" means local uncommitted edits: `git stash`, apply, `git stash pop`.
- Scripts use `\cp`, `\mv`, `\rm` (the user's shell aliases them).
- No free parameters for users: thresholds are tested and fixed in the code.
- Noise estimation belongs to hires (getsf utilities), not to hicorrect.
- Final numbers in the paper are green (`\add`); provisional ones magenta (`\draftnote`). Each number block has a `%%%%% NUMBERS (date)` provenance comment.
- The user runs validate_calib3.py from the repository copy (`hicorrect/validate_calib3.py`) and pushes its four outputs (validate3_finRTlaw_new.txt, .nodes.txt, .footprint.txt, .skipped.txt if any) to `latex/hicorrect/`. No images are needed for that.
- The user makes figures himself (fig_aquila, fig_simsky6) and small edits (guide placeholders: OOO for output resolutions, FFF for the three fit resolutions, matching O of the paper).
- Runs of the simulated region and of the grid must be given `-g0=10` (once forgotten: hires estimated G0 = 2.8-3.9 and the factors were too small).

## 2. Method (improved hires): FINAL after patch 0070

- At each coarse level j (fits 160-250, 160-350, 160-500 um at 18.2, 24.9, 36.3"), D = I/(kappa eta mu m_H B(T_j)) is multiplied by F_j before the convolution: Delta = f D - G*(f D).
- Temperature filtering (0054-0056): T = T_filtered + w dT_avg, dT_avg = (T_fit - T_filtered) averaged within 0.75 beam, w = clip((|dT_avg|/sigma - 3)/3, 0, 1), sigma = 1.4826 MAD of dT_avg over the fainter half of the base image; noiseless images keep unfiltered temperatures.
- Clip of the blended temperature (0070, 12 December): T is kept between the fitted and the filtered value of each pixel (operate l and g). Cause: in Cygnus X, 31 pixels of a peak with a saturation-corrected 250 um image had no 160-250 um solution (T at the fitfluxes bound of 2000 K, ratio I160/I250 above the beta = 2 limit of 5.96); the filter spread them over one beam and the averaged dT overshot, giving -10 to 3 K in a ring (fitted 25-34 K) and surface densities of 1e30 cm^-2 at 18.2 and 13.5". A Python reconstruction reproduced the hires temperatures exactly. On Aquila: all Sect. 6 numbers unchanged; 0.5% of corrected pixels changed >1%, maximum factor 3.20 -> 3.04. Noiseless models (grid, simulated region) unaffected. The 31 peak pixels keep T = 2000 K (too low Sigma at the peak); only a repaired 250 um map fixes that.
- Blending of the terms (0059, 0060): Delta = Delta_base + w (Delta_fine - Delta_base), w = clip((|dsig|/sigma - 3)/3, 0, 1), dsig = Delta_unc averaged within 0.75 beam of its level; sigma = 1.4826 MAD over the fainter half of the pixel-scale residual Delta_unc - dsig. Noiseless: not blended (0046).
- Fainter half (0061): median and mask only inside the observational mask.
- Ratio filter (0062): ratio corrected/uncorrected clipped at 1, then median 3x3.
- Term floor (0065): each differential term >= -0.75 max(accumulated image of coarser levels, 0), for corrected and uncorrected images, in all variants. Fixes negative surface densities next to very bright peaks (W3W4W5). Changes no pixel of noiseless models.
- Corrected temperatures at the longest waveband, B_500(T_C) = B_500(T_U)/F (0049); verified on Aquila to 7e-5 K.
- Field estimate in hires: made at 36.3" with the table TTAB of model temperatures at 13.5". TTAB holds the hires temperature images of the models (harvest_calib3.py reads hi.temperature.r13p5.fits), i.e. the same quantity as a cloud's hi.temperature.r13p5 (Claude's claim that it was a 160-500 um fit at 13.5" was wrong). Estimating from the 13.5" temperatures was rejected (second pass needed; difference about 13%). In another chat a 36.3" table TTAB36 was prepared (harvest_calib3.py --coarse, make_g0_table.py r36p3, chosen by the BEAM keyword); its values come from the user's harvest of data/grid_G0 runs.
- Rejected: local noise map for the terms (0058, reverted); noise in intensity units. imgstat `noise <npts>` (0057) kept but unused.
- Python test tools: /tmp/hx/tfilt.py, /tmp/hx/sim_setup.py (scoring of the 87 simulated cores). Gotchas: crops for Python tests must have odd sizes; do not overwrite the global `c` in the test namespace.

## 3. Simulated region: the crater sky is used (decided 11 December)

- make_simsky6.py (inject/, pushed): CRATER = True removes the cloud material displaced by each filament (mid-plane layers, fraction chord/depth of 2 pc; remaining layers keep slab temperatures). 261007_simsky6_RT_enh_cirrdepth=2 is the crater sky; _nocrater keeps the whole cloud (volume counted twice) and has 1.39x denser background away from cores, 1.31x total. The two skies have different random core positions (truth tables simsky6.w40.cores.cores.txt in each folder). The user's remark about crater-like core backgrounds concerns inject_cores_simsky.py (not in repo), not this flag.
- Crater sky, original hires (complete-nosmooth -g0=10) x F_13.5, whole image: total 0.663 -> 0.918; improved hires 0.918. Nocrater with the same script and current hicorrect.py: 0.67 -> 0.98 (reproduces the October numbers). The crater sky is under-corrected by 5-10% at all Sigma (hollowed cloud, warmer outer layers).
- inject/simsky_numbers.py (pushed; arguments: hicorrect dir, sky dir, cloud dir, cores table) gives for the crater sky: masked median 0.900, sums 0.906; outer crests -13 to -19%, outer flanks -4 to -13%, wings -8 to -15%; central flanks -11% to +5%.
- Barely resolved cores (26, crater sky) against the original hires x F_13.5: width 1.03 vs 1.24, peak 0.53 vs 0.44, mass 0.61 vs 0.60 (the earlier mass gain 0.53 -> 0.61 came from a baseline with filtered temperatures). complete-nosmooth corrected (no noise suppression): 0.99, 0.63, 0.68.
- Field estimate of the whole crater region at 13.5": 3.2 (1.2 and 4.8); hires at 36.3": 2.8 (nocrater: 3.9 vs 4.3).

## 4. Paper (hires_correction.tex): state after patches 0064-0069

- Table 1 (filaments), impr. columns: crest 0.95, 0.85, 0.84, 0.84, 0.81, 0.83, 0.89; Lambda 1.01, 0.97, 0.94, 0.94, 0.93, 0.93, 0.95; H 54, 59, 56, 57, 59, 53, 89; alpha 0.89, 0.86, 0.84, 0.86, 0.88, 1.01, 0.76.
- Table 2, Improved row (0068): 0.99 (0.91-1.03), 1.00 (0.71-1.15), -0.11, 0.02. Sect. 5.1: same total as F_13.5 D_13.5, mass higher by 2%, centers 11% instead of 13%, ring weaker by about 40% (0.090 -> 0.056). That grid run mixed hires versions; the user restarted it with the final hires (-g0=10 to be checked); the row is to be updated from the new file. The other rows and fig_grid_validation/fig_footprint keep the November validate3_finRTlaw.txt (original hires); the new file's uncorrected rows have filtered temperatures (mass 0.602 vs 0.629). Optional: add the improved hires curve to fig_grid_validation from the new file. complete-nosmooth on the grid is not needed (optional subset check of the baseline).
- Patch 0069: Sect. 5.3, abstract and Conclusions on the crater sky (0.66 -> 0.92; shortfall explained by the cloud hollowed by the filaments, with the nocrater values 0.98 and +16% given for comparison); accuracy table dense flanks -0.11 to 0.05; Sect. 2 clause on removed cloud material; Sect. 4.5 core sentence against the original hires (widths 1.03 vs 1.24, peaks 0.44 -> 0.53, masses 0.61 and 0.60 underestimated); Appendix C.3 field estimate 3.2 (1.2, 4.8), "factor 2-3", and a sentence on the 36.3" estimate (2.8 instead of 3.2), to be replaced by "with the model temperatures of the same fit" once TTAB36 is in use. The paper reached 22 pages (an appendix figure spilled over).
- Aquila (Sect. 6, unchanged after 0070): median factor 1.70, 98% within 1.20-2.31, total x1.89 (1.63 at G0 = 10), pixel counts x1.8/5.2/8.9, T_C median 12.2 K (9.4-18.6; minimum 8.0 K). Appendix D.2: noise 0.9% vs 0.8%, two sentences on the term floor.
- Guide (patches 0063, 0066): Sect. 4.5 describes the three noise steps and the term floor; 32 pages. The clip of 0070 is not yet described in the guide or Appendix D.

## 5. Pending

- Table 2 Improved row and Sect. 5.1 from the rerun of the subdivision grid with the final hires.
- Appendix C.3 sentence after TTAB36 is filled and checked (simulated region should rise from 2.8 toward 3.2; Aquila near 33).
- Cygnus X: rerun with 0070 and check the ring; repair of the saturation-corrected 250 um peak is the user's decision.
- Possibly one clause on the 0070 clip in Appendix D and the guide.
- Page length (22 pages) and final read-through; submission when the user decides.
