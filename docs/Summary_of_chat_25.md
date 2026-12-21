# Summary of chat 25 (2026-12-08 to 2026-12-18)

Polishing of the hicorrect paper (`latex/hicorrect/hires_correction.tex`, single author A. Men'shchikov), the field-estimate code of
hicorrect and hires, new validation of the corrected temperatures, and new test scripts. The repository is read-only for Claude in
this chat: Claude fetched it (`git fetch --depth 1 origin; git reset -q --hard FETCH_HEAD`), edited copies, and sent whole files with
SendUserFile; the user pushed. The last state of the paper is the user's push 8ce4724 plus the edits listed in Sect. 6.

## 1. Conventions confirmed in this chat

- Style: no sentence starts with a symbol or a lowercase tool name ("The utility *hicorrect*");
  no one-sentence paragraphs; line width is not tracked (the user reflows lines himself); "surface density", never "column density"; US English; single spaces between sentences.
- Naming: the improved method is called simply *hires*, defined once in Sect. 4.4 ("The improved \emph{hires}, called simply
  \emph{hires} below"); "original *hires*" appears only where the two are compared. The abstract says "an improved version of the
  \emph{hires} method". Early mentions (Sect. 2) say "the improved \emph{hires} (Sect.~\ref{sec:apply}), in the same way as from
  observed images" (the improved hires has not yet been applied to published observations).
- Subscripts: resolution first, then C, then waveband: $\Dim_{n{\rm C}\lambda}$, $\Dim_{13.5{\rm C}}$; $n = 1, 2, 3$ is defined
  where $O_n$ first appears. $T_{\rm F}$ is the fitted temperature of one line of sight, $\mathcal{T}$ the image; there is no
  $\mathcal{T}_{\rm F}$.
- Precision: second-digit chasing is not worth reruns; numbers must only agree with their source files.
- Every new number block gets a `%%%%% NUMBERS (date)` comment with its source and unrounded values.

## 2. Code: field estimate of hicorrect and hires

- hicorrect.for / hicorrect.py: two tables of model temperatures, TTAB (13.5") and TTAB36 (36.3"), harvested from the field grid
  (data/grid_G0, `harvest_calib3.py --coarse`, `make_g0_table.py`). The table is chosen by the BEAM of the input image: linear
  interpolation in the beam between 13.5 and 36.3"; the nearer table with a warning outside that range; TTAB36 with a warning
  without BEAM. In the diffuse bins the two tables differ by at most 0.2 K (the harvest cell).
- Keyword HIG0SRC, comment "how the radiation field was obtained", values without parentheses: 'estimated at 36.3 arcsec',
  'estimated with 36.3" table', 'given with -g0=', 'default'. The printed line adds the parentheses.
- Too-warm warnings: above 16% of the pixels used, "the field at the 84th percentile is a lower limit"; above 50%, "the estimate
  is a lower limit"; the summary reports the fractions of pixels used and of all binned pixels.
- hires (bash): modfits writes BEAM to the fitted surface density and temperature images; HIG0SRC is read back with readhead; the
  log reads "HICORRECT: radiation field G0 = ... (<source>, used at all resolutions)"; the modfits lines that stripped the comments
  of HIG0/HIG0SRC in the final images were removed (operate copies these keywords with their comments).

## 3. Table C.1 (radiation fields of 9 clouds), recomputed

From `hicorrect thin.+hires.r500.cfg.02.surfden thin.+hires.r500.cfg.02.tempers -bands=160,250,350,500 -errors=0.2,0.1,0.1,0.1
-verb2` (the 36.3" fit of the improved hires). G_0 at the 16th, 50th, 84th percentiles and % too warm of all binned pixels:
Taurus <0.98 (0.0); California 4.1/5.7/7.2 (0.1); Perseus 3.3/5.2/6.7 (0.1); Scorpius 6.9/9.2/10 (0.0); Orion A 6.6/10/28 (2.0);
Ophiuchus 15/31/54 (0.7); Aquila 26/33/40 (0.4); W3W4W5 55/64/75 (1.2); Cygnus X 210/260/330 (24.1). Caption "from the fits of
\emph{hires} at 36.3"; footnote (b) counts the pixels of all bins above 10^21 cm^-2; Sect. 3.4 "G_0 ~ 260"; Sect. 6 Aquila
percentiles 26 and 40 (G_0 = 33 unchanged); Appendix C.3 says the temperatures are compared at the same resolution, interpolated
between 13.5 and 36.3" otherwise.

## 4. New tests and their results

- Embedded filaments (test models in uniform envelopes, cylembsd = 2.80-4.25e21 cm^-2, envelope empty inside R_out; not the
  filaments adjusted for the simulated region), script `check_embedded_cylinder.py` (relation of Eq. 5 not refitted; checked
  against the isolated cylinders: +0.15, +0.86, -0.16%): mass-weighted departures of the filaments from the relation -3.4 to
  -4.9% (sd3e21 -4.85, sd1e22 -3.59, sd3e22 -3.40, sd5e22 -3.54, sd1e23 -4.56, p=2 -3.70, H=80 -3.65); envelopes about -1%; the
  axis of the densest one is 6.6 K, below T_min. The largest departures lie near Sigma_A ~ Sigma_star. Envelope geometry
  confirmed from the user's images (2.97e21 on the axis and 5.12e21 at R_out). Including them in the fit would lower the relation
  by about 1% in T at 2e21-5e22 (a few % in f); not done. Reported in Appendix A.3 with a NUMBERS comment; the old sentence "The
  fit used isolated cylinders, because..." was deleted from Sect. 3.1.
- Corrected temperatures T_C against the mass-weighted model temperatures <T> = int n T dz / int n dz:
  - Diffuse cloud (data/simsky/261005_RT_cirrus3d_12, unenhanced): T - <T> +1.07 K, T_C - <T> +0.47 K (medians); Sigma_C/Sigma
    0.940 (reproduces cirrus3d.corr_rt.fits, 0.939).
  - Enhanced cloud (data/simsky/261008_RT_cirrus3d_12_enh_8e10, 12" cells, no beam): T - <T> grows 0.8 -> 2.2 K with Sigma;
    T_C - <T> 0.5-0.8 K, of which 0.1-0.2 K remains with the true Sigma (convexity of B_nu) and 0.3-0.6 K comes from the remaining
    underestimate of Sigma_C (0.89 overall).
  - Cores (1815 nodes of the subdivision grid, `harvest_tcheck.py`, output data/grid/tcheck_subdiv.txt; geometry check against
    nc.surfdens.r13p5x0 1.005): footprint T +1.50, T_C +0.29, hires +0.30 K; center T +2.45, T_C +0.66, hires +0.53 K; footprint
    excess of T grows 0.3 -> 2.4 K with central Sigma.
  - Filaments (7 isolated, `tcheck_filaments.py`, check against mc.surfdens.fits 0.999-1.000): crest T +2.67, T_C +0.83, hires
    +0.72 K; profile T +1.83, T_C +0.47, hires +0.49 K (medians).
  All are in the paper (Sects. 5.1, 5.2, 5.3, Conclusions) with NUMBERS comments; Sect. 5 opens "in which the true surface
  densities and dust temperatures are known".
- CDS tables: regenerated with the current hicorrect.py, byte-identical to latex/hicorrect/table1-3.dat; the ReadMe references
  (Figs. 4, 5, C.1; Eqs. 4, 5, 9) are still correct. make_cds_tables.py now imports hicorrect (not hicorrect2) and the ReadMe says
  that hicorrect computes the factors for other sets of wavebands. Only the three tables go to the CDS.

## 5. Scripts written in this chat (sent to the user)

- `check_embedded_cylinder.py` (hicorrect/ or latex/hicorrect/): departure of a cylinder model from Eq. 5, with the envelope of
  +radmc3d.inp in Sigma_A; option -envinside (envelope also inside R_out; not the case in these models), -law=, -nrad=, -out=.
- `harvest_tcheck.py` (hicorrect/, next to harvest_calib3.py): per node, projects mc.denstemps.tab onto the pixels of the true
  13.5" image, convolves, and compares T, T_C (Eq. 10) and hires' corrected T with <T>; tested on a synthetic node.
- `tcheck_filaments.py` (latex/hicorrect/, needs check_embedded_cylinder.py there): the same for data/filaments/*_isolated.
- `make_hires2_figures12.py`: new functions fig_cube3d_half and fig_cube_slices (merged Fig. A.1), legend of Fig. 1 with line
  samples (layer solid, sphere dashed, shortest path dotted, lowercase labels, legend at the bottom of the panel), Fig. B.1 axis
  label "Cosine of angle to normal cos i" (suggested).

## 6. Paper: main edits of this chat (beyond the numbers above)

- Sect. 4.4 retitled "Correction of surface densities and dust temperatures"; Eq. (10) now holds both corrections:
  D_C = F D and T_C = T_0 / ln[1 + F (exp(T_0/T) - 1)], T_0 = h_P c/(lambda_R k_B) = 28.78 K at 500 um, with the derivation
  ("For an optically thin medium, this requires B(T_C) = B(T)/F (Eqs. 6-8)") and "T_C preserves the resolution of D"; F is defined
  in the sentence before the equation. Flowchart box: "Compute the corrected surface densities and dust temperatures D_C and T_C,
  Eq. (10)". Abstract: "...and also gives the dust temperatures consistent with the corrected surface densities"; Conclusions: the
  Aquila medians 12.2 K instead of 15.0 K and the measured accuracy of T_C on the models.
- Abstract: "9 radiation fields", "largely removes the broadening of structures that the original method produced", "(to 0.99 in
  the images corrected within hires)", errors of the method relative to the model truth (~20%, ~25%) and realistic uncertainties
  (~30%, ~50%).
- Wording: "layer" kept only for the plane-parallel model (outer part/outer regions/central material elsewhere); "center-to-edge
  (volume) density ratio"; gray cross section "serves only to define Sigma_A"; Sect. 3.1 parameters explained by the knee of the
  relation (T(Sigma_star) = 12.3 K, power law only well above Sigma_star); requirements of the method shortened; Padoan et al.
  (2023, MNRAS 522, 3548, doi 10.1093/mnras/stad1213) cited for projection effects.
- Space (appendices now 8 pages, paper 21 pages): Table F.1 single-column (group headings, model counts and sections in footnotes);
  Appendix F text shortened from ~1130 to ~830 words; Figs. A.1 and A.2 merged into one full-width Fig. A.1; captions of Figs. B.1,
  B.2, C.1, F.1 compressed. Moving Table F.1 to the CDS was rejected (results, not data).

## 7. Continuation (18-22 December): accuracy of T_C, field estimate, appendices

### 7.1 Accuracy of the corrected temperatures explained
- T_C - <T> = intrinsic + propagated + residual. Intrinsic: T_B - <T>, where B(T_B) = <B_500(T)> (mass-weighted Planck function;
  convexity of B). Propagated: from the remaining error eps = Sigma_C/Sigma - 1, B(T_P) = <B>/(1 + eps); linear form
  dT_C ~ -eps T_C (1 - e^-x)/x, x = T_0/T_C (3.3, 4.5, 6.7 K per unit eps at 10, 12, 15 K; underestimates by ~15% at |eps| = 0.2).
  Residual: T_C - T_P.
- Filaments (7 isolated, medians crest/profile): eps -0.19/-0.06, measured +0.83/+0.47, intrinsic +0.22/+0.17, propagated
  +0.59/+0.22, residual -0.01/+0.10 K. Cores (1815, harvest_tcheck.py extended with 14 columns -> data/grid/tcheck_subdiv2.txt,
  center/footprint): eps -0.16/-0.02, measured +0.66/+0.29, intrinsic +0.23/+0.15, propagated +0.58/+0.06, residual -0.20/0.00 K;
  correlation of predicted and measured 0.99. Residual tail at centers of the least resolved cores (no 13.5" information at 500 um).
- Paper: the temperature results of Sects. 5.1-5.3 moved into two paragraphs of Sect. 5.4, now titled "Remaining errors in D_C and
  T_C" (macros \Tim and \Timc defined); <T> notation, "overestimate", values by place (footprints/profiles, centers/crests).

### 7.2 Field estimate in clouds rich in filaments (Appendix C.2)
- The user pushed hi.temperature.r13p5.fits of the cloud-only and the no-crater skies. The no-crater sky has the same cloud: where
  structures add <2% at 500 um the fitted T are identical; 78% of the diffuse pixels contain outer parts of filaments and cores
  (shielded by the cloud from both sides), colder by 0.1-2 K (median -0.37 K where they add 10-30%). This lowers G0 from 8.8 to
  4.3 (no crater) and 3.2 (crater sky). Excluding pixels near structures does not recover 8.8 (the clean pixels are the outskirts,
  G0 = 2.8). The factor relative to the true G0 = 10 is ~3 (used in Appendices C.2 and F, replacing 2-3 and 3-4).
- A NUMBERS comment for this test (no-crater vs cloud-only temperatures, 2026-12-21) is still missing in the paper.

### 7.3 Other checks and edits of the appendices
- hires script (hicorrect/hires) checked: temperature filtering over O_n, dT averaged within 0.75 O_n; term blending for every
  differential term of waveband lambda derived with T_n (n = 1, 2), averaging radius 0.75 O_lambda (the term's own beam, not O_n);
  |mean(Delta_U)| is averaged first, then the absolute value; sigma = 1.4826 MAD of the residual Delta_U - mean(Delta_U).
  Appendix D.2 ("Noise suppression in the finer-resolution fits") rewritten as steps (1)-(3), equation inline, test paragraph
  deleted. "Finer fits" -> "finer-resolution fits" throughout (defined with 18.2 and 24.9" in Sect. 4.4).
- Maximum of the adopted factors: 160-250 um at 2.5e22, 160-350 um at 5.7e22, 160-500 um at 3.8e22 cm^-2 (text corrected).
- Fig. D.1 (make_hires2_figures12.py, fig_hiresfits): waveband legend added to the right panel; model dots only for bins of
  >= 2000 pixels (the calibration used >= 200 with sqrt(n) weights). A dotted line at 2.5e22 was tried and removed.
- Appendix E.1: the "four models" numbers were untraceable; replaced by medians over the 2086 main-grid nodes from
  hicorrect/harvest_grid.py (data/grid/harvest_grid.txt): two-temperature fit 0.98, single fit 0.66, rms residual ~5%, ratio ~7;
  pattern + - - + in 98% of nodes. In 159 nodes (8%) a second component improves chi^2 by > 9 (the script's docstring says zero).
  harvest_grid.py fits with uniform relative weights (FIT_ERR = 0.20), fig_mixing with the calibration weights.
- Appendix C.1 "Calculation and tests of the field factor g": Sect. 4.4 defines g, C.1 calculates and tests it; "field" ->
  "field strength"; leave-one-out test simplified (8% vs 4%); analytic g paragraph deleted; G0 = 10 refit lies within 0.3 K of
  Eq. (5) below 1e22 and 0.7 K above; refitted constants at the CDS "may be useful in other applications".
- Many wording edits (Appendices A-F, captions), Sigma_emb kept (Sigma_E would clash with rho_E), uniform bodies justified in
  Sect. 4.1 (no additional parameters; weak dependence, Sect. 4.2).
- Personal sketches sent (not for the paper): two_components_geometry.png, sphere_path_derivation.png (derivation of p(z, psi)).
- Final push 71e79b5: 21 pages, no undefined references or overfull boxes; the aa class warns of ~403 words in the abstract
  (user: shorten only if A&A asks).

## 8. Pending

- NUMBERS comment for the field-estimate test of Appendix C.2 (7.2).
- Optional consistency: "grid of radiation fields" remains in Sect. 2 (definition) and the Fig. C.1 caption.
- Submission when the user decides.
