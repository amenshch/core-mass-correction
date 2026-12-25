# Summary of chat 26 (2026-12-22 to 2026-12-25)

Referee-style evaluation and final polishing of `latex/hicorrect/hires_correction.tex` (repository core-mass-correction, started from
commit 4e47d42). STATE on 25 December, push 24a15b2: all findings are closed, and the wording of the main text and of all appendices
has been polished sentence by sentence with the user. 20 pages (12 + 8), no warnings, Appendix A begins on page 13. The user edits
the tex file himself and pushes; Claude proposes wording and verifies the pushes.

## Checks made (scripts were temporary, in Claude's workspace)

- Independent calculation of Sect. 4.1 reproduces the paper: maximum f = 1.856 at Sigma_F = 4.0e22, f = 1.44 at 3e23, the uniform-sphere
  column of Table B.1, and the T_min errors (+30/+49% and -13/-21%).
- True filament widths and slopes after convolution to 13.5" are confirmed: H = 48, 47, 85"; alpha = 0.89, 1.06, 0.79.

## Findings

1. Core masses, subdivision grid (validate3_finRTlaw_new.txt.nodes/.footprint), median M/M_true: H_13.5 < 27" (924 models) 0.50
   uncorrected, 0.80 with F_13.5, 0.85 hires; H_13.5 >= 27" (826 models) 0.74, 1.05, 1.07. The headline 0.95/0.99 averages them.
2. Simulated region (crater sky), total Sigma/true: 0.66 uncorrected, 0.92 with the true G0 = 10, 0.82 with the estimated G0 = 3.2,
   0.81 with 2.8. The paper does not say that G0 = 10 was supplied, not estimated.
3. Leftovers of the no-crater sky: Conclusions ("over-corrected where it is dense, by at most 10%") and the last sentence of
   Appendix B.3 disagree with Sect. 5.3 (central flanks -11 to +5%).
4. RESOLVED (push 3d88a46): Sect. 4.5 now gives 0.98-0.99 (total) and 0.91-0.98 (mass) for 8.4-36.3" from the user's new
   validate_resolutions.py (data/grid/validate_resolutions.txt); Claude recomputed the medians from the per-node file and they agree.
   Sect. 5.3 crests 13-19%; the final hires and Fig. 8 give 14-20%.
5. RESOLVED: the main body had 13 pages with references (limit 12).
   RESOLVED: Figs. 7 and 8 corrected by the user (titles F_13.5 D_13.5, beta = 2). The user wants the points discussed one by one,
   and no more numbers added to the paper unless they matter to a reader.
   Finding 1 RESOLVED: one sentence in Sect. 5.4 (0.80 against 1.05) and one without numbers in the Conclusions.
   Sect. 5.3 now uses the improved hires throughout, as Fig. 8 does: crests 14-20%, central flanks -11 to +6% (also Table F.1);
   totals 0.66 -> 0.92 and the cloud alone (0.893; 0.941 at 1e21, 0.861 at 1e22) unchanged. File sent to the user on 22 December,
   based on his push de78914.
   Findings 2 and 3 RESOLVED (push 5cda935 plus the file sent after it): the Conclusions, Sect. 5.3, Appendix B.3 and Table F.1 (-0.13
   to 0.06) agree. The flanks in the outer parts are underestimated about as much as the cloud alone (~11%), not because of the
   superposition (the B.3 model gives -4 to +3% at mid-depth for cloud surface densities of 2-5e21). Central flanks: at most +6%
   because the filaments are shielded as at the middle depth. Sect. 5.3 now says that the true G0 = 10 was used, and gives 0.82 for
   the estimated G0 ~ 3; source: new script inject/simsky_field_test.py (0.6626, 0.9168, 0.8224, 0.8144).
   Sect. 3.2 (embedded filaments 3-5% colder), Sect. 2 (opacities extrapolated as lambda^-0.87 at 0.1-1 um, isotropic scattering, as
   in Men'shchikov 2016), the abstract (now below 300 words) and the length (12 + 8 pages, push 8f6229b) are RESOLVED. The last main
   page is full: any addition needs an equal cut. Sent after that push: hires_correction.tex (quotation marks in Table C.1) and
   hires_correction.bib (Pilbratt "L1", Dullemond ascl:1202.015); 20 pages, no warnings. All findings of the review are then closed.
   Before submission: the user decides whether A&A's AI statement (18 June 2026) requires a disclosure.
6. Other small items: \add{} in Sect. 5.3 (removed by the user), straight quotes in Table C.1, p = 2 instead of beta = 2 in Figs. 7 and 8, label D_13.5C in
   Fig. 8, "up to 36%" and "up to 2.4 K" only in the Conclusions, Pilbratt "L1+", Dullemond without ascl:1202.015.

## Polishing, 22-25 December (all in push 24a15b2)

Corrections of content, not only of wording:

- Core center values in Table 1 and Table F.1: medians over the pixels within 6" (not 3"), then over the 1815 models.
- Appendix A.1, radial grid (from data/grid/profiles_final3.txt.gz and grid/radmc3d/userdef_module.f90; the user confirms the same
  settings for all grids: 50 zones, 15 in the envelope, transition at 1.3 radii). The RELATIVE widths dr/r of the inner 35 shells,
  which reach 1.3 radii of the core (27-33 of them inside the core), decrease outward by a factor of 7-23; those of the outer 15
  increase and return to the same value at the outer edge. The old text (absolute widths, factor 18) was wrong.
- Appendix A.1, rejected shells: the median is over the 5 consecutive shells centered on the tested one (fit_attenuation_law.py).
- Appendix D.2: the weight w depends on the absolute value of the averaged term, 3 to 6 sigma; the noise is estimated in the half of
  the observed area with the lower surface densities (script hires).
- Conclusions: the uncertainties of 30 and 50% include the Herschel calibration, not that of the method on the diffuse cloud.
- Appendix B.1: the statement on the sphere as a limiting shape corrected (an oblate spheroid lies between the sphere and the layer).
- Appendix F.2: the masses are underestimated by subtracting the rim-brightened background, typically by factors of up to ~2
  (Men'shchikov 2016, Appendix B).
- Fig. B.2: the upper edge of the range is the most tenuous cloud, the lower edge the denser clouds with the sphere near their
  surface; the steps come from the condition Sigma > 1.6 Sigma_L in the script. superposition_test.py is now in the repository.
- Figures: Fig. 8 shows D_13.5 itself on a logarithmic scale; the legend of Fig. C.1 says "models excluded".

Terms and symbols settled:

- "core" is the Bonnor-Ebert sphere, "model" is the core with its envelope; "attenuating column" (not "shielding column"); "default"
  (not "standard") set or factor; "structure" (not "body"); "rim-brightened" background.
- "computed/determined/derived" (not "measured" or "built") for quantities from models; dex for grid spacings and bin widths, factors
  for errors and differences.
- Symbols once defined (Sigma, Sigma_F, T_F, M, H_13.5) instead of words. No added numbers unless they matter to the reader.
- "for" the simulated region (a case to which a value applies), "in" it (where something is), "on" only with testing or calibrating.

Open before submission: only the user's decision on A&A's AI statement (see above).
