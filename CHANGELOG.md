# Changelog

## v3.7.2 — 2026-12-23
- Section 18 (`run_structural_robustness`): every unit of the 120 acyclic graphs is also classified by the criterion for exact recovery (Corollary 4: the unit and all of its ancestors other than the source carry total incoming weight above kappa_c). 373 units meet it, the same 373 that the local rules predict to recover, and all are within 1e-6 of 1 at t = 3e5. All 183 units left unclassified by the local rules have a subcritical ancestor and therefore do not converge to 1; this includes the seven within 1e-6 of 1 at the endpoint.
- Three self-checks added (237 in all). New keys in the JSON output: all_supercritical, all_supercritical_near_one, undecided_with_subcritical_ancestor.
- Source data, tolerances and earlier check outcomes are unchanged from v3.7.1. The native and journal figures have been checked against the same full run. Fig. S2c labels the fit up to and including 5% excess. Four regression-test labels identify their comparison values as references.
- Added an optional Matplotlib layout script (`render_journal.py`) for the layout used in the manuscript. `figures/` now holds the seven figures in that layout (EPS and RGB PNG, 600 dpi) and replaces the earlier files in the main script's own layout, which `--print-figures` regenerates. The underlying plotting data are unchanged.
- Added two scripts that are separate from the 237 self-checks: `verify_additional_results.py` (dose regression with exclusions, graph ancestry, two near-critical intermittent schedules) and `check_finite_input.py` (36 finite-input cases for Corollary 5, LSODA against Radau). The main script is unchanged by their addition.
- The manuscript is retitled "How recovery starts and spreads in bistable chains: implications for electroconvulsive therapy in catatonia". The script header, README, CITATION.cff and the About sheet of source_data/Supplementary_Data_1.xlsx carry the new title; the data sheets are unchanged.

## v3.7.1 — 2026-12-23
- Section 18 now calls draw_weights with recognised family names. In v3.7.0 all four abbreviations fell through to the unrestricted random matrix. The new allocation uses 30 graphs per family and coupling form in the full run and checks the matrix structure. Unknown names now fail explicitly.
- Replaced the initial-value comparison with successive sampled differences in Sections 1 and 18. Updated Fig. 1b, Fig. S3d and the FigS3d source sheet. Print PNG output uses 300 dpi and TIFF uses lossless compression.
- Clarification of the v3.7.0 DAG results below. Of 183 units left unclassified by the local rules, 117 had both recovered and bounded predecessors directly. The seven endpoints above 1 minus 1e-6 were all outside those 117. This is a numerical tolerance, not exact recovery.
- Corrected unused entries from Bot et al. (2026), Table 1 Kritzinger 2001 remission 0% and Table 2 Thamizh C2 dose 10 mg. No effect on the reported analyses. Updated manuscript title.

## v3.7.0 — 2026-12-23
- Added section 18 (`run_structural_robustness`): structural robustness (Proposition 10). Four bistable laws are used: the cubic, x(1-x)(x-a)(1+3x), x(1-x)(x-a)/(a+x^2) and max{-x, min(x-a, 1-x)}. For each: the critical coupling as the maximum over [0, a] of -f(x)/(1-x), closed form against a grid maximum at a1 and a0 (0.005625, 0.006948, 0.03619, 0.08108 and 0.0900, 0.1797, 0.1325, 0.4286); a stage behind a recovered predecessor at 24 couplings from 0.5 to 1.5 times its critical value; chains of 2, 4, 8 and 16 stages with every coupling supercritical and with one subcritical stage; the additive drive outside the class; the ceiling under a threshold falling from a0 to a1; and the passage time through the fold (exponent -0.50 at a smooth maximum, logarithmic with slope 2/(1 - kappa_c^2) at the corner of the piecewise-linear law).
- Added to the same section: 120 directed acyclic graphs of 5 to 12 units (373 units predicted to recover and 402 predicted to stay down, all as predicted; 183 units with supercritical total weight and predecessors of both kinds are not decided by the criterion, and 7 of them recovered), and 240 graphs of 3 to 30 units with a law and a threshold drawn for each unit, half with linear and half with saturating differences (none reached the smallest threshold; the running maximum did not rise).
- Added Supplementary Fig. S3 (`figS3`) and source-data sheets FigS3a, FigS3a_kappa_c, FigS3b, FigS3c and FigS3d. FigS3 added to figures/ and the five sheets to source_data/Supplementary_Data_1.xlsx; the other figure files and sheets are those of v3.6.0.
- 234 self-checks (69 added). No earlier computation, source-data value, tolerance or check outcome changes.

## v3.6.0 — 2026-12-22
- Corrected: `branch_closed_form` and the first stage of `branch_exact` evaluate the low root as 2 kappa s / (a + sqrt(a^2 - 4 kappa s)). The direct difference cancelled at small coupling; at kappa = 1e-6 the departure of r3 from the exact profile is +0.00133%, not -1.64%. Fig. 2a (inset) and sheet Fig2a are regenerated. Values printed in the text are unchanged.
- Corrected: the self-check "largest rise of running max" compared min(rise, 0) with 0 and could not fail; it now compares the rise. The rise is 1.1e-16.
- Corrected: `run_staircase` locates crossings by root finding. The grid search returned 0 for the third stage in the JSON output and 0.66 for the second (now 1 and 0.65).
- Added section 17 (`run_v36_additions`): recovery depth against pulse amplitude from collapsed and non-collapsed starts (Table 2, prediction 1); field bound, admissible eta and crossing times of Lemma 1 (eta below 0.235 at kappa = 0.20); the condition x1^2 < kappa_1 of Proposition 9(iii)(a); full system against fixed threshold at kappa = 0.085; confined regime to 5e10 time units; fifteen stage-wise completions for five coupling vectors; root boundary at three couplings; additive drives from the collapsed corner; the regression without Tibrewal 2010 or Narayanaswamy 2012. Three arrest vectors with a coupling within 0.001 of the boundary added to `run_unequal`.
- Figure labels: Fig. 2a inset, Fig. S2a formula, Fig. 2b annotation, Fig. 4b and S1b legends moved off the data; ordinate of Fig. S2c names the negative local slope. Fig. 1 and Fig. 3 are unchanged.
- Statement numbers follow the manuscript: Propositions 7 to 10 of earlier versions are now 6 to 9 and Remark 2 is Remark 1. Entries below keep the earlier numbers.
- 165 self-checks (45 added).

## v3.5.2 — 2026-12-21
- Fig. 1a: the evidence Q is drawn as the fifth element of the loop, a box below the four tanks. An arrow from all four tanks carries the evidence accumulation (rate proportional to r0 r1 r2 r3, as in equation (2)), and a feedback arrow from the box lowers the threshold line. Q is not drawn as a fifth tank because it has its own law and is not fed through a coupling. Fig1 regenerated in figures/; the other figures are unchanged.
- No computation, source-data value, tolerance or check outcome changes (120 self-checks).

## v3.5.1 — 2026-12-21
- Fig. 1a, label of the lowest line: "evidence Q gradually lowers the threshold" replaces "evidence Q lowers it while all four are full". By equation (2) the evidence accrues whenever the root is above the threshold and the product of the capacities is positive, faster at higher levels; it does not wait for every capacity to be full. Fig1 regenerated in figures/; the other figures are unchanged.
- Fig. 1a, note under the left scene: "above it, its own pump fills it" replaces "above it, it fills itself", so that the picture carries the bistable law (a plain tank would only level).
- No computation, source-data value, tolerance or check outcome changes (120 self-checks).

## v3.5.0 — 2026-12-21
- Fig. 1a redrawn. The model is shown as tanks and pipes in the two configurations the theorems address: nothing recovered (every capacity below the threshold; pipes only level the water, so only the input to the root starts a recovery) and a recovery that has stalled (the root restored, the next stage below even the lowest threshold until the coupling into it rises). The evidence coordinate appears as what lowers the threshold. Panels b, c and d are unchanged in content and source data and are laid out in one row.
- EPS output (--print-figures): partially transparent colours are replaced by the opaque colour they show on white, because EPS has no transparency and such artists were written solid (the confidence band of Fig. 3a and the shaded intervals of Fig. 4a hid what lay on them). PNG and TIFF are unaffected.
- figures/ regenerated at the native width (--width-mm 243.84), at which no labels collide.
- The manuscript is retitled "Where electroconvulsive therapy acts in catatonia: two sites of action deduced from a model of ordered recovery" (formerly "Catatonia recovery separates two intervention axes that constrain electroconvulsive therapy"). The script header, README, CITATION.cff and the About sheet of source_data/Supplementary_Data_1.xlsx carry the new title; the data sheets are unchanged.
- No computation, source-data value, tolerance or check outcome changes (120 self-checks).

## v3.4.2 — 2026-12-10
- Added source_data/Supplementary_Data_1.xlsx, the source-data workbook written by the script (output two_axes_source_data.xlsx) and supplied with the manuscript as Supplementary Data 1, so that the source data are archived with the code.
- The script (v3.4.1), the figures and all 120 self-checks are unchanged.

## v3.4.1 — 2026-12-03
- Intermittent coupling (run_modulation, Supplementary Fig. S2). The self-check now asserts the counts the script obtains: of the 42 schedules, one (duty fraction 0.70, elevated coupling 1.2 kappa_c) has a duty-weighted mean equal to kappa_c, where the averaged criterion does not decide the outcome; the other 41 all follow the criterion, and the boundary schedule escapes. The earlier check accepted any count of 40 or more and so could not detect a disagreement with the text. The boundary schedule is drawn as an open circle and flagged in the FigS2a sheet (column mean_equals_kappa_c).
- Source data: FigS2c_inset writes every value as a number.
- Labels in the printed output refer to the Supplementary Notes by title, since the notes are no longer numbered.
- Reference numbers in comments and in one check name follow the manuscript (model paper ref. 11, meta-analysis ref. 15); a source no longer used by the script is dropped from the comment of section 13.
- 120 self-checks in all (one replaced by four). No other computation, tolerance or outcome changes.

## v3.4.0 — 2026-12-03
- Added a figure of the withdrawal criterion of Corollary 1 (run_withdrawal_curves, fig4), drawn at consolidated evidence: a = 0.15, untreated coupling 0.003125 (below a1^2/4 = 0.005625, so the stage is arrested for good off treatment), raised coupling 0.008125. Rest points 0.025 and 0.125; T* = 33.99; withdrawal at T = 25 finds the stage at 0.095 and it returns to 0.025; withdrawal at T = 45 finds it at 0.224 and it converges to 1. Panel b, the state long after withdrawal against T at raised values 0.007, 0.008125 and 0.011, switching at T* = 54.42, 33.99 and 17.67; panel c, T* against the raised value, diverging at a1^2/4. Source-data sheets Fig4a, Fig4b, Fig4b_Tstar and Fig4c. Ten self-checks. The example of Corollary 1 at a = 0.60 (run_withdrawal, T* = 11.48) is unchanged.
- Fig. 1a now shows the feedback through the evidence coordinate (accrues only while every capacity is online; lowers every threshold). The boundary printed in Fig. 1d is rounded to five decimals, as in the text.
- Secondary analysis of published aggregate data (run_published_data, Fig. 3). The ordinate of Fig. 3a is named the reported remission-to-response ratio. Added: the 95% confidence interval of the slope on log dose (-0.32 to 0.24; -0.22 to +0.17 per doubling of dose), the regression repeated leaving out each study in turn (P from 0.30 to 0.97), and the regression of response rate in all 31 rows with n >= 10 that report it (P = 0.85); seven self-checks. Removed: the share of partial remissions taken from a second review, with its three checks. The binomial P is no longer printed in Fig. 3b.
- Source data: sheet Fig2b_markers added (the two couplings marked in Fig. 2b).
- Figures renumbered to follow the manuscript. Fig. 3 is the published aggregate data (formerly Fig. 5) and Fig. 4 the withdrawal criterion; the former Figs. 3 and 4 are Supplementary Figs. S1 and S2. Output files are Fig1 to Fig4, FigS1 and FigS2, and the source-data sheets are renamed in the same way. Section labels in the printed output follow the Supplementary Notes of the manuscript.
- 117 self-checks in all. No other computation, tolerance or check outcome changes.

## v3.3.0 — 2026-11-26
- Added section 16 (run_coupling_identification): the predecessor contrast of Corollary 2 (Sect. 9). At x = 0.10 with predecessor levels 0.50 and 1.00, a coupling increase of 0.08, a threshold drop of 0.10 and a direct input of 0.010 give velocity increments 0.051 and 0.091; their contrast recovers the coupling increase 0.08; with bounds 0.10 and 0.002 on the between-condition differences the rival contrast is at most 0.011 and the lower bound on the coupling change is 0.058, attained; a third state (0.25, 0.75) with increment 0.06875 recovers all three effects. Ten self-checks added (103 in all). Results are written to the key "coupling_identification" of two_axes_results.json.
- Includes everything listed under v3.2.0 below, which was not released separately.
- No earlier computation, figure, source-data value, tolerance or check outcome changes (the 93 earlier checks pass unchanged).

## v3.2.0 — 2026-11-26
- Added section 15 (run_withdrawal): the withdrawal criterion of Corollary 1. At a = 0.60, kappa_off = 0.05, kappa_on = 0.13 the critical duration is T* = 11.48; withdrawal at T = 8 finds the stage at 0.383 and it returns to 0.10, withdrawal at T = 12 finds it at 0.521 and it converges to 1. Nine self-checks added (93 in all). Results are written to the key "withdrawal" of two_axes_results.json.
- Otherwise wording and packaging only. References to a particular journal were removed from the script header and comments, and the README, so that the repository does not depend on where the manuscript is submitted.
- The separate figure-format script (make_jmb_figures.py) was folded into catatonia_two_axes_reproduce.py as the --print-figures option, with --width-mm, --dpi, --font and --formats; the repository now holds one script. The print-format output is pixel-identical to that of the former script.
- The label of the propagation-boundary self-check now reads "printed 0.09000 to five decimals", as the manuscript states it. The seventh decimal of that bisected boundary depends on the solver version (0.0900002 and 0.0900005 have both been obtained from this code); the check itself and its tolerance are unchanged.
- python-docx removed from requirements.txt; nothing has imported it since v3.0.0.
- No earlier computation, figure, source-data value, tolerance or check outcome changes from v3.1.1 (the 84 earlier checks pass unchanged).

## v3.1.1 — 2026-10-28
- Removed the manuscript/ directory. The journal manuscript, its Online Resources and the cover letter are held by the journal and are no longer kept in the repository; the README no longer lists them.
- Code, figures, source data and all 84 self-checks unchanged from v3.1.0.

## v3.1.0 — 2026-10-20
- Corrected two transcription errors in the published aggregate data of run_published_data (Fig. 5), found by checking against Bot et al. (2026) and the original report of Thamizh et al. (2016): Lee 2000 remission 67 per cent, not 0 (Bot Table 1); Thamizh 2016 case 2 BFCRS after treatment 0, not 10 (Bot Table 2; the earlier value was the lorazepam dose transcribed into the score column).
- Depth-on-dose statistics of Fig. 5a change and remain null (slope on log dose -0.04, P = 0.77; Spearman rho -0.06, P = 0.79; previously -0.14, 0.35, -0.15, 0.50). Per-patient reductions of Fig. 5b are now 0, 23, 81, 85 and six values of 100 per cent; the empty interval 23-81 and binomial P = 0.037 are unchanged. The four self-checks on these statistics carry the corrected printed values (84/84 pass).
- make_jmb_figures.py: fixed 2-5-10 tick labels on log axes at the reduced printed width.
- Online Resource 1: wording on the zero-evidence-rate exponent control revised; no numbers changed.

## v3.0.0 — 2026-10-20
- Removed the preprint manuscript text, its journal-compliance audit and the docx renderer from the script; the journal manuscript is maintained in manuscript/.
- Added section 13 (run_review_additions): Remark 2 initial-condition example, Proposition 8(ii) passage-time constant, Proposition 9 exact two-stage inversion and its sensitivity, each self-checked (84 checks in total).
- Added make_jmb_figures.py (EPS/TIFF/PNG at journal width), manuscript/ and figures/.
- argparse now uses parse_known_args so the script runs inside a notebook cell.
- All earlier computations, figures and checks unchanged.

## v1.0.1 (2026-08-11)

- Recorded the Zenodo concept DOI 10.5281/zenodo.21880298 and the repository URL
  in the README, the citation file and the manuscript's Code availability.
- Corrected the Zenodo metadata: removed a placeholder ORCID that failed the
  ISO 7064 checksum and caused the v1.0.0 release to be rejected on archiving,
  and set the license identifier to the lowercase vocabulary id.
- Recorded the author ORCID in `.zenodo.json` and `CITATION.cff`.
- Manuscript title updated.

## v1.0.0 (2026-08-10)

- First public release: model, all analyses, figures, source data,
  value-by-value verification, submission-compliance audit, and the manuscript
  and Supplementary Information with the code that renders them to Word.
