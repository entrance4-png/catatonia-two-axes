# catatonia-two-axes

Reproduction code and figures for

> Saito H. *How recovery starts and spreads in bistable chains: implications for electroconvulsive therapy in catatonia.* Manuscript (2026). Preprint: PsyArXiv d6knq.
> Code: Zenodo concept DOI 10.5281/zenodo.21880298 (resolves to the latest
> version).

The model is the evidence-coupled bistable cascade of Saito (2026),
*Evidence-coupled bistability converts dependency structure into a recovery
geometry* (Research Square rs-10620384), with the illustrative parameters used
there: a0 = 0.60, a1 = 0.15, p = 2, eps = 0.02, rho = 1, kappa = 0.6.

## Contents

| File | What it is |
|---|---|
| `catatonia_two_axes_reproduce.py` | One self-contained script (v3.7.2): the numerical results, 237 self-checks of recomputed values against the printed ones, the four figures and three supplementary figures, the source-data workbook and the secondary analysis of published aggregate data. No inputs. With `--print-figures` it redraws Fig1–Fig4 and FigS1–FigS3 from `two_axes_results.json` in print formats (EPS with embedded fonts, TIFF at 600 dpi, PNG) at a stated printed width, with lower-case panel labels; `--width-mm`, `--dpi`, `--font` and `--formats` are options. |
| `verify_additional_results.py` | Verifies the dose analysis, classification of the directed acyclic graphs and two intermittent schedules. It reads the bundled workbook. |
| `check_finite_input.py` | Compares LSODA and Radau for 36 finite-input examples of Corollary 5. |
| `render_journal.py` | Optional Matplotlib script to reproduce the layout of all seven figures used in the manuscript and supplement from the full run. |
| `figures/` | Fig1–Fig4 and FigS1–FigS3 as they appear in the manuscript and supplement, 174 mm wide, in EPS and RGB PNG (600 dpi). Written by `render_journal.py`. |
| `source_data/Supplementary_Data_1.xlsx` | The source-data workbook written by the script (its output `two_axes_source_data.xlsx`), with an additional About sheet. The journal copy (ESM_2.xlsx) carries the same panel data with journal-specific metadata. |

## Reproducing the results

From the repository root, use a writable working directory and a Python 3 environment. The commands below run the analysis and both verification scripts, then redraw the figures in the main script's own layout from the full results.

```sh
python3 -m pip install -r requirements.txt
python3 catatonia_two_axes_reproduce.py
python3 verify_additional_results.py source_data/Supplementary_Data_1.xlsx
python3 check_finite_input.py
python3 catatonia_two_axes_reproduce.py --print-figures --width-mm 243.84
```

The main script should report `237/237 checks passed`. The additional scripts print
`All supplementary calculations completed.` and `All 36 cases checked with both solvers.`
The print command reads `two_axes_results.json` and writes files to the current
directory, leaving the archived files in `figures/` unchanged. The archived
files use the manuscript layout described under Journal figures.

**Optional short run.** Run `python3 catatonia_two_axes_reproduce.py --quick`
in a separate working directory with a copy of the script. It uses smaller
samples and writes to the same filenames as the full run, including the JSON
used for print figures. Some numerical checks may fail with these smaller
samples. Use the default full run for verification and publication figures.

One value is quoted to fewer digits than it is computed: the coupling at which
a root crossing propagates to the distal capacity is located by bisection, and
its seventh decimal depends on the solver version (0.0900002 and 0.0900005 have
both been obtained from this code). The manuscript states it as 0.09000 to five
decimals, against the exact value a0^2/4 = 0.09.

## Journal figures

The main analysis draws all seven figures. The files in `figures/` use
the same data with a higher-contrast palette, line patterns, marker shapes
and labels sized for the journal. In Fig. 2a thick lines show the exact
equilibrium and thin lines show the stage-wise closed form.

To reproduce this layout, install the Liberation Sans font and use Matplotlib
3.8 or later with Pillow. The layout was tested with Matplotlib 3.10.8 and 3.11.2.
After a full run, execute the following command in the repository root.

```sh
python3 render_journal.py --out regenerated_figures
```

This reads `two_axes_results.json` and produces EPS, RGB PNG and PDF files.
Without `--out` the script writes to a new directory `journal_figures/`.
A quick run does not supply the full data needed for these figures. The
layout script changes no simulation or source-data value.

## Versions

**v3.7.2** adds one classification to Section 18. Every unit of the 120 acyclic graphs is classified by the criterion for exact recovery (Corollary 4 of the Supplementary Information: the unit and all of its ancestors other than the source carry total incoming weight above the critical coupling). The 373 units that meet it are the 373 that the local rules predicted to recover, and all are within 1e-6 of 1 at the endpoint. Each of the 183 units left unclassified by the local rules has a subcritical ancestor and therefore does not converge to 1, including the seven that lie within 1e-6 of 1 at the endpoint. Three self-checks were added (237). The source-data values, tolerances and earlier checks are unchanged. Both layouts use the same numerical run for the displayed results. The Fig. S2c inset label includes the 5% endpoint. A separate layout script and journal figures are included in this release.

**v3.7.1** corrects graph generation in Section 18. Each of the four graph families is now tested with each coupling form on 30 graphs. Figure S3d and its source sheet have been regenerated. In Sections 1 and 18 the reported rise is the largest positive change between successive sampled maxima. See the updated Fig. 1b annotation. Finite-time endpoints in the acyclic graphs are distinguished from convergence to 1. Two unused entries from Bot et al. are corrected. The study and case results are unchanged. The 234 numerical checks are retained. The full run also validates the weight matrix structure and the allocation of graphs across families and coupling forms.

**v3.7.0** adds section 18 (`run_structural_robustness`) and Supplementary Fig. S3. The propagation, confinement and ceiling criteria are evaluated for three further bistable laws (a skewed quartic, a rational law of Hill form and a continuous piecewise-linear law), for chains of 2 to 16 stages, for 120 directed acyclic graphs and for 240 graphs of 3 to 30 units with a law and a threshold drawn for each unit and linear or saturating differences. The critical coupling is the maximum over [0, a] of -f(x)/(1 - x), which is a^2/4 for the cubic law; confinement, the exact threshold, the first subcritical stage and the ceiling under a falling threshold hold for all four laws, while the value of the critical coupling, its fall between a0 and a1 (16, 25.9, 3.66 and 5.29-fold) and the escape exponent (square-root law at a smooth maximum, logarithmic at a corner) depend on the law. The additive drive that lies outside the class is computed for each law. Sheets FigS3a to FigS3d are added to the source data. No earlier computation, figure, source-data value, tolerance or check outcome changes; there are 234 checks, 69 of them new.

**v3.6.0** corrects one numerical error in a figure and adds computations that the Supplementary Information reports and earlier releases did not contain. The low root of the stage-wise quadratic is now evaluated in its rationalised form: the direct difference lost precision at small coupling, so the left end of the inset of Fig. 2a, and the closed-form and percentage columns of sheet Fig2a, were wrong there (at kappa = 1e-6 the departure of r3 is +0.00133%, not -1.64%). The values printed in the text (2.0% and 4.0% at kappa = 0.003) are unchanged. The confinement check now tests the rise of the running maximum itself; the earlier form could not fail. Crossing times in Supplementary Fig. S2d are located by root finding (0.31 and 0.65; the grid gave 0.66). Section 17 (`run_v36_additions`) adds the starting condition of prediction 1, the margin of Lemma 1, the low-branch condition of Proposition 9, the fixed threshold against the full system, the confined regime to 5e10 time units, stage-wise completion for five coupling vectors, and the secondary analysis without either of two reports that may overlap. 165 checks. Propositions 7 to 10 of earlier versions are now numbered 6 to 9, and Remark 2 is Remark 1; the entries below keep the earlier numbers.

**v3.5.2** redraws Fig. 1a with the evidence Q as a fifth element: a box fed by all four tanks, at a rate proportional to the product of their levels, with a feedback arrow to the threshold line. Nothing else changes.

**v3.5.1** corrects two labels in Fig. 1a: a tank above the line is filled by its own pump, and the evidence lowers the threshold gradually, and accrues whenever the root is above the threshold and every capacity is positive, not only when all are full. Nothing else changes.

**v3.5.0** changes figures only. Fig. 1a draws the model as tanks and pipes in the two configurations the theorems address, nothing recovered and a recovery that has stalled; panels b to d are unchanged in content. EPS output no longer draws partially transparent bands as solid. The files in `figures/` are drawn at the native width, at which no labels collide. No computation, source-data value or check changes (120 checks). The manuscript title changed with this release; earlier versions of the manuscript and preprint are titled "Catatonia recovery separates two intervention axes that constrain electroconvulsive therapy".

**v3.4.2** adds the source-data workbook as a file (`source_data/Supplementary_Data_1.xlsx`), so that the data are archived with the code. The script, the figures and all 120 checks are those of v3.4.1.

**v3.4.1** makes the intermittent-coupling self-check exact (41 of the 41 schedules whose duty-weighted mean differs from kappa_c follow the criterion; the one schedule with mean equal to kappa_c is recorded as the boundary case), 120 checks in all.

**v3.4** adds a figure of the withdrawal criterion of Corollary 1 (`run_withdrawal_curves`, `fig4`): trajectories, the long-run outcome against the duration of the raised coupling, and the critical duration against the raised value, with its source-data sheets and ten further self-checks. It is drawn at consolidated evidence (a = 0.15, untreated coupling 0.003125, raised coupling 0.008125, T* = 33.99), where the stage is arrested for good off treatment. Fig. 1a now shows the feedback through the evidence coordinate. In the secondary analysis of published data the ordinate of Fig. 3a is named the reported remission-to-response ratio; a confidence interval for the slope, a leave-one-out repetition and the regression of response rate in all rows reporting it were added; the share of partial remissions taken from a second review was removed with its three checks. There are 117 checks in all. Figures are renumbered to follow the manuscript: Fig. 3 is the published data (formerly Fig. 5), Fig. 4 the withdrawal criterion, and the former Figs. 3 and 4 are Supplementary Figs. S1 and S2 (files `FigS1`, `FigS2`; sheets `FigS1a` … `FigS2d`). No other computation, source-data value, tolerance or check outcome changes.

**v3.3** adds section 16 (`run_coupling_identification`): the
predecessor contrast of Corollary 2 (matched-state velocity increments, the lower
bound on the coupling change against bounded threshold and direct-input effects,
and the three-state inversion), with ten further self-checks, 103 in all. No
earlier computation, figure, source-data value, tolerance or check outcome
changes.

**v3.2** (not released separately; included here) adds section 15 (`run_withdrawal`): the withdrawal
criterion of Corollary 1 (critical duration of a transient coupling increase at
an arrested stage, and the two courses after withdrawal), with nine further
self-checks, 93 in all. Otherwise it changes wording and packaging only. References to a
particular journal were removed from the script and this README; the separate
figure-format script was folded into the reproduction script as the
`--print-figures` option, so the repository at that time held one script; the label of the
propagation-boundary check states the value as the manuscript prints it. No earlier computation, figure,
source-data value, tolerance or check outcome changes from v3.1.

**v3.1** corrected two transcription errors in the published aggregate data of
`run_published_data` (Fig. 5), found by checking the tables against Bot et al.
(2026): the remission rate of Lee 2000 is 67 per cent, not 0 (Table 1 of the
source), and the post-treatment BFCRS of Thamizh 2016 case 2 is 0, not 10
(Table 2 of the source). The depth-on-dose statistics of Fig. 5a change (slope
on log dose -0.04, P = 0.77; Spearman rho -0.06, P = 0.79; previously -0.14,
0.35, -0.15, 0.50) and remain null; the per-patient reductions of Fig. 5b
become 0, 23, 81, 85 and six values of 100 per cent, the empty interval 23-81
and the binomial P = 0.037 are unchanged. The four self-checks on these
statistics carry the corrected printed values. Nothing else changed.

**v3** removed from the script the preprint manuscript text, its formatting
audit (abstract length, numbered citations) and the docx renderer, which
belonged to the preprint. The script reproduces numbers, figures and source
data only; the manuscript and its supplementary files are not kept in this
repository. Computations and checks are unchanged from v2.

**v2** added section 13 of the script (`run_review_additions`) and its
self-checks, the only computational change from the preprint version v1:

* **Remark 2 / Theorem 3.** At a = 0.60 and kappa = 0.01 (subcritical), a first
  stage started above its unstable rest point r+ = 0.5828 recovers while the
  second stage arrests; started below r+, or from the collapsed configuration,
  nothing recovers. Theorem 3 is stated for the collapsed downstream start.
* **Proposition 8(ii).** Passage time of the first stage through the fold,
  compared with pi / ((1 − a/2) sqrt(delta)): ratio 0.916, 0.973, 0.992 at
  delta = 1e-4, 1e-5, 1e-6, with a constant O(1) difference.
* **Proposition 9.** The exact two-stage inversion of the threshold from the
  first two resting levels (equal coupling), its recovery of a = 0.15 to
  fourteen digits, and its sensitivity to 1 % errors in r1 and r2.

All earlier computations, figures and checks were unchanged in v2.

## Additional checks

Two further scripts are separate from the 237 self-checks of the main script.

`verify_additional_results.py` recalculates the dose regression with individual and joint exclusions of two possibly overlapping reports, checks ancestry and overlapping predecessor categories in the 120 directed acyclic graphs, and integrates two near-critical intermittent schedules. `check_finite_input.py` checks examples of Corollary 5 (starting and spreading after a finite input): it compares LSODA and Radau on 36 combinations of graph, source level at the end of the input and coupling strength. The end points illustrate the result at finite time; the proof is in the manuscript.

## Notes on reproduction

- Use `figures/` to compare the artwork with the manuscript. The main script's own layout (`--print-figures`) has different dimensions and styling. Both layouts were checked with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, Pillow 13.0.0 and Liberation Sans.
- The archived workbook preserves the original numerical values. A fresh full run in the environment above agreed with all 34,580 numerical cells within an absolute difference of 1e-8 times (1 + the absolute archived value). This comparison was performed after the run, independently of the 237 internal checks. Interpreting small differences near zero requires an absolute tolerance.
- The fitted exponent in the inset of Fig. S2c includes the 5% endpoint. The key `fit_below_5pct` is retained for compatibility. Some test labels use earlier numerical references. They are regression checks with explicit tolerances.


- The default run of the main script performs all 237 checks and writes seven figures, `two_axes_results.json` and `two_axes_source_data.xlsx`. It takes no input files.
- The figure files use Liberation Sans. Font rendering, very small numerical residuals in Fig. 1b and the last digits of integration results can vary with the system.
- Fig. S1b is drawn from the `noise_curves` results in the JSON output.
- In Fig. S2b the times are normalised by a static reference whose initial coupling is 0.0028125, as stated in the caption.
- The two additional scripts and the main script were run together with Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2 and openpyxl 3.1.5.
- The full run and both additional scripts also passed with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and openpyxl 3.1.5.
- Panel letters in the current workbook are lower case, as in `Fig1b` and `FigS3d`.
- The main script retains two reference numbers from an earlier draft. Reference 11 is the Saito preprint on evidence-coupled bistability cited above. Reference 15 is Bot et al. (2026), Tables 1 and 2.

## Licence

MIT. See `LICENSE`.
