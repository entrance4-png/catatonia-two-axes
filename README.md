# catatonia-two-axes

Reproduction code and figures for

> Saito H. *Where electroconvulsive therapy acts in catatonia: two sites of
> action deduced from a model of ordered recovery.* Manuscript (2026). Preprint: PsyArXiv d6knq.
> Code: Zenodo concept DOI 10.5281/zenodo.21880298 (resolves to the latest
> version).

The model is the evidence-coupled bistable cascade of Saito (2026),
*Evidence-coupled bistability converts dependency structure into a recovery
geometry* (Research Square rs-10620384), with the illustrative parameters used
there: a0 = 0.60, a1 = 0.15, p = 2, eps = 0.02, rho = 1, kappa = 0.6.

## Contents

| File | What it is |
|---|---|
| `catatonia_two_axes_reproduce.py` | One self-contained script (v3.6.0): the numerical results, 165 self-checks of recomputed values against the printed ones, the four figures and two supplementary figures, the source-data workbook and the secondary analysis of published aggregate data. No inputs. With `--print-figures` it redraws Fig1–Fig4, FigS1 and FigS2 from `two_axes_results.json` in print formats (EPS with embedded fonts, TIFF at 600 dpi, PNG) at a stated printed width, with lower-case panel labels; `--width-mm`, `--dpi`, `--font` and `--formats` are options. |
| `figures/` | Fig1–Fig4, FigS1 and FigS2 as EPS, TIFF (600 dpi) and PNG (300 dpi), drawn at the native width of the figure functions (`--print-figures --width-mm 243.84`). |
| `source_data/Supplementary_Data_1.xlsx` | The source-data workbook written by the script (its output `two_axes_source_data.xlsx`), as supplied with the manuscript as Supplementary Data 1: one sheet per panel of Fig1–Fig4, FigS1 and FigS2. |

## Running

```
pip install numpy scipy matplotlib openpyxl
python3 catatonia_two_axes_reproduce.py            # full run, a few minutes to ~20 min
python3 catatonia_two_axes_reproduce.py --quick    # reduced sample sizes, same structure
python3 catatonia_two_axes_reproduce.py --print-figures   # print-format figure files from two_axes_results.json
```

The full run prints a self-check table of 165 lines; every line must read `OK`.
The `--quick` run reduces sample sizes and may miss one or two of the
regression-based checks by design.

One value is quoted to fewer digits than it is computed: the coupling at which
a root crossing propagates to the distal capacity is located by bisection, and
its seventh decimal depends on the solver version (0.0900002 and 0.0900005 have
both been obtained from this code). The manuscript states it as 0.09000 to five
decimals, against the exact value a0^2/4 = 0.09.

## Versions

**v3.6.0** (this release) corrects one numerical error in a figure and adds computations that the Supplementary Information reports and earlier releases did not contain. The low root of the stage-wise quadratic is now evaluated in its rationalised form: the direct difference lost precision at small coupling, so the left end of the inset of Fig. 2a, and the closed-form and percentage columns of sheet Fig2a, were wrong there (at kappa = 1e-6 the departure of r3 is +0.00133%, not -1.64%). The values printed in the text (2.0% and 4.0% at kappa = 0.003) are unchanged. The confinement check now tests the rise of the running maximum itself; the earlier form could not fail. Crossing times in Supplementary Fig. S2d are located by root finding (0.31 and 0.65; the grid gave 0.66). Section 17 (`run_v36_additions`) adds the starting condition of prediction 1, the margin of Lemma 1, the low-branch condition of Proposition 9, the fixed threshold against the full system, the confined regime to 5e10 time units, stage-wise completion for five coupling vectors, and the secondary analysis without either of two reports that may overlap. 165 checks. Propositions 7 to 10 of earlier versions are now numbered 6 to 9, and Remark 2 is Remark 1; the entries below keep the earlier numbers.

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
`--print-figures` option, so the repository holds one script; the label of the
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

All earlier computations, figures and checks are unchanged. The sheet names in
the source-data workbook written by the script use upper-case panel letters;
the manuscript uses lower case.

## Licence

MIT. See `LICENSE`.
