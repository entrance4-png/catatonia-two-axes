# catatonia-two-axes

Reproduction code and figures for

> Saito H. *Catatonia recovery separates two intervention axes that constrain
> electroconvulsive therapy.* Manuscript (2026). Preprint: PsyArXiv d6knq.
> Code: Zenodo concept DOI 10.5281/zenodo.21880298 (resolves to the latest
> version).

The model is the evidence-coupled bistable cascade of Saito (2026),
*Evidence-coupled bistability converts dependency structure into a recovery
geometry* (Research Square rs-10620384), with the illustrative parameters used
there: a0 = 0.60, a1 = 0.15, p = 2, eps = 0.02, rho = 1, kappa = 0.6.

## Contents

| File | What it is |
|---|---|
| `catatonia_two_axes_reproduce.py` | One self-contained script (v3.3): every reported value, the self-check of each against the printed value (103 checks), the five figures, the source-data workbook and the secondary analysis of published aggregate data. No inputs. With `--print-figures` it redraws Fig1–Fig5 from `two_axes_results.json` in print formats (EPS with embedded fonts, TIFF at 600 dpi, PNG) at a stated printed width, with lower-case panel labels; `--width-mm`, `--dpi`, `--font` and `--formats` are options. |
| `figures/` | Fig1–Fig5 as EPS, TIFF (600 dpi) and PNG (300 dpi), 174 mm wide. |

## Running

```
pip install numpy scipy matplotlib openpyxl
python3 catatonia_two_axes_reproduce.py            # full run, a few minutes to ~20 min
python3 catatonia_two_axes_reproduce.py --quick    # reduced sample sizes, same structure
python3 catatonia_two_axes_reproduce.py --print-figures   # print-format figure files from two_axes_results.json
```

The full run prints a self-check table of 103 lines; every line must read `OK`.
The `--quick` run reduces sample sizes and may miss one or two of the
regression-based checks by design.

One value is quoted to fewer digits than it is computed: the coupling at which
a root crossing propagates to the distal capacity is located by bisection, and
its seventh decimal depends on the solver version (0.0900002 and 0.0900005 have
both been obtained from this code). The manuscript states it as 0.09000 to five
decimals, against the exact value a0^2/4 = 0.09.

## Versions

**v3.3** (this release) adds section 16 (`run_coupling_identification`): the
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
