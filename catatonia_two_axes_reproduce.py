#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
catatonia_two_axes_reproduce.py  (v3.7.2)

Self-contained reproduction, figure and self-check script for

    How recovery starts and spreads in bistable chains: implications for
    electroconvulsive therapy in catatonia
    Hiroki Saito

The script recomputes the numerical results of the manuscript, compares them with
the values as printed (237 internal checks), carries the
secondary analysis of published aggregate data, draws the four figures and three
supplementary figures and writes their source data.  It has no inputs.

Version history
---------------
v1  preprint version (PsyArXiv d6knq): computations, figures, source data,
    and the preprint text with its formatting audit.
v2  section 13 added (run_review_additions): the initial-condition example of
    Remark 1, the passage-time constant of Proposition 7(ii), and the exact
    two-stage inversion of Proposition 8 with its sensitivity, each self-checked.
v3  the preprint text, its audit and the docx renderer were removed; the
    manuscript is maintained separately and is not kept with the code.
    Computations, figures and checks are unchanged from v2.
v3.1 two transcription errors in the published aggregate data (run_published_data)
    corrected against Bot et al. (2026): Lee 2000 remission 67 per cent, not 0
    (Table 1), and Thamizh 2016 C2 BFCRS after treatment 0, not 10 (Table 2).
    The depth-on-dose statistics change (slope -0.04, P = 0.77; rho = -0.06,
    P = 0.79); the case-level window and its binomial P are unchanged.
v3.2 wording and packaging only.  References to a particular journal were
    removed from the documentation, the separate figure-format script was
    folded into this file as the --print-figures option, and the label of the
    propagation-boundary check now states the value as the
    manuscript prints it (0.09000 to five decimals), because the seventh
    decimal of that bisected boundary depends on the solver version.  No
    computation, figure, tolerance or check outcome changes from v3.1.
    Section 15 added (run_withdrawal): the withdrawal criterion of
    Corollary 1, with nine further self-checks (93 in all).
v3.3 Section 16 added (run_coupling_identification): the predecessor contrast
    of Corollary 2, that is the matched-state velocity increments,
    the lower bound on the coupling change against bounded threshold and
    direct-input effects, and the three-state inversion, with ten further
    self-checks (103 in all).  No earlier computation, figure, tolerance or
    check outcome changes.
v3.4 A figure of the withdrawal criterion of Corollary 1 added
    (run_withdrawal_curves, fig4): trajectories, the outcome against the
    duration of the raised coupling, and the critical duration against the
    raised value, with its source data and ten further self-checks.  Figures renumbered to follow the manuscript: Fig. 3 is the published
    data (formerly Fig. 5), Fig. 4 the withdrawal criterion, and the former
    Figs. 3 and 4 are Supplementary Figs. S1 and S2 (files FigS1, FigS2; sheets
    FigS1a ... FigS2d).  The withdrawal figure is drawn at consolidated
    evidence (a = a1 = 0.15, kappa_off = 0.003125, kappa_on = 0.008125,
    T* = 33.99), where the stage is arrested for good off treatment; the
    example of Corollary 1 at a = 0.60 (run_withdrawal) is unchanged.  Fig. 1a
    now shows the feedback through the evidence coordinate.  In the secondary
    analysis of published data the ordinate of Fig. 3a is named the reported
    remission-to-response ratio, a confidence interval for the slope, a
    leave-one-out repetition and the regression of response rate in all rows
    reporting it were added, and the share of partial remissions taken from a
    second review was removed with its three checks.  117 checks in all at v3.4.  No
    other computation, tolerance or check outcome changes.

Model (Saito 2026c in the manuscript's reference list; Research Square rs-10620384)
----------------------------------------------------------------------------------
    g(r,Q) = r (1 - r) (r - a(Q))
    dr0/dt = g(r0,Q) + u(t)
    drk/dt = g(rk,Q) + kappa_k (r_{k-1} - r_k),      k = 1..3
    dQ/dt  = eps [ chi_+(z) C(r) (1 - Q) - rho chi_-(z) Q ],   z = r0 - a(Q)
    C(r)   = prod_j r_j,   a(Q) = a0 - (a0 - a1) Q^p,  p > 1
    chi_+-(z) = exp(-s / z^2) on its own half-line, 0 elsewhere

Usage
-----
    python3 catatonia_two_axes_reproduce.py                # full run
    python3 catatonia_two_axes_reproduce.py --quick        # reduced sample sizes
    python3 catatonia_two_axes_reproduce.py --no-figures   # values and self-check only
    python3 catatonia_two_axes_reproduce.py --figures-only # redraw from two_axes_results.json
    python3 catatonia_two_axes_reproduce.py --print-figures
                                # print formats (EPS, TIFF, PNG) from two_axes_results.json
    python3 catatonia_two_axes_reproduce.py --print-figures --width-mm 84 --formats tiff

Outputs
-------
    Fig1.png ... Fig4.png, FigS1.png ... FigS3.png   four figures and three supplementary
                                             figures (300 dpi; see --print-figures)
    two_axes_source_data.xlsx                one sheet per panel (supplementary source data)
    two_axes_results.json                    every computed quantity

Requires numpy and scipy.  Matplotlib and openpyxl are needed for the figures and
the workbook; both are optional.
v3.4.1 The intermittent-coupling check now asserts the count that the script
    obtains: of 42 schedules, the 41 whose duty-weighted mean differs from
    kappa_c all follow the duty-weighted criterion, and the remaining one, whose
    mean equals kappa_c, is recorded as the boundary case (it escapes).  The
    earlier check accepted any count of 40 or more.  The boundary cell is drawn
    as an open circle in Supplementary Fig. S2 and flagged in its source data;
    the FigS2c_inset sheet writes Q0 as a number in every row; labels refer to
    the Supplementary Notes by title; reference numbers in comments and check
    names follow the manuscript (refs. 11 and 15).  120 checks in all (one replaced by
    four).  No other computation changes.
v3.5.0 Figures only.  Fig. 1a draws the model as tanks and pipes in the two
    configurations the theorems address (nothing recovered; a recovery that has
    stalled); panels b to d are unchanged in content and are laid out in one row.
    EPS output replaces partially transparent colours by the opaque colour they
    show on white, since EPS has no transparency.  No computation, source-data
    value, tolerance or check changes (120 checks).  The manuscript title in
    this header follows the manuscript.
v3.5.2 Fig. 1a only.  The evidence Q is drawn as a fifth element: a box fed by
    all four tanks (rate proportional to the product of their levels) with a
    feedback arrow to the threshold line.  No computation changes (120 checks).
v3.5.1 Fig. 1a labels only.  The note names the pump that fills a tank above
    the line (the bistable law).  The label of the lowest line no longer says that
    the evidence rises only while all four tanks are full: by equation (2) it
    accrues whenever the root is above the threshold and every capacity is
    positive.  No computation, source-data value or check changes (120 checks).
v3.6.0 Corrections and additions (section 17, run_v36_additions).
    Corrected: the low root of the stage-wise quadratic is evaluated in its
    rationalised form, because the direct difference loses precision at small
    coupling (left end of Fig. 2a and its source data); the confinement check now
    compares the largest rise of the running maximum itself with the tolerance;
    crossing times in run_staircase are located by root finding, not on a grid.
    Added: dependence of recovery depth on pulse amplitude when a downstream
    stage does not start collapsed (Table 2, prediction 1); the margin of
    Lemma 1; arrest depth with a coupling within 0.001 of the boundary; the
    threshold fall that does and does not reproduce a low rest point
    (Proposition 9(iii)(a)); fixed threshold against the full system; the
    confined regime to 5e10 time units; stage-wise completion for five coupling
    vectors; the root boundary at three couplings; the linear and sigmoidal
    additive drives from the collapsed corner; the secondary analysis without
    either of two reports that may overlap.  Labels of Figs. 2a, 2b, 4b, S1b and
    S2c changed.
    Propositions 7 to 10 of earlier versions are now 6 to 9 and Remark 2 is Remark 1,
    here and in the version notes above.
v3.7.1 Correct family dispatch in Section 18. Cross all four families with
    both coupling forms. Check successive sampled maxima in Sections 1 and 18.
    Report finite-time DAG endpoints separately from exact convergence.
v3.7.2 Section 18 also classifies every unit of the 120 acyclic graphs by the
    criterion for exact recovery (Corollary 4: the unit and all of its
    non-source ancestors carry total incoming weight above kappa_c) and checks
    that every unit left unclassified by the local rules has a subcritical
    ancestor.  Three checks added (237).  No figure or source-data value changes.
v3.7.0 Section 18 added (run_structural_robustness, figS3): the results that the
    manuscript proves for the cubic law are recomputed for three further bistable
    kinetics (a skewed quartic, a rational Hill law and a continuous
    piecewise-linear law), for chains of 2 to 16 stages, for directed acyclic
    graphs of 5 to 12 units and for graphs of 3 to 30 units with mixed kinetics, a threshold per unit and linear or saturating
    differences.  The critical coupling is the maximum over [0, a] of
    -f(x)/(1 - x) (Proposition 10), which is a^2/4 for the cubic law.  Also
    computed: the additive drive that lies outside the class, the ceiling under a
    falling threshold, and the passage time through the fold (square-root law at
    a smooth maximum, logarithmic at the kink of the piecewise-linear law).
    Supplementary Fig. S3 and sheets FigS3a to FigS3d added.  No earlier
    computation, figure, tolerance or check outcome changes.
"""

from __future__ import annotations
import argparse, json, math, re, sys, time
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

# ----------------------------------------------------------------------------
# 0.  Illustrative parameter set of ref. 11  (unfitted)
# ----------------------------------------------------------------------------
A0, A1, P_EXP, EPS, RHO = 0.60, 0.15, 2.0, 0.02, 1.0
KAPPA_REF = 0.6
S_NARROW, S_WIDE = 0.01, 1.0
RTOL, ATOL = 1e-10, 1e-13

RESULTS: dict = {}
CHECKS: list = []


def check(name, got, expected, tol, note=""):
    """Record a comparison between a recomputed value and the value as printed."""
    ok = abs(got - expected) <= tol
    CHECKS.append(dict(name=name, got=float(got), printed=float(expected),
                       tol=float(tol), ok=bool(ok), note=note))
    flag = "OK  " if ok else "FAIL"
    print(f"  [{flag}] {name:<52s} got {got:.10g}  printed {expected:.10g}")
    return ok


def a_of_Q(Q, a0=A0, a1=A1, p=P_EXP):
    return a0 - (a0 - a1) * Q ** p


def g(r, a):
    return r * (1.0 - r) * (r - a)


def chi_plus(z, s):
    return math.exp(-s / z ** 2) if z > 0 else 0.0


def chi_minus(z, s):
    return math.exp(-s / z ** 2) if z < 0 else 0.0


# ----------------------------------------------------------------------------
# 1.  Confinement below threshold  (maximum principle, main text and Fig. 1b)
# ----------------------------------------------------------------------------
def draw_weights(rng, n, family):
    """Mixture placing mass at 0 and at 0.5, 3, 30 times a uniform draw on (0,1]."""
    base = rng.uniform(1e-9, 1.0, size=(n, n))
    scale = rng.choice([0.0, 0.5, 3.0, 30.0], size=(n, n), p=[1/3, 2/9, 2/9, 2/9])
    W = base * scale
    if family == "chain":          # feed-forward: strict sub-diagonal only
        M = np.zeros((n, n));  M[np.arange(1, n), np.arange(0, n - 1)] = 1.0
        W = W * M
    elif family == "reverse":      # purely reverse: strict upper triangle
        W = np.triu(W, 1)
    elif family == "symmetric":
        W = np.tril(W, -1); W = W + W.T
    elif family == "general":
        np.fill_diagonal(W, 0.0)
    else:
        raise ValueError(f"Unknown network family: {family}")
    return W


def run_confinement(n_per_family=100, seed=20260814):
    rng = np.random.default_rng(seed)
    fams = ["chain", "symmetric", "reverse", "general"]
    reached, max_rise = 0, -np.inf
    for fam in fams:
        for _ in range(n_per_family):
            n = int(rng.integers(3, 7))
            W = draw_weights(rng, n, fam)
            r0 = rng.uniform(0.0, A0 * 0.999, size=n)

            def f(t, r):
                r = np.clip(r, 0.0, 1.0)
                return g(r, A0) + (W @ r - W.sum(axis=1) * r)

            sol = solve_ivp(f, [0, 2000.0], r0, method="LSODA",
                            rtol=1e-9, atol=1e-12, dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            traj = sol.sol(np.linspace(0, 2000.0, 4001))
            M = traj.max(axis=0)
            if M.max() >= A0:
                reached += 1
            max_rise = max(max_rise, float(np.max(np.diff(M))))
    return dict(n_systems=4 * n_per_family, reached_threshold=reached,
                largest_rise_of_running_max=float(max_rise))


def run_confinement_heterogeneous(n_graphs=200, seed=7):
    rng = np.random.default_rng(seed)
    reached = 0
    for _ in range(n_graphs):
        n = int(rng.integers(3, 7))
        W = draw_weights(rng, n, "general")
        a = rng.uniform(A1, A0, size=n)
        r0 = rng.uniform(0.0, a.min() * 0.999, size=n)

        def f(t, r):
            r = np.clip(r, 0.0, 1.0)
            return r * (1 - r) * (r - a) + (W @ r - W.sum(axis=1) * r)

        y = solve_ivp(f, [0, 2000.0], r0, method="LSODA",
                      rtol=1e-9, atol=1e-12).y
        if np.any(y.max(axis=1) >= a.min()):
            reached += 1
    return dict(n_graphs=n_graphs, reached_min_threshold=reached)


def run_reverse_counterexample():
    """r = (0.30, 0.90, 0.90, 0.90): the maximum is NOT below a, and reverse
    coupling of 0.10 then converts the root."""
    def f(t, r, kf, kr):
        r = np.clip(r, 0, 1); o = np.zeros(4)
        for k in range(4):
            o[k] = g(r[k], A0)
            if k > 0:
                o[k] += kf * (r[k - 1] - r[k])
            if k < 3:
                o[k] += kr * (r[k + 1] - r[k])
        return o
    y0 = [0.30, 0.90, 0.90, 0.90]
    both = solve_ivp(f, [0, 3e4], y0, args=(0.01, 0.10), method="LSODA",
                     rtol=RTOL, atol=ATOL).y[:, -1]
    rev = solve_ivp(f, [0, 3e4], y0, args=(0.0, 0.10), method="LSODA",
                    rtol=RTOL, atol=ATOL).y[:, -1]
    return dict(forward001_reverse010=np.round(both, 6).tolist(),
                reverse_only=np.round(rev, 6).tolist())


def run_root_kappa_independence():
    """On the forward chain kappa multiplies zero in the root equation."""
    def f(t, r, k):
        r = np.clip(r, 0, 1); o = np.zeros(4); o[0] = g(r[0], A0)
        for j in range(1, 4):
            o[j] = g(r[j], A0) + k * (r[j - 1] - r[j])
        return o
    grid = np.linspace(0, 200, 20001)
    roots = []
    for k in (0.6, 3.0, 30.0):
        s = solve_ivp(f, [0, 200], [0.30, 0.20, 0.10, 0.05], args=(k,),
                      method="LSODA", rtol=RTOL, atol=ATOL, dense_output=True)
        roots.append(s.sol(grid)[0])
    d = max(np.max(np.abs(roots[0] - roots[1])), np.max(np.abs(roots[0] - roots[2])))
    return dict(max_pointwise_root_difference=float(d))


# ----------------------------------------------------------------------------
# 2.  Root pulse: the crossing criterion is r0(tau) > a0   (Fig. 1c)
# ----------------------------------------------------------------------------
def chain_rhs(t, r, kappa, a, u=0.0, tau=0.0):
    r = np.clip(r, 0.0, 1.0)
    o = np.zeros(4)
    o[0] = g(r[0], a) + (u if t <= tau else 0.0)
    for k in range(1, 4):
        o[k] = g(r[k], a) + kappa * (r[k - 1] - r[k])
    return o


def pulse_outcome(A, tau, kappa=KAPPA_REF, a=A0, T=4000.0):
    s = solve_ivp(chain_rhs, [0, T], [0.0, 0.0, 0.0, 0.0],
                  args=(kappa, a, A, tau), method="LSODA",
                  rtol=RTOL, atol=ATOL, dense_output=True)
    return s.sol(tau)[0], s.y[3, -1] > 0.5


def run_pulse_sweep():
    rows = []
    for tau in (0.25, 0.5, 1.0, 2.0, 5.0):
        lo, hi = 1e-4, 50.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if pulse_outcome(mid, tau)[1]:
                hi = mid
            else:
                lo = mid
        Ac = 0.5 * (lo + hi)
        cell = []
        for m in (0.8, 0.99, 1.01, 1.2):
            r0tau, conv = pulse_outcome(m * Ac, tau)
            cell.append(dict(mult=m, r0_at_tau=float(r0tau), converted=bool(conv),
                             agrees=bool(conv == (r0tau > A0))))
        rows.append(dict(tau=tau, critical_amplitude=float(Ac), cells=cell))
    agree = all(c["agrees"] for row in rows for c in row["cells"])
    # boundary in the direct-set sweep
    def outcome_from_root(v):
        s = solve_ivp(chain_rhs, [0, 4000.0], [v, 0, 0, 0], args=(KAPPA_REF, A0),
                      method="LSODA", rtol=RTOL, atol=ATOL)
        return s.y[3, -1] > 0.5
    lo, hi = 0.3, 0.9
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if outcome_from_root(mid): hi = mid
        else: lo = mid
    return dict(rows=rows, all_cells_agree_with_r0_criterion=bool(agree),
                located_boundary=float(0.5 * (lo + hi)))


# ----------------------------------------------------------------------------
# 3.  Exact partial branch, kappa_c, stage-wise closed form
# ----------------------------------------------------------------------------
def low_root(a, kappa, s=1.0):
    """Smaller root of x^2 - a x + kappa s = 0, in the form that does not cancel."""
    return 2.0 * kappa * s / (a + math.sqrt(max(a * a - 4.0 * kappa * s, 0.0)))


def branch_exact(kappa, a, n=4):
    """Exact partial equilibrium with the root held at 1."""
    disc = a * a - 4.0 * kappa
    if disc < 0:
        return None
    r = [1.0, low_root(a, kappa)]
    for k in range(2, n):
        prev = r[-1]
        if prev <= 0.0:            # underflow far down a long weakly coupled chain
            r.append(0.0)
            continue
        fn = lambda x: x * (1 - x) * (x - a) + kappa * (prev - x)
        # fn(0) = kappa*prev > 0 and fn(a) = -kappa*(a - prev) < 0, so the low
        # root is bracketed on (0, a) whenever 0 < prev < a  (Supplementary Note Critical coupling)
        r.append(brentq(fn, 0.0, a, xtol=1e-17, rtol=8.9e-16, maxiter=300))
    return r


def branch_closed_form(kappa, a, n=4):
    r = [1.0]
    for k in range(1, n):
        r.append(low_root(a, kappa, r[-1]))
    return r


def run_branch():
    out = {}
    out["kappa_c_a1"] = A1 ** 2 / 4
    out["kappa_c_a0"] = A0 ** 2 / 4
    out["branch_at_0.005625"] = branch_exact(0.005625, A1) is not None
    out["branch_at_0.00563"] = branch_exact(0.00563, A1) is not None
    ex = branch_exact(0.003, A1); cf = branch_closed_form(0.003, A1)
    out["profile_kappa0.003_a1"] = ex
    out["closed_form_rel_error_r2"] = (cf[2] - ex[2]) / ex[2]
    out["closed_form_rel_error_r3"] = (cf[3] - ex[3]) / ex[3]
    out["analytic_residual_stage2"] = 0.003 * cf[2] * (cf[1] - 1.0)
    out["C_on_branch_kappa0.003"] = float(np.prod(ex))
    # residual and local stability of the exact profile
    def F(r, kappa=0.003, a=A1):
        o = [0.0]
        for k in range(1, 4):
            o.append(g(r[k], a) + kappa * (r[k - 1] - r[k]))
        return np.array(o)
    out["vector_field_residual"] = float(np.max(np.abs(F(np.array(ex)))))
    pert = np.array(ex) + np.array([0.0, 1e-4, 1e-4, 1e-4])
    y = solve_ivp(lambda t, r: F(r), [0, 5000], pert, method="LSODA",
                  rtol=RTOL, atol=ATOL).y[:, -1]
    out["returns_after_1e-4_perturbation"] = float(np.max(np.abs(y - np.array(ex))))
    # propagation boundary at depleted evidence, supracritical excursion
    def propagates(kappa):
        s = solve_ivp(chain_rhs, [0, 3e4], [0.61, 0, 0, 0], args=(kappa, A0),
                      method="LSODA", rtol=RTOL, atol=ATOL)
        return s.y[3, -1] > 0.5
    lo, hi = 0.05, 0.2
    for _ in range(60):
        m = 0.5 * (lo + hi)
        if propagates(m): hi = m
        else: lo = m
    out["propagation_boundary_a0"] = 0.5 * (lo + hi)
    return out


# ----------------------------------------------------------------------------
# 4.  Unequal coupling: min_k kappa_k, arrest depth, existence, chain length
# ----------------------------------------------------------------------------
def run_unequal():
    def final(kv, a=A0, y0=(0.61, 0, 0, 0)):
        def f(t, r):
            r = np.clip(r, 0, 1); o = np.zeros(4); o[0] = g(r[0], a)
            for k in range(1, 4):
                o[k] = g(r[k], a) + kv[k - 1] * (r[k - 1] - r[k])
            return o
        return solve_ivp(f, [0, 3e4], list(y0), method="LSODA",
                         rtol=RTOL, atol=ATOL).y[:, -1]
    bounds = []
    for stage in range(3):
        lo, hi = 0.01, 0.5
        for _ in range(60):
            m = 0.5 * (lo + hi)
            kv = [1.0, 1.0, 1.0]; kv[stage] = m
            if final(kv)[stage + 1] > 0.5: hi = m
            else: lo = m
        bounds.append(0.5 * (lo + hi))
    vectors = [[0.5, 0.05, 0.02], [0.5, 0.02, 0.05], [0.2, 0.08, 0.03],
               [0.3, 0.04, 0.07], [0.5, 0.06, 0.015], [0.2, 0.2, 0.05], [0.05, 0.2, 0.2],
               [0.2, 0.0895, 0.2], [0.2, 0.0905, 0.2], [0.0905, 0.2, 0.0895]]
    depth_ok = True
    depths = []
    for kv in vectors:
        fin = final(kv)
        depth = int(np.sum(fin[1:] > 0.5))
        first_sub = next((i for i, k in enumerate(kv) if k <= A0 ** 2 / 4), 3)
        depths.append(dict(kappa=kv, arrest_depth=depth, first_subcritical=first_sub))
        depth_ok &= (depth == first_sub)
    # branch existence is decided by kappa_1 alone
    exists = {}
    for k1 in (0.005625, 0.00563):
        for kd in (1e-4, 0.5, 10.0, 30.0):
            exists[f"k1={k1},kd={kd}"] = (A1 ** 2 - 4 * k1) >= 0
    # kappa_c is unchanged by chain length
    lens = {}
    for n in range(2, 14):
        lo, hi = 1e-4, 0.05
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if branch_exact(m, A1, n=n) is None: hi = m
            else: lo = m
        lens[n - 1] = 0.5 * (lo + hi)
    return dict(per_stage_boundaries=bounds, arrest=depths,
                arrest_depth_matches_first_subcritical=bool(depth_ok),
                existence=exists, kappa_c_by_chain_length=lens)


# ----------------------------------------------------------------------------
# 5.  Spectrum on the branch:  lambda_1 = -sqrt(a^2 - 4 kappa) (1 - r_1)
# ----------------------------------------------------------------------------
def run_spectrum():
    worst = 0.0
    rows = []
    for a in (A1, 0.30, A0):
        for kappa in np.linspace(0.02, 0.95, 10) * (a * a / 4):
            r = branch_exact(kappa, a)
            lam_num = (1 - 2 * r[1]) * (r[1] - a) + r[1] * (1 - r[1]) - kappa
            lam_cf = -math.sqrt(a * a - 4 * kappa) * (1 - r[1])
            worst = max(worst, abs(lam_num - lam_cf))
            rows.append(dict(a=a, kappa=float(kappa), lam=float(lam_cf)))
    return dict(max_abs_discrepancy=float(worst), n_points=len(rows))


# ----------------------------------------------------------------------------
# 6.  Annihilation locus and the intermediate band
# ----------------------------------------------------------------------------
def Q_star(kappa, a0=A0, a1=A1, p=P_EXP):
    x = (a0 - 2 * math.sqrt(kappa)) / (a0 - a1)
    return x ** (1.0 / p) if 0.0 <= x <= 1.0 else float("nan")


def full_rhs(t, y, kappa, s):
    r = np.clip(y[:4], 0.0, 1.0); Q = min(max(y[4], 0.0), 1.0)
    a = a_of_Q(Q); z = r[0] - a
    o = np.zeros(5); o[0] = g(r[0], a)
    for k in range(1, 4):
        o[k] = g(r[k], a) + kappa * (r[k - 1] - r[k])
    C = float(np.prod(r))
    o[4] = EPS * (chi_plus(z, s) * C * (1 - Q) - RHO * chi_minus(z, s) * Q)
    return o


def run_band(quick=False):
    out = dict(kappa_c_a0=A0 ** 2 / 4, kappa_c_a1=A1 ** 2 / 4)
    out["Q_star"] = {k: Q_star(k) for k in (0.05, 0.08)}
    runs = {}
    if quick:                       # the full-system waits are 1e6-1e9 time units
        out["full_system"] = "skipped in --quick"
        return out
    for kappa, s, T in ((0.05, S_NARROW, 4e8), (0.08, S_NARROW, 6e6), (0.08, S_WIDE, 2e9)):
        r = branch_exact(kappa, A0)
        y0 = list(r) + [0.0]

        def fold(t, y, *a_):
            return a_of_Q(min(max(y[4], 0), 1)) ** 2 - 4 * kappa
        fold.terminal = False; fold.direction = -1

        def escape(t, y, *a_):
            return y[3] - a_of_Q(min(max(y[4], 0), 1))
        escape.terminal = True; escape.direction = 1
        sol = solve_ivp(full_rhs, [0, T], y0, args=(kappa, s), method="LSODA",
                        rtol=1e-9, atol=1e-12, events=[fold, escape], max_step=T / 50)
        t_fold = float(sol.t_events[0][0]) if len(sol.t_events[0]) else float("nan")
        t_esc = float(sol.t_events[1][0]) if len(sol.t_events[1]) else float("nan")
        runs[f"kappa={kappa},s={s}"] = dict(
            t_fold=t_fold, t_escape=t_esc,
            lag_percent=100.0 * (t_esc - t_fold) / t_fold if t_fold == t_fold else None)
    out["full_system"] = runs
    return out


# ----------------------------------------------------------------------------
# 7.  Escape-time scaling and the zero-evidence-rate control
# ----------------------------------------------------------------------------
def escape_time(kappa, a, T=1e9):
    r0 = branch_exact(0.5 * a * a / 4, a)

    def f(t, r):
        r = np.clip(r, 0, 1); o = np.zeros(3)
        prev = 1.0
        for k in range(3):
            o[k] = g(r[k], a) + kappa * ((prev if k == 0 else r[k - 1]) - r[k])
        return o

    def ev(t, r):
        return r[2] - a
    ev.terminal = True; ev.direction = 1
    sol = solve_ivp(f, [0, T], r0[1:], method="LSODA", rtol=1e-11, atol=1e-14,
                    events=ev, max_step=T / 200)
    return float(sol.t_events[0][0]) if len(sol.t_events[0]) else float("nan")


def run_escape_scaling(quick=False):
    a = A1; kc = a * a / 4
    ex = np.array([0.8, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 5e-3, 2e-3, 1e-3,
                   5e-4, 2e-4, 1e-4, 5e-5, 2e-5, 1e-5])
    if quick:
        ex = ex[:10]
    t = np.array([escape_time(kc * (1 + e), a) for e in ex])
    ok = np.isfinite(t)
    lx, ly = np.log(ex[ok]), np.log(t[ok])
    local = -(np.diff(ly) / np.diff(lx))
    full = -np.polyfit(lx, ly, 1)[0]
    m = ex[ok] <= 0.05
    small = -np.polyfit(lx[m], ly[m], 1)[0] if m.sum() > 2 else float("nan")
    ctrl = {}
    for Q0 in (1.0, 0.99, 0.90, 0.70, 0.50, 0.0):
        aQ = a_of_Q(Q0); kcq = aQ * aQ / 4
        exq = np.array([0.8, 0.4, 0.2, 0.1, 0.05, 0.02, 0.01, 5e-3])
        tq = np.array([escape_time(kcq * (1 + e), aQ) for e in exq])
        good = np.isfinite(tq)
        lxq, lyq = np.log(exq[good]), np.log(tq[good])
        mq = exq[good] <= 0.05
        ctrl[Q0] = dict(a=float(aQ),
                        eps0_full=float(-np.polyfit(lxq, lyq, 1)[0]),
                        eps0_small=float(-np.polyfit(lxq[mq], lyq[mq], 1)[0]))
    return dict(excess=ex.tolist(), escape_time=t.tolist(),
                local_slope_smallest=float(local[-1]),
                fit_full_range=float(full), fit_below_5pct=float(small),
                zero_evidence_rate_control=ctrl)


# ----------------------------------------------------------------------------
# 8.  Identification from the resting profile
# ----------------------------------------------------------------------------
def run_identification(n_draws=2000, quick=False):
    if quick:
        n_draws = 400
    kappa_true, a = 0.003, A1
    r = branch_exact(kappa_true, a)
    out = dict(kappa_true=kappa_true, r=r)
    out["first_stage_exact"] = a * r[1] - r[1] ** 2
    a_two = (r[1] ** 3 - r[2] ** 2) / (r[1] ** 2 - r[2])
    out["two_ratio_a"] = a_two
    out["two_ratio_a_bias_pct"] = 100 * (a_two - a) / a
    k_two = a_two * r[1] - r[1] ** 2
    out["two_ratio_kappa_bias_pct"] = 100 * (k_two - kappa_true) / kappa_true
    for a_wrong, tag in ((0.30, "a=0.30"), (A0, "a=a0")):
        out[f"ratio_using_{tag}"] = (a_wrong * r[1] - r[1] ** 2) / kappa_true
    ah = a * 1.10
    out["ratio_10pct_threshold_error"] = (ah * r[1] - r[1] ** 2) / kappa_true
    rng = np.random.default_rng(11)
    noise = {}
    for cv in (0.01, 0.05, 0.10):
        sig = math.sqrt(math.log(1 + cv ** 2))
        r1n = r[1] * rng.lognormal(-0.5 * sig ** 2, sig, n_draws)
        r2n = r[2] * rng.lognormal(-0.5 * sig ** 2, sig, n_draws)
        k1 = a * r1n - r1n ** 2
        with np.errstate(all="ignore"):
            a2 = (r1n ** 3 - r2n ** 2) / (r1n ** 2 - r2n)
            k2 = a2 * r1n - r1n ** 2
        q = lambda v: [float(np.nanpercentile(v, p)) for p in (25, 50, 75)]
        noise[cv] = dict(first_stage=q(k1), two_ratio=q(k2))
    out["noise"] = noise
    return out


# ----------------------------------------------------------------------------
# 9.  Intermittent modulation
# ----------------------------------------------------------------------------
def modulated_escape(kbase, khigh, f_duty, period, a=A1, T=1.0):
    """Escape time from the exact partial branch under a rectangular modulation of
    kappa.  Integrated phase by phase, so the vector field is smooth on each
    interval and the discontinuity is handled exactly at the phase boundary."""
    r = np.array(branch_exact(kbase, a)[1:])

    def rhs_const(t, y, k):
        y = np.clip(y, 0.0, 1.0); o = np.zeros(3); prev = 1.0
        for j in range(3):
            o[j] = g(y[j], a) + k * ((prev if j == 0 else y[j - 1]) - y[j])
        return o

    def ev(t, y, k):
        return y[2] - a
    ev.terminal = True; ev.direction = 1

    t = 0.0
    phases = [(khigh, f_duty * period), (kbase, (1.0 - f_duty) * period)]
    guard = 0
    while t < T and guard < 200000:
        for k, dur in phases:
            if dur <= 0:
                continue
            sol = solve_ivp(rhs_const, [t, t + dur], r, args=(k,), method="LSODA",
                            rtol=1e-9, atol=1e-12, events=ev)
            if len(sol.t_events[0]):
                return float(sol.t_events[0][0])
            r = sol.y[:, -1]; t += dur
            guard += 1
            if t >= T:
                break
    return float("inf")


def run_modulation(quick=False):
    a = A1; kc = a * a / 4; kbase = 0.003
    duties = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7]
    mults = [0.5, 0.8, 1.2, 2.0, 5.0, 14.0, 30.0]
    if quick:
        duties, mults = duties[:3], mults[:4]
    t_static = escape_time(1.2 * kc, a)
    cells, agree = [], 0
    for fdc in duties:
        for m in mults:
            khigh = m * kc
            mean = fdc * khigh + (1 - fdc) * kbase
            te = modulated_escape(kbase, khigh, fdc, t_static / 50.0, a,
                                  T=60.0 * t_static)
            predicted = mean > kc
            observed = math.isfinite(te)
            # a mean equal to kappa_c is the saddle-node of the averaged field:
            # the duty-weighted criterion does not decide it
            boundary = abs(mean - kc) <= 1e-12 * kc
            agree += (predicted == observed)
            cells.append(dict(duty=fdc, mult=m, duty_weighted_mean=mean,
                              predicted=bool(predicted), observed=bool(observed),
                              boundary=bool(boundary)))
    decided = [c for c in cells if not c["boundary"]]
    return dict(static_escape_time=t_static, n_cells=len(cells),
                n_agree=int(agree), n_boundary=len(cells) - len(decided),
                n_decided=len(decided),
                n_decided_agree=sum(c["predicted"] == c["observed"] for c in decided),
                n_boundary_escape=sum(c["observed"] for c in cells if c["boundary"]),
                cells=cells)


# ----------------------------------------------------------------------------
# 10. Noise on the branch (Euler-Maruyama)
# ----------------------------------------------------------------------------
def run_noise(n_paths=500, T=2e4, dt=0.05, quick=False):
    if quick:
        n_paths, T = 60, 4e3
    a, kappa = A1, 0.003
    r = branch_exact(kappa, a)
    r1 = r[1]
    # barrier of the first-stage potential between r1 and the unstable partner
    ru = 0.5 * (a + math.sqrt(a * a - 4 * kappa))
    xs = np.linspace(r1, ru, 200001)
    fx = xs * (1 - xs) * (xs - a) + kappa * (1.0 - xs)
    V = -np.cumsum(fx) * (xs[1] - xs[0])
    barrier = float(V.max() - V[0])
    rng = np.random.default_rng(3)
    out = {}
    for sigma in (0.002, 0.008):
        nsteps = int(T / dt); left = 0; times = []
        y = np.tile(np.array(r[1:]), (n_paths, 1))
        alive = np.ones(n_paths, bool)
        for i in range(nsteps):
            prev = np.hstack([np.ones((n_paths, 1)), y[:, :2]])
            drift = y * (1 - y) * (y - a) + kappa * (prev - y)
            y = np.clip(y + dt * drift + sigma * math.sqrt(dt) *
                        rng.standard_normal(y.shape), 0.0, 1.0)
            esc = alive & (y[:, 0] > ru)
            if esc.any():
                times.extend([(i + 1) * dt] * int(esc.sum()))
                left += int(esc.sum()); alive &= ~esc
                y[~alive] = np.array(r[1:])
        out[sigma] = dict(n_paths=n_paths, n_escaped=left,
                          median_escape=float(np.median(times)) if times else None)
    return dict(barrier=barrier, r1=r1, r_unstable=ru, runs=out)


# ----------------------------------------------------------------------------
# 11. Supplementary Note Confinement: what confinement does not cover
# ----------------------------------------------------------------------------
def S_lin(x):
    return x


def S_sig(x):
    return 1.0 / (1.0 + math.exp(-(x - 0.30) / 0.05))


def additive_run(w, S, graph, y0, a=A0, T=3e4):
    """graph = 'complete' (every capacity drives every other) or 'chain'
    (capacity k receives only from k-1; the root receives nothing)."""
    def f(t, r):
        r = np.clip(r, 0.0, 1.0); o = np.zeros(4)
        for k in range(4):
            if graph == "complete":
                drive = sum(S(r[j]) for j in range(4) if j != k)
            else:
                drive = S(r[k - 1]) if k > 0 else 0.0
            o[k] = g(r[k], a) + w * (1 - r[k]) * drive
        return o
    return solve_ivp(f, [0, T], list(y0), method="LSODA",
                     rtol=RTOL, atol=ATOL).y[:, -1]


def diffusive_run(w, y0, a=A0, T=3e4, graph="complete"):
    def f(t, r):
        r = np.clip(r, 0.0, 1.0); o = np.zeros(4)
        for k in range(4):
            if graph == "complete":
                o[k] = g(r[k], a) + w * sum(r[j] - r[k] for j in range(4) if j != k)
            else:
                o[k] = g(r[k], a) + (w * (r[k - 1] - r[k]) if k > 0 else 0.0)
        return o
    return solve_ivp(f, [0, T], list(y0), method="LSODA",
                     rtol=RTOL, atol=ATOL).y[:, -1]


def bisect_weight(pred, lo, hi, n=70):
    for _ in range(n):
        m = 0.5 * (lo + hi)
        if pred(m): hi = m
        else: lo = m
    return 0.5 * (lo + hi)


def run_scope():
    out = {}
    start = [0.30] * 4
    # S8: additive coupling on the complete graph converts a sub-threshold chain
    out["additive_complete_lin_wc"] = bisect_weight(
        lambda w: additive_run(w, S_lin, "complete", start)[0] > 0.5, 0.01, 1.0)
    out["additive_complete_sig_wc"] = bisect_weight(
        lambda w: additive_run(w, S_sig, "complete", start)[0] > 0.5, 0.01, 1.0)
    out["diffusive_complete_finals"] = {
        w: np.round(diffusive_run(w, start), 6).tolist() for w in (0.1, 1.0, 10.0, 100.0)}
    # S8a: the same drive restricted to the derived chain never reaches the root
    out["additive_chain_lin_wc_r3"] = bisect_weight(
        lambda w: additive_run(w, S_lin, "chain", start)[3] > 0.5, 0.01, 5.0)
    out["additive_chain_lin_wc_r1"] = bisect_weight(
        lambda w: additive_run(w, S_lin, "chain", start)[1] > 0.5, 0.01, 5.0)
    finals = {}
    for w in (1.0, 10.0, 100.0):
        finals[w] = np.round(additive_run(w, S_lin, "chain", start), 6).tolist()
    finals["sig_from_collapsed_w100"] = np.round(
        additive_run(100.0, S_sig, "chain", [0.0] * 4), 6).tolist()
    out["additive_chain_finals"] = finals
    out["additive_chain_max_root"] = float(max(
        additive_run(w, S_lin, "chain", start)[0] for w in (0.1, 0.5, 1, 5, 20, 100)))
    out["additive_chain_C_at_w1"] = float(np.prod(np.clip(
        additive_run(1.0, S_lin, "chain", start), 0, 1)))
    # analytic checks quoted in S8
    out["symmetric_subspace_wc_lin"] = (A0 - 0.30) / 3.0
    out["symmetric_subspace_wc_sig"] = (0.30 * 0.70 * (A0 - 0.30)) / (3 * 0.70 * 0.5)
    # S9: lowering the threshold converts with no input and no coupling change
    out["threshold_sweep"] = {
        a: np.round(diffusive_run(KAPPA_REF, start, a=a, graph="chain"), 6).tolist()
        for a in (0.60, 0.40, 0.30, 0.25)}
    # S10: a crossing at the root propagates only under supercritical coupling
    out["S10"] = {k: np.round(solve_ivp(chain_rhs, [0, 3e4], [0.61, 0, 0, 0],
                                        args=(k, A0), method="LSODA",
                                        rtol=RTOL, atol=ATOL).y[:, -1], 4).tolist()
                  for k in (0.6, 0.2, 0.095, 0.085, 0.05, 0.01)}
    return out


# ----------------------------------------------------------------------------
# 12. The collapse criterion, the dual of kappa_c
# ----------------------------------------------------------------------------
def collapse_final(kappa, a, T=1e5):
    def f(t, r):
        r = np.clip(r, 0.0, 1.0); o = np.zeros(3); prev = 0.0
        for k in range(3):
            o[k] = g(r[k], a) + kappa * ((prev if k == 0 else r[k - 1]) - r[k])
        return o
    return solve_ivp(f, [0, T], [1.0, 1.0, 1.0], method="LSODA",
                     rtol=1e-11, atol=1e-14).y[:, -1]


# ----------------------------------------------------------------------------
# 13. Checks added in v2
#     Theorem 3 initial condition, Proposition 7(ii) passage time, and the
#     exact two-stage inversion of Proposition 8 with its conditioning.
# ----------------------------------------------------------------------------
def run_withdrawal():
    """Corollary 1 (withdrawal criterion).  An arrested stage x with its
    predecessor at 1 and a frozen threshold a obeys
        dx/dt = (1 - x) (x^2 - a x + kappa(t)).
    From the low rest point x- of kappa_off < a^2/4 the coupling is held at
    kappa_on > a^2/4 for a time T and then returned to kappa_off.  The stage
    keeps its gain if and only if T exceeds the time T* taken to reach the
    unstable rest point x+ of kappa_off."""
    from scipy.integrate import quad
    a, k_off, k_on = A0, 0.05, 0.13
    D = math.sqrt(a * a - 4.0 * k_off)
    x_minus, x_plus = 0.5 * (a - D), 0.5 * (a + D)
    T_star, _ = quad(lambda x: 1.0 / ((1.0 - x) * (x * x - a * x + k_on)),
                     x_minus, x_plus, epsabs=1e-13, epsrel=1e-13)
    field = lambda k: (lambda t, x: (1.0 - x) * (x * x - a * x + k))
    out = dict(a=a, kappa_off=k_off, kappa_on=k_on, fold=a * a / 4.0,
               x_minus=x_minus, x_plus=x_plus, T_star=float(T_star))
    for T in (8.0, 12.0):
        on = solve_ivp(field(k_on), (0.0, T), [x_minus], rtol=1e-11, atol=1e-13)
        xT = float(on.y[0, -1])
        off = solve_ivp(field(k_off), (0.0, 5.0e3), [xT], rtol=1e-10, atol=1e-12)
        out["x_at_T%g" % T] = xT
        out["x_final_T%g" % T] = float(off.y[0, -1])
    # threshold fall that would match the initial velocity increment of the
    # coupling increase at x = x-:  delta_a = (k_on - k_off) / x-
    out["delta_a_to_match_initial_velocity"] = (k_on - k_off) / x_minus
    print("      T* = %.4f; T = 8: x = %.4f -> %.4f; T = 12: x = %.4f -> %.4f"
          % (T_star, out["x_at_T8"], out["x_final_T8"], out["x_at_T12"], out["x_final_T12"]))
    return out



def run_withdrawal_curves(n_T=81, n_k=60):
    """Fig. 4.  The withdrawal criterion of Corollary 1 as curves, for an
    arrested stage at consolidated evidence (a = a1), the configuration (C2).

    (a) trajectories of the arrested stage for a raised coupling held for two
        durations, one below and one above T*, and then returned to its
        untreated value;
    (b) the state long after withdrawal against T, for three raised values;
    (c) the critical duration T* against the raised value.
    The untreated coupling 0.003125 lies below a1^2/4 = 0.005625, so the stage
    is arrested for good off treatment, with rest level x- = 0.025."""
    from scipy.integrate import quad
    a, k_off, k_ref = A1, 0.003125, 0.008125
    T_short, T_long = 25.0, 45.0
    D = math.sqrt(a * a - 4.0 * k_off)
    x_minus, x_plus = 0.5 * (a - D), 0.5 * (a + D)
    field = lambda k: (lambda t, x: (1.0 - x) * (x * x - a * x + k))

    def t_star(k_on):
        return float(quad(lambda x: 1.0 / ((1.0 - x) * (x * x - a * x + k_on)),
                          x_minus, x_plus, epsabs=1e-13, epsrel=1e-13)[0])

    def state_at(k_on, T):
        return float(solve_ivp(field(k_on), (0.0, T), [x_minus], rtol=1e-11, atol=1e-13).y[0, -1])

    def final_state(k_on, T):
        off = solve_ivp(field(k_off), (0.0, 2.0e4), [state_at(k_on, T)], rtol=1e-10, atol=1e-12)
        return float(off.y[0, -1])

    def trajectory(k_on, T, t):
        on = solve_ivp(field(k_on), (0.0, T), [x_minus], rtol=1e-11, atol=1e-13, t_eval=t[t <= T])
        off = solve_ivp(field(k_off), (T, float(t[-1])), [state_at(k_on, T)], rtol=1e-11, atol=1e-13,
                        t_eval=t[t > T])
        return [float(v) for v in on.y[0]] + [float(v) for v in off.y[0]]

    t = np.linspace(0.0, 100.0, 801)
    traj = dict(t=[float(v) for v in t], T_short=T_short, T_long=T_long,
                short=trajectory(k_ref, T_short, t), long=trajectory(k_ref, T_long, t))

    durations = np.linspace(0.0, 80.0, n_T)
    outcome = {"T": [float(v) for v in durations], "curves": {}, "T_star": {}}
    for k_on in (0.007, k_ref, 0.011):
        finals = [x_minus if T == 0.0 else final_state(k_on, float(T)) for T in durations]
        outcome["curves"]["%g" % k_on] = [float(v) for v in finals]
        outcome["T_star"]["%g" % k_on] = t_star(k_on)

    fold = a * a / 4.0
    ks = fold + (0.02 - fold) * np.linspace(0.0, 1.0, n_k + 1)[1:] ** 2
    crit = {"kappa_on": [float(v) for v in ks], "T_star": [t_star(float(v)) for v in ks]}
    out = dict(a=a, kappa_off=k_off, kappa_on=k_ref, x_minus=x_minus, x_plus=x_plus, fold=fold,
               T_star=t_star(k_ref),
               x_at_T_short=state_at(k_ref, T_short), x_final_T_short=final_state(k_ref, T_short),
               x_at_T_long=state_at(k_ref, T_long), x_final_T_long=final_state(k_ref, T_long),
               trajectories=traj, outcome=outcome, critical=crit)
    print("      consolidated evidence: T* = %.2f; T = %g: x = %.3f -> %.3f; T = %g: x = %.3f -> %.3f"
          % (out["T_star"], T_short, out["x_at_T_short"], out["x_final_T_short"],
             T_long, out["x_at_T_long"], out["x_final_T_long"]))
    return out


def run_coupling_identification():
    """Evaluate intervention increments by subtracting the baseline vector field."""
    baseline_a = 0.60
    baseline_coupling = 0.05
    coupling_increase = 0.08
    threshold_drop = 0.10
    direct_input = 0.010
    x = 0.10
    s_low, s_high = 0.50, 1.00

    def increment(stage, predecessor, coupling_change, threshold_change, drive):
        baseline = (stage * (1 - stage) * (stage - baseline_a)
                    + baseline_coupling * (predecessor - stage))
        treated = (stage * (1 - stage) * (stage - (baseline_a - threshold_change))
                   + (baseline_coupling + coupling_change) * (predecessor - stage)
                   + drive)
        return treated - baseline

    low = increment(x, s_low, coupling_increase, threshold_drop, direct_input)
    high = increment(x, s_high, coupling_increase, threshold_drop, direct_input)
    span = s_high - s_low
    contrast = high - low
    threshold_difference_bound = 0.10
    input_difference_bound = 0.002
    rival_bound = threshold_difference_bound * x * (1 - x) + input_difference_bound
    lower_bound = (contrast - rival_bound) / span
    saturating_drive = low - lower_bound * (s_low - x)
    sharp_low = increment(x, s_low, lower_bound, 0.0, saturating_drive)
    sharp_high = increment(x, s_high, lower_bound, threshold_difference_bound,
                           saturating_drive + input_difference_bound)

    x_third, s_third = 0.25, 0.75
    third = increment(x_third, s_third, coupling_increase, threshold_drop, direct_input)
    design = [[s_low - x, x * (1 - x), 1],
              [s_high - x, x * (1 - x), 1],
              [s_third - x_third, x_third * (1 - x_third), 1]]
    recovered = np.linalg.solve(design, [low, high, third])
    return dict(low=low, high=high, contrast=contrast, exact_coupling=contrast / span,
                rival_bound=rival_bound, lower_bound=lower_bound, third=third,
                recovered_parameters=recovered.tolist(),
                sharp_bound_error=max(abs(sharp_low - low), abs(sharp_high - high)))


def run_review_additions():
    out = {}
    # (a) Theorem 3 / Remark 1: at subcritical coupling a stage started above
    #     its unstable rest point recovers; started below it, it does not.
    a, kappa = A0, 0.01
    disc = a * a - 4.0 * kappa
    r_plus = 0.5 * (a + math.sqrt(disc)); r_minus = 0.5 * (a - math.sqrt(disc))
    out["remark2_kappa"] = kappa; out["remark2_r_plus"] = r_plus; out["remark2_r_minus"] = r_minus
    def final(start):
        y0 = [1.0] + [start] * 3
        s = solve_ivp(chain_rhs, [0, 2.0e4], y0, args=(kappa, a), method="LSODA",
                      rtol=1e-10, atol=1e-13)
        return np.round(s.y[:, -1], 6).tolist()
    out["remark2_final_from_0.59"] = final(0.59)   # above r_plus: stage 1 recovers, stage 2 arrests
    out["remark2_final_from_0.57"] = final(0.57)   # below r_plus: nothing recovers
    out["remark2_final_from_0.00"] = final(0.00)   # collapsed start of Theorem 3
    # (b) Proposition 7(ii): passage time of the first stage through the fold,
    #     root held at 1, from r1 = 0 to r1 = a, against pi / ((1 - a/2) sqrt(delta)).
    a = A1; kc = a * a / 4
    rows = []
    for delta in (1e-4, 1e-5, 1e-6):
        k = kc + delta
        ev = lambda t, y: y[0] - a
        ev.terminal = True
        s = solve_ivp(lambda t, y: [(1.0 - y[0]) * (y[0] ** 2 - a * y[0] + k)],
                      [0, 1e9], [0.0], events=ev, method="LSODA", rtol=1e-10, atol=1e-13)
        T = float(s.t_events[0][0]); pred = math.pi / ((1.0 - a / 2) * math.sqrt(delta))
        rows.append(dict(delta=delta, T=T, predicted=pred, ratio=T / pred, excess_time=T - pred))
    out["passage_time"] = rows
    # (c) Proposition 8: exact two-stage inversion on the true branch (equal
    #     coupling), its recovered threshold, and its sensitivity to 1% errors.
    kappa = 0.003
    r = branch_exact(kappa, a)
    r1, r2 = r[1], r[2]
    def a_two_stage(r1, r2):
        return (r1 ** 2 * (r1 - r2) - r2 ** 2 * (1 - r2)) / (r1 * (r1 - r2) - r2 * (1 - r2))
    a_rec = a_two_stage(r1, r2)
    out["two_stage_recovered_a"] = a_rec
    out["two_stage_recovered_kappa"] = a_rec * r1 - r1 ** 2
    def rel(x, ref): return (x - ref) / ref
    a_e = a_two_stage(r1, r2 * 1.01)
    out["two_stage_sens_r2_1pct_a"] = rel(a_e, a); out["two_stage_sens_r2_1pct_kappa"] = rel(a_e * r1 - r1 ** 2, kappa)
    r1e = r1 * 1.01; a_e = a_two_stage(r1e, r2)
    out["two_stage_sens_r1_1pct_a"] = rel(a_e, a); out["two_stage_sens_r1_1pct_kappa"] = rel(a_e * r1e - r1e ** 2, kappa)
    out["first_stage_sens_r1_1pct_kappa"] = rel(a * r1e - r1e ** 2, kappa)
    return out


def run_v36_additions(quick=False):
    """Section 17: computations added in v3.6.0."""
    out = {}
    # Table 2, prediction 1.  Same threshold, coupling, pulse duration and start;
    # only the amplitude differs.  Depth is the same from a collapsed downstream
    # start and need not be from any other.
    def after_pulse(A, y0, tau=0.5, kappa=0.085):
        rhs = lambda t, r, u: chain_rhs(t, r, kappa, A0) + np.array([u, 0.0, 0.0, 0.0])
        on = solve_ivp(rhs, [0, tau], y0, args=(A,), method="LSODA", rtol=RTOL, atol=ATOL)
        off = solve_ivp(rhs, [0, 1000.0], on.y[:, -1], args=(0.0,), method="LSODA",
                        rtol=RTOL, atol=ATOL)
        return dict(r0_at_tau=float(on.y[0, -1]), final=off.y[:, -1].tolist())
    out["amplitude"] = {f"r1(0)={r1},A={A}": after_pulse(A, [0.5, r1, 0.0, 0.0])
                        for r1 in (0.0, 0.5) for A in (0.25, 0.50)}
    # Lemma 1: field bound on [0, theta], admissible eta, crossing time at eta = mu/(2 kappa)
    rows = []
    theta = 0.9
    for kappa in (0.0901, 0.095, 0.12, 0.20):
        f = lambda x: (1 - x) * (x * x - A0 * x + kappa)
        crit = [z.real for z in np.roots([-3.0, 2 * (1 + A0), -(A0 + kappa)])
                if abs(z.imag) < 1e-12 and 0 < z.real < theta]
        mu = min(f(x) for x in [0.0, theta] + crit)
        T, _ = quad(lambda x: 1.0 / (f(x) - mu / 2), 0.0, A0, limit=400,
                    points=[A0 / 2])
        rows.append(dict(kappa=kappa, mu=float(mu), eta_max=float(mu / kappa),
                         crossing_time=float(T), bound=float(theta / (mu / 2))))
    out["lemma1"] = rows
    # Proposition 9(iii)(a): the fall that would move the rest point from x0 to x1
    # at fixed coupling puts x1 on the low branch only if x1^2 < kappa_1.
    a, k1, x0 = A0, 0.05, 0.10
    rows = []
    for x1 in (0.15, 0.25):
        fall = (x1 - x0) * (a - x0 - x1) / x1
        rows.append(dict(x1=x1, fall=fall, low_root=low_root(a - fall, k1),
                         on_low_branch=bool(x1 * x1 < k1)))
    out["threshold_fall"] = rows
    # fixed threshold against the full system at kappa = 0.085
    s = solve_ivp(full_rhs, [0, 3e4], [0.61, 0, 0, 0, 0], args=(0.085, S_NARROW),
                  method="LSODA", rtol=RTOL, atol=ATOL).y[:, -1]
    out["full_vs_fixed"] = dict(full=s.tolist(), fixed_r1=branch_exact(0.085, A0)[1])
    # confined regime, full system, kappa = 0.003 < a1^2/4
    y0 = branch_exact(0.003, A0) + [0.0]
    s = solve_ivp(full_rhs, [0, 5e10], y0, args=(0.003, S_NARROW), method="LSODA",
                  rtol=RTOL, atol=1e-16).y[:, -1]
    out["confined"] = dict(r1_start=y0[1], r1_end=float(s[1]), Q_end=float(s[4]),
                           r1_at_full_evidence=branch_exact(0.003, A1)[1])
    # stage-wise completion in the intermediate band, one coupling per stage
    def rhs(t, y, kv):
        r = np.clip(y[:4], 0.0, 1.0); Q = min(max(y[4], 0.0), 1.0)
        aq = a_of_Q(Q); z = r[0] - aq
        o = np.zeros(5); o[0] = g(r[0], aq)
        for k in range(1, 4):
            o[k] = g(r[k], aq) + kv[k - 1] * (r[k - 1] - r[k])
        o[4] = EPS * (chi_plus(z, S_NARROW) * float(np.prod(r)) * (1 - Q)
                      - RHO * chi_minus(z, S_NARROW) * Q)
        return o
    rows = []
    for kv in ([0.05, 0.05, 0.05], [0.08, 0.05, 0.03], [0.03, 0.05, 0.08],
               [0.05, 0.02, 0.08], [0.08, 0.08, 0.02]):
        r = [1.0, low_root(A0, kv[0])]
        for k in kv[1:]:
            prev = r[-1]
            r.append(brentq(lambda x: x * (1 - x) * (x - A0) + k * (prev - x),
                            0.0, A0, xtol=1e-17, rtol=8.9e-16))
        evs = []
        for j in (1, 2, 3):
            def ev(t, y, kv_, j=j):
                return y[j] - a_of_Q(min(max(y[4], 0.0), 1.0))
            ev.direction = 1; ev.terminal = (j == 3); evs.append(ev)
        s = solve_ivp(rhs, [0, 1e12], r + [0.0], args=(kv,), method="LSODA",
                      rtol=RTOL, atol=1e-14, events=evs)
        T = [float(e[0]) for e in s.t_events]; Q = [float(y[0][4]) for y in s.y_events]
        level = np.maximum.accumulate([Q_star(k) for k in kv])
        rows.append(dict(kappa=kv, time=T, Q=Q, running_max_Q_star=level.tolist(),
                         excess=(np.array(Q) - level).tolist(),
                         gap_percent=[100 * (T[i + 1] - T[i]) / T[i] for i in (0, 1)]))
    out["stagewise"] = rows
    # the root boundary with no input, at three couplings
    bounds = {}
    for kappa in (0.05, 0.2, KAPPA_REF):
        def root_recovers(v):
            return solve_ivp(chain_rhs, [0, 4000.0], [v, 0, 0, 0], args=(kappa, A0),
                             method="LSODA", rtol=RTOL, atol=ATOL).y[0, -1] > 0.5
        lo, hi = 0.3, 0.9
        for _ in range(60):
            m = 0.5 * (lo + hi)
            if root_recovers(m): hi = m
            else: lo = m
        bounds[kappa] = 0.5 * (lo + hi)
    out["root_boundary"] = bounds
    # additive drive along the chain from the fully collapsed corner at w = 100
    out["additive_collapsed"] = {
        name: additive_run(100.0, S, "chain", [0.0] * 4).tolist()
        for name, S in (("linear", S_lin), ("sigmoidal", S_sig))}
    # two reports that may include overlapping patients
    from scipy import stats
    names = ("Tibrewal 2010", "Narayanaswamy 2012")
    rows = [r for r in BOT_T1 if r[1] >= MIN_N and r[3] and r[4] is not None]
    out["overlap"] = {}
    for drop in names:
        kept = [r for r in rows if r[0] != drop]
        lr = stats.linregress(np.log([r[2] for r in kept]), [r[4] / r[3] for r in kept])
        out["overlap"][drop] = dict(n=len(kept), slope=float(lr.slope), p=float(lr.pvalue))
    return out


# ----------------------------------------------------------------------------
# 18. Structural robustness (Proposition 10, Supplementary Note "Structural
#     robustness", Supplementary Fig. S3)
# ----------------------------------------------------------------------------
# The cubic law g(r) = r(1 - r)(r - a) is one member of a class: any kinetics f
# with f(0) = f(a) = f(1) = 0, f < 0 on (0, a) and f > 0 on (a, 1).  For that
# class the critical coupling behind a recovered predecessor is
#       kappa_c(f) = max over 0 <= x <= a of  -f(x) / (1 - x),
# which is a^2/4 for the cubic.  Four kinetics are used, each with a closed form.
QUARTIC_B = 3.0


def kin_cubic(x, a):
    return x * (1 - x) * (x - a)


def kin_quartic(x, a):
    """Skewed polynomial x(1 - x)(x - a)(1 + b x), b = 3."""
    return x * (1 - x) * (x - a) * (1 + QUARTIC_B * x)


def kin_hill(x, a):
    """Rational (Hill, exponent 2): S(x) - x with S(x) = (1 + a) x^2 / (a + x^2)."""
    return x * (1 - x) * (x - a) / (a + x * x)


def kin_pwl(x, a):
    """Continuous piecewise-linear law: -x, then x - a, then 1 - x."""
    return np.maximum(-x, np.minimum(x - a, 1 - x))


KINETICS = {"cubic": kin_cubic, "skewed quartic": kin_quartic,
            "Hill": kin_hill, "piecewise linear": kin_pwl}


def kappa_c_closed(name, a):
    """Closed form of max over [0, a] of -f(x)/(1 - x), with its maximiser."""
    if name == "cubic":
        xs = a / 2
        return a * a / 4, xs
    if name == "skewed quartic":
        b = QUARTIC_B
        xs = ((2 * a * b - 2) + math.sqrt((2 * a * b - 2) ** 2 + 12 * a * b)) / (6 * b)
        return xs * (a - xs) * (1 + b * xs), xs
    if name == "Hill":
        xs = math.sqrt(1 + a) - 1
        return xs * (a - xs) / (a + xs * xs), xs
    if name == "piecewise linear":
        return a / (2 - a), a / 2
    raise KeyError(name)


def kappa_c_numeric(f, a, n=400001):
    x = np.linspace(0.0, a, n)
    h = -f(x, a) / (1 - x)
    i = int(np.argmax(h))
    return float(h[i]), float(x[i])


def low_rest_point(f, a, kappa, xs):
    """Smallest root of f(x) + kappa (1 - x) on [0, xs] (exists for kappa <= kappa_c)."""
    F = lambda x: float(f(np.float64(x), a)) + kappa * (1 - x)
    return brentq(F, 0.0, xs, xtol=1e-15, rtol=1e-14)


def stage_final(f, a, kappa, x0=0.0, T=4e5):
    """One stage behind a predecessor held at 1."""
    rhs = lambda t, y: [float(f(np.float64(y[0]), a)) + kappa * (1 - y[0])]
    sol = solve_ivp(rhs, [0, T], [x0], method="LSODA", rtol=1e-10, atol=1e-13)
    return float(sol.y[0, -1])


def general_chain_final(f, a, kappas, T=2e5):
    """Root held at 1, stages 1..N started collapsed, coupling kappas[k-1] into stage k."""
    kap = np.asarray(kappas, float)
    def rhs(t, r):
        prev = np.concatenate(([1.0], r[:-1]))
        return f(r, a) + kap * (prev - r)
    sol = solve_ivp(rhs, [0, T], np.zeros(len(kap)), method="LSODA", rtol=1e-10, atol=1e-13)
    return sol.y[:, -1]


def general_escape_time(f, a, kappa, T=1e9):
    rhs = lambda t, y: [float(f(np.float64(y[0]), a)) + kappa * (1 - y[0])]
    ev = lambda t, y: y[0] - a
    ev.terminal = True; ev.direction = 1
    sol = solve_ivp(rhs, [0, T], [0.0], method="LSODA", rtol=1e-11, atol=1e-14, events=ev)
    return float(sol.t_events[0][0]) if len(sol.t_events[0]) else float("nan")


def run_structural_robustness(quick=False, seed=20261223):
    out = {"quartic_b": QUARTIC_B}
    names = list(KINETICS)
    # (a) critical coupling: closed form against the numerical maximum, at a1 and a0
    out["kappa_c"] = {}
    for nm in names:
        f = KINETICS[nm]; row = {}
        for a in (A1, A0):
            kc, xs = kappa_c_closed(nm, a)
            kn, xn = kappa_c_numeric(f, a)
            row[f"{a}"] = dict(closed=kc, argmax=xs, numeric=kn, argmax_numeric=xn)
        row["ratio_a0_over_a1"] = row[f"{A0}"]["closed"] / row[f"{A1}"]["closed"]
        grid = np.linspace(A1, A0, 91)
        kcs = [kappa_c_closed(nm, float(a))[0] for a in grid]
        row["increasing_in_a"] = bool(np.all(np.diff(kcs) > 0))
        out["kappa_c"][nm] = row
        print("  %-17s kappa_c(a1) = %.6f  kappa_c(a0) = %.6f  ratio %.2f"
              % (nm, row[f"{A1}"]["closed"], row[f"{A0}"]["closed"], row["ratio_a0_over_a1"]))
    # shape curves for the figure
    xg = np.linspace(0.0, A1, 301)
    out["shape"] = dict(x=xg.tolist(),
                        h={nm: (-KINETICS[nm](xg, A1) / (1 - xg)).tolist() for nm in names})
    # (b) the stage behind a recovered predecessor: sweep of kappa / kappa_c
    mults = np.round(np.concatenate([np.linspace(0.5, 0.95, 10), [0.98, 0.99, 1.01, 1.02],
                                     np.linspace(1.05, 1.5, 10)]), 4)
    out["sweep"] = dict(mult=mults.tolist(), final={}, low_root={})
    for nm in names:
        f = KINETICS[nm]; kc, xs = kappa_c_closed(nm, A1)
        out["sweep"]["final"][nm] = [stage_final(f, A1, m * kc) for m in mults]
        out["sweep"]["low_root"][nm] = [low_rest_point(f, A1, m * kc, xs) if m < 1 else float("nan")
                                        for m in mults]
    # (c) chains of N stages: all supercritical, and one subcritical stage at m
    out["chains"] = {}
    for nm in names:
        f = KINETICS[nm]; kc, xs = kappa_c_closed(nm, A1)
        rows = []
        for N in ((2, 4, 16) if quick else (2, 4, 8, 16)):
            m = N // 2 + 1
            kap = np.full(N, 1.5 * kc)
            full = general_chain_final(f, A1, kap)
            kap[m - 1] = 0.8 * kc
            part = general_chain_final(f, A1, kap)
            rows.append(dict(N=N, m=m, all_supercritical_min=float(full.min()),
                             before_min=float(part[:m - 1].min()),
                             at_m=float(part[m - 1]),
                             bound=low_rest_point(f, A1, 0.8 * kc, xs),
                             after_max=float(part[m:].max()) if m < N else float("nan"),
                             profile=part.tolist()))
        out["chains"][nm] = rows
    # (d) confinement: mixed kinetics, a threshold per unit, two coupling forms
    rng = np.random.default_rng(seed)
    fams = ["chain", "symmetric", "reverse", "general"]
    n_graphs = 60 if quick else 240
    worst = 0.0; reached = 0; examples = []
    design_counts = {fam: {"linear": 0, "saturating": 0} for fam in fams}
    for i in range(n_graphs):
        n = int(rng.integers(3, 31))
        family = fams[i % 4]
        W = draw_weights(rng, n, family)
        if (np.any(np.diag(W)) or
                (family == "chain" and np.any(W != np.diag(np.diag(W, -1), -1))) or
                (family == "reverse" and np.any(np.tril(W))) or
                (family == "symmetric" and not np.array_equal(W, W.T))):
            raise ValueError(f"Unexpected weight matrix for {family}")
        a_k = rng.uniform(0.2, 0.8, n)
        kin = rng.integers(0, 4, n)
        form = "linear" if (i // 4) % 2 == 0 else "saturating"
        design_counts[family][form] += 1
        y0 = rng.uniform(0.0, 0.999, n) * a_k.min()
        def rhs(t, r, W=W, a_k=a_k, kin=kin, form=form):
            d = np.empty_like(r)
            for k in range(len(r)):
                d[k] = float(list(KINETICS.values())[kin[k]](np.float64(r[k]), a_k[k]))
            diff = r[None, :] - r[:, None]
            if form == "saturating":
                diff = np.tanh(3.0 * diff)
            return d + (W * diff).sum(axis=1)
        tt = np.concatenate(([0.0], np.geomspace(0.01, 400.0, 240)))
        sol = solve_ivp(rhs, [0, 400.0], y0, method="LSODA", rtol=1e-10, atol=1e-13, t_eval=tt)
        if not sol.success or sol.t.size != tt.size:
            raise RuntimeError(sol.message)
        M = sol.y.max(axis=0)
        worst = max(worst, float(np.max(np.diff(M))))
        reached += int(np.any(M >= a_k.min()))
        if i < 8:
            examples.append(dict(n=n, family=fams[i % 4], form=form, t=tt.tolist(),
                                 max_over_min_a=(M / a_k.min()).tolist()))
    if not quick and any(c != 30 for counts in design_counts.values() for c in counts.values()):
        raise RuntimeError("Unbalanced structural robustness design")
    out["confinement"] = dict(n_graphs=n_graphs, largest_rise=worst, n_reached=reached,
                              design_counts=design_counts,
                              examples=examples)
    print("  confinement, mixed kinetics: %d graphs, %d reached the threshold, largest rise %.1e"
          % (n_graphs, reached, worst))
    # (d2) directed acyclic graphs: a unit all of whose predecessors recover follows
    #      if and only if its total incoming weight exceeds kappa_c(f)
    n_dags = 40 if quick else 120
    tally = dict(n_dags=n_dags, recover_predicted=0, recover_observed=0,
                 arrest_predicted=0, arrest_within_bound=0, undecided=0,
                 undecided_near_one=0, undecided_above_threshold=0,
                 undecided_directly_mixed=0, directly_mixed_near_one=0,
                 all_supercritical=0, all_supercritical_near_one=0,
                 undecided_with_subcritical_ancestor=0)
    for i in range(n_dags):
        nm = names[i % 4]; f = KINETICS[nm]; kc, xs = kappa_c_closed(nm, A1)
        n = int(rng.integers(5, 13))
        W = np.zeros((n, n))                      # W[k, j]: weight of edge j -> k, j < k
        for k in range(1, n):
            preds = rng.choice(k, size=int(rng.integers(1, min(k, 3) + 1)), replace=False)
            tot = (0.8 if rng.random() < 0.3 else 1.5) * kc
            share = rng.dirichlet(np.ones(len(preds)))
            W[k, preds] = tot * share
        def rhs(t, r, W=W, f=f):
            full = np.concatenate(([1.0], r))
            return f(r, A1) + (W[1:] * (full[None, :] - r[:, None])).sum(axis=1)
        sol = solve_ivp(rhs, [0, 3e5], np.zeros(n - 1), method="LSODA", rtol=1e-10, atol=1e-13)
        if not sol.success:
            raise RuntimeError(sol.message)
        fin = np.concatenate(([1.0], sol.y[:, -1]))
        peak = np.concatenate(([1.0], sol.y.max(axis=1)))
        state = {0: ("R", 1.0)}
        clear = {0: True}      # Corollary 4: the unit and every non-source ancestor supercritical
        for k in range(1, n):
            preds = np.nonzero(W[k])[0]; tot = W[k].sum()
            clear[k] = bool(tot > kc) and all(clear[j] for j in preds)
            if clear[k]:
                tally["all_supercritical"] += 1
                tally["all_supercritical_near_one"] += int(fin[k] > 1 - 1e-6)
            kinds = [state[j][0] for j in preds]
            if tot <= kc:
                state[k] = ("S", low_rest_point(f, A1, tot, xs))
            elif all(q == "R" for q in kinds):
                state[k] = ("R", 1.0)
            elif all(q == "S" for q in kinds):
                state[k] = ("S", max(state[j][1] for j in preds))
            else:
                state[k] = ("U", float("nan"))
            kind, bound = state[k]
            if kind == "R":
                tally["recover_predicted"] += 1; tally["recover_observed"] += int(fin[k] > 1 - 1e-6)
            elif kind == "S":
                tally["arrest_predicted"] += 1
                tally["arrest_within_bound"] += int(peak[k] <= bound + 1e-9)
            else:
                tally["undecided"] += 1
                tally["undecided_with_subcritical_ancestor"] += int(not clear[k])
                near_one = int(fin[k] > 1 - 1e-6)
                tally["undecided_near_one"] += near_one
                tally["undecided_above_threshold"] += int(fin[k] > A1)
                if "R" in kinds and "S" in kinds:
                    tally["undecided_directly_mixed"] += 1
                    tally["directly_mixed_near_one"] += near_one
    out["dags"] = tally
    print("  directed acyclic graphs: %(n_dags)d graphs; recover %(recover_observed)d/%(recover_predicted)d, "
          "arrest within bound %(arrest_within_bound)d/%(arrest_predicted)d, undecided %(undecided)d "
          "(of which above threshold %(undecided_above_threshold)d, near 1 at endpoint %(undecided_near_one)d)" % tally)
    # (e) outside the class: an additive drive converts a sub-threshold symmetric state
    out["additive"] = {}
    for nm in names:
        f = KINETICS[nm]; x0 = 0.9 * A0; n = 4
        w_star = -float(f(np.float64(x0), A0)) / ((n - 1) * x0)
        fin = {}
        for mult in (0.9, 1.1):
            rhs = lambda t, r, w=mult * w_star: f(r, A0) + w * (r.sum() - r)
            ev = lambda t, r: r.max() - 0.999
            ev.terminal = True
            sol = solve_ivp(rhs, [0, 5e4], np.full(n, x0), method="LSODA", rtol=1e-10,
                            atol=1e-13, events=ev)
            fin[f"{mult}"] = float(sol.y[:, -1].max())
        out["additive"][nm] = dict(w_star=w_star, final_max=fin)
    # (f) the ceiling of Theorem 4(ii) for a threshold that falls from a0 to a1
    out["ceiling"] = {}
    for nm in names:
        f = KINETICS[nm]; kc, xs = kappa_c_closed(nm, A1)
        km = 0.8 * kc; xi = low_rest_point(f, A1, km, xs)
        worst_x = 0.0
        for T_fall in (50.0, 500.0, 5000.0):
            a_t = lambda t: A1 + (A0 - A1) * math.exp(-t / T_fall)
            rhs = lambda t, y: [float(f(np.float64(y[0]), a_t(t))) + km * (1 - y[0])]
            sol = solve_ivp(rhs, [0, 40 * T_fall + 2e4], [0.0], method="LSODA",
                            rtol=1e-10, atol=1e-14)
            worst_x = max(worst_x, float(sol.y[0].max()))
        out["ceiling"][nm] = dict(kappa_m=km, xi=xi, max_reached=worst_x)
    # (g) passage through the fold: square-root law at a smooth maximum,
    #     logarithmic at the kink of the piecewise-linear law
    deltas = np.array([1e-2, 1e-3, 1e-4] if quick else [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5])
    out["escape"] = {}
    for nm in names:
        f = KINETICS[nm]; kc, xs = kappa_c_closed(nm, A1)
        T = [general_escape_time(f, A1, kc * (1 + d)) for d in deltas]
        row = dict(rel_excess=deltas.tolist(), T=T)
        if nm == "piecewise linear":
            sl = np.polyfit(np.log(1 / (kc * deltas)), T, 1)
            row["log_slope"] = float(sl[0]); row["log_slope_predicted"] = 2 / (1 - kc * kc)
        else:
            sl = np.polyfit(np.log(deltas[-3:]), np.log(T[-3:]), 1)
            row["exponent"] = float(sl[0])
        out["escape"][nm] = row
    return out


def run_collapse():
    out = {}
    for a in (A0, A1):
        formula = (1 - a) ** 2 / 4
        b = bisect_weight(lambda k: collapse_final(k, a)[0] < 0.5, 1e-4, 1.0)
        out[a] = dict(formula=formula, bisected=b,
                      at_099=np.round(collapse_final(0.99 * formula, a), 4).tolist(),
                      at_101=np.round(collapse_final(1.01 * formula, a), 4).tolist())
    xs = np.linspace(0, 1, 2000001)
    out["max_g_over_x_at_a1"] = float(np.max((1 - xs) * (xs - A1)))
    out["window_at_a0"] = [(1 - A0) ** 2 / 4, A0 ** 2 / 4]
    out["ratio_at_a1"] = ((1 - A1) ** 2 / 4) / (A1 ** 2 / 4)
    return out



# ============================================================================
#  PART II.  Additional runs needed only by the figures
# ============================================================================

def run_confinement_examples(seed=20260814):
    """One representative trajectory per graph family, for Fig. 1b."""
    rng = np.random.default_rng(seed)
    fams = [("chain", "feedforward chain"), ("symmetric", "symmetric"),
            ("reverse", "reverse only"), ("general", "general directed")]
    t = np.linspace(0.0, 120.0, 1201)
    out = {}
    for fam, label in fams:
        n = 4
        W = draw_weights(rng, n, fam)
        r0 = rng.uniform(0.25, A0 * 0.92, size=n)

        def f(tt, r):
            r = np.clip(r, 0.0, 1.0)
            return g(r, A0) + (W @ r - W.sum(axis=1) * r)

        sol = solve_ivp(f, [0, 120.0], r0, method="LSODA", rtol=1e-9, atol=1e-12,
                        dense_output=True)
        out[label] = dict(t=t.tolist(), running_max=sol.sol(t).max(axis=0).tolist())
    return out


def run_propagation_sweep(n=41):
    """Final r1 and r3 after a supracritical excursion, against coupling (Fig. 1d)."""
    ks = np.logspace(math.log10(1e-3), math.log10(0.6), n)
    ks = np.unique(np.concatenate([ks, [0.089, 0.0895, 0.09, 0.0905, 0.091]]))
    r1, r3 = [], []
    for k in ks:
        y = solve_ivp(chain_rhs, [0, 3e4], [0.65, 0, 0, 0], args=(k, A0),
                      method="LSODA", rtol=RTOL, atol=ATOL).y[:, -1]
        r1.append(float(np.clip(y[1], 0, 1))); r3.append(float(np.clip(y[3], 0, 1)))
    return dict(kappa=ks.tolist(), r1=r1, r3=r3, kappa_c=A0 ** 2 / 4)


def run_branch_curves(n=260):
    """Exact branch and the stage-wise closed form against coupling (Fig. 2a)."""
    kc = A1 ** 2 / 4
    ks = np.linspace(1e-6, kc * 0.9995, n)
    ex, cf = [], []
    for k in ks:
        ex.append(branch_exact(k, A1)); cf.append(branch_closed_form(k, A1))
    ex, cf = np.array(ex), np.array(cf)
    with np.errstate(divide="ignore", invalid="ignore"):
        err = 100.0 * (cf - ex) / ex
    return dict(kappa=ks.tolist(), exact=ex.tolist(), closed_form=cf.tolist(),
                percent_above=np.nan_to_num(err).tolist(), kappa_c=kc)


def run_regime_curve(n=200):
    """kappa_c(a) = a^2/4 with the evidence level read across (Fig. 2b)."""
    a = np.linspace(A1, A0, n)
    kc = a ** 2 / 4
    with np.errstate(invalid="ignore"):
        Q = ((A0 - a) / (A0 - A1)) ** (1.0 / P_EXP)
    return dict(a=a.tolist(), kappa_c=kc.tolist(), Q=np.nan_to_num(Q).tolist(),
                markers=[0.05, 0.08, 0.0056 * 1.0])


def run_stage_sweep(n=40):
    """Second-stage coupling swept with its neighbours strong (Supplementary Fig. S1a)."""
    ks = np.linspace(0.02, 0.20, n)
    ks = np.unique(np.concatenate([ks, np.linspace(0.0885, 0.0915, 9)]))
    rows = []
    for k2 in ks:
        kv = [0.2, k2, 0.2]

        def f(t, r):
            r = np.clip(r, 0, 1); o = np.zeros(4); o[0] = g(r[0], A0)
            for j in range(1, 4):
                o[j] = g(r[j], A0) + kv[j - 1] * (r[j - 1] - r[j])
            return o
        y = solve_ivp(f, [0, 3e4], [0.65, 0, 0, 0], method="LSODA",
                      rtol=RTOL, atol=ATOL).y[:, -1]
        rows.append(np.clip(y[1:], 0, 1).tolist())
    return dict(kappa2=ks.tolist(), final=rows, boundary=A0 ** 2 / 4)


def run_noise_curves(sigmas=(0.002, 0.004, 0.006, 0.008), n_paths=500,
                     T=2e4, dt=0.05, quick=False):
    """Survival on the confined branch under additive noise (Supplementary Fig. S1b)."""
    if quick:
        n_paths, T = 80, 6e3
    a, kappa = A1, 0.003
    r = branch_exact(kappa, a)
    ru = 0.5 * (a + math.sqrt(a * a - 4 * kappa))
    xs = np.linspace(r[1], ru, 200001)
    fx = xs * (1 - xs) * (xs - a) + kappa * (1.0 - xs)
    V = -np.cumsum(fx) * (xs[1] - xs[0])
    barrier = float(V.max() - V[0])
    rng = np.random.default_rng(3)
    nsteps = int(T / dt)
    keep = max(1, nsteps // 400)
    curves, summary = {}, {}
    for sigma in sigmas:
        y = np.tile(np.array(r[1:]), (n_paths, 1))
        alive = np.ones(n_paths, bool)
        times, frac, tgrid = [], [], []
        for i in range(nsteps):
            prev = np.hstack([np.ones((n_paths, 1)), y[:, :2]])
            drift = y * (1 - y) * (y - a) + kappa * (prev - y)
            y = np.clip(y + dt * drift + sigma * math.sqrt(dt) *
                        rng.standard_normal(y.shape), 0.0, 1.0)
            esc = alive & (y[:, 0] > ru)
            if esc.any():
                times.extend([(i + 1) * dt] * int(esc.sum()))
                alive &= ~esc
            if i % keep == 0:
                tgrid.append((i + 1) * dt); frac.append(alive.mean())
        curves[sigma] = dict(t=tgrid, fraction=frac)
        summary[sigma] = dict(n_paths=n_paths, n_escaped=n_paths - int(alive.sum()),
                              median_escape=float(np.median(times)) if times else None)
    return dict(barrier=barrier, r1=r[1], r_unstable=ru, curves=curves, runs=summary)


def run_decay_rates(n=12):
    """Decay rates on the branch against the distance from the fold (Supplementary Fig. S1c)."""
    a = A1; kc = a * a / 4
    d = np.logspace(-5, math.log10(0.9), n)          # d = 1 - kappa/kappa_c
    rows = []
    for dd in d:
        kappa = kc * (1 - dd)
        r = branch_exact(kappa, a)
        lam1 = (1 - 2 * r[1]) * (r[1] - a) + r[1] * (1 - r[1]) - kappa
        lam2 = (1 - 2 * r[2]) * (r[2] - a) + r[2] * (1 - r[2]) - kappa
        rows.append(dict(d=float(dd), kappa=float(kappa),
                         minus_lam1=float(-lam1), minus_lam2=float(-lam2),
                         closed_form=float(math.sqrt(a * a - 4 * kappa) * (1 - r[1]))))
    return rows


def run_period_sweep(n=13, quick=False):
    """Modulated escape time against the modulation period (Supplementary Fig. S2b)."""
    a = A1; kc = a * a / 4; kbase = 0.003
    t_static = escape_time(1.2 * kc, a)
    f_duty = 0.5
    khigh = (1.2 * kc - (1 - f_duty) * kbase) / f_duty
    periods = np.logspace(-3, math.log10(5.0), n) * t_static
    rows = []
    for per in periods:
        te = modulated_escape(kbase, khigh, f_duty, per, a, T=80.0 * t_static)
        rows.append(dict(period_over_static=float(per / t_static),
                         ratio=float(te / t_static) if math.isfinite(te) else None,
                         inside_first_phase=bool(math.isfinite(te) and te <= f_duty * per)))
    return dict(t_static=t_static, kappa_high=khigh, duty=f_duty, rows=rows)


def full_escape_time(kappa, Q0, eps, s=S_NARROW, T=5e7):
    """Escape time in the full five-dimensional system from the exact branch."""
    a0q = a_of_Q(Q0)
    r = branch_exact(0.5 * a0q * a0q / 4, a0q)
    if r is None:
        return float("nan")
    y0 = list(r) + [Q0]

    def rhs(t, y):
        rr = np.clip(y[:4], 0.0, 1.0); Q = min(max(y[4], 0.0), 1.0)
        a = a_of_Q(Q); z = rr[0] - a
        o = np.zeros(5); o[0] = g(rr[0], a)
        for k in range(1, 4):
            o[k] = g(rr[k], a) + kappa * (rr[k - 1] - rr[k])
        o[4] = eps * (chi_plus(z, s) * float(np.prod(rr)) * (1 - Q)
                      - RHO * chi_minus(z, s) * Q)
        return o

    def ev(t, y):
        return y[3] - a_of_Q(min(max(y[4], 0), 1))
    ev.terminal = True; ev.direction = 1
    sol = solve_ivp(rhs, [0, T], y0, method="LSODA", rtol=1e-10, atol=1e-13,
                    events=ev, max_step=T / 400)
    return float(sol.t_events[0][0]) if len(sol.t_events[0]) else float("nan")


def run_full_exponents(quick=False):
    """Exponent fitted up to 5% excess in the full system, evidence on and off
    (Supplementary Fig. S2 inset, Supplementary Note Spectrum and escape)."""
    Q0s = (1.0, 0.99, 0.90, 0.70, 0.50, 0.0)
    ex = np.array([0.005, 0.01, 0.02, 0.05] if quick else
                  [0.005, 0.0075, 0.01, 0.02, 0.035, 0.05])
    out = {}
    for eps in (0.02, 0.0):
        rows = {}
        for Q0 in Q0s:
            a = a_of_Q(Q0); kc = a * a / 4
            t = np.array([full_escape_time(kc * (1 + e), Q0, eps) for e in ex])
            ok = np.isfinite(t)
            if ok.sum() < 3:
                rows[Q0] = dict(a=float(a), exponent=float("nan")); continue
            slope = -np.polyfit(np.log(ex[ok]), np.log(t[ok]), 1)[0]
            rows[Q0] = dict(a=float(a), exponent=float(slope))
        out[eps] = rows
    return out


def run_staircase(excess=0.05):
    """Trajectory of a coupling-driven escape at 5% excess (Supplementary Fig. S2d)."""
    a = A1; kc = a * a / 4; kappa = kc * (1 + excess)
    r0 = branch_exact(0.5 * kc, a)

    def f(t, r):
        r = np.clip(r, 0, 1); o = np.zeros(3); prev = 1.0
        for k in range(3):
            o[k] = g(r[k], a) + kappa * ((prev if k == 0 else r[k - 1]) - r[k])
        return o

    def ev(t, r):
        return r[2] - a
    ev.terminal = True; ev.direction = 1
    sol = solve_ivp(f, [0, 1e7], r0[1:], method="LSODA", rtol=1e-11, atol=1e-14,
                    events=ev, dense_output=True, max_step=1e4)
    T = float(sol.t_events[0][0])
    t = np.linspace(0, T, 4001)
    Y = sol.sol(t)
    cross = []
    for k in range(3):             # every stage rises monotonically
        def when(level):
            return brentq(lambda s_: sol.sol(s_)[k] - level, 0.0, T, xtol=1e-9 * T)
        # the third stage defines the escape time, so it crosses at T
        cross.append(dict(stage=k + 1,
                          cross_fraction=1.0 if k == 2 else float(when(a) / T),
                          reach09_fraction=float(when(0.9) / T) if Y[k][-1] >= 0.9 else None))
    return dict(escape_time=T, t_over_T=(t / T).tolist(), Y=Y.tolist(),
                a=a, crossings=cross)


# ============================================================================
#  PART III.  Figures 1 to 4
# ============================================================================
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Rectangle

# Okabe-Ito derived, colour-vision-deficiency safe; every series also carries a
# distinct dash pattern or marker, so identity is never colour alone.
BLUE, GREEN, ORANGE, PINK, INK, MUTED = ("#0173B2", "#029E73", "#D55E00",
                                         "#CC78BC", "#222222", "#666666")
SERIES = [(BLUE, "-"), (GREEN, "--"), (ORANGE, ":"), (PINK, "-.")]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.8, "axes.labelsize": 9, "axes.titlesize": 9,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "legend.fontsize": 8,
    "lines.linewidth": 1.6, "figure.dpi": 300, "savefig.dpi": 300,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "mathtext.fontset": "dejavusans",
})


def panel_label(ax, s, dx=-0.16, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="top", ha="left")


def fig1(R, path="Fig1.png"):
    fig = plt.figure(figsize=(9.6, 8.0))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.22, 0.86], hspace=0.17, wspace=0.42,
                          left=0.075, right=0.98, top=0.968, bottom=0.076)

    # ---- a: the Saito Loop drawn as tanks and pipes -------------------------
    # Each capacity is a tank; its level is r_k.  The line is the threshold
    # a(Q): below it a tank drains to empty, above it the tank fills itself
    # (the bistable law).  A pipe carries water from each tank to the next in
    # proportion to the difference in level (diffusive coupling, kappa); the
    # only tap is on the first tank (the input u to the root).  The evidence Q
    # accrues once the first tank is above the line, whenever all four tanks
    # hold some water (faster the fuller they are), and lowers the line.
    # Q is the fifth domain and is not a tank: it has its own law, so it is
    # drawn as a separate box fed by all four tanks together (rate proportional
    # to the product of the levels) with a feedback arrow to the line.
    ax = fig.add_subplot(gs[0, :]); ax.axis("off")
    ax.set_xlim(0, 20); ax.set_ylim(-1.35, 7.2)
    panel_label(ax, "a", dx=-0.035, dy=1.0)
    WATER = "#BBD9EC"
    tw, th, tg, yb = 1.20, 2.9, 0.70, 2.45          # tank width, height, gap, base
    sub = ["sensory", "policy", "motiv.", "fast vol."]
    line_hi, line_lo = yb + A0 * th, yb + A1 * th   # threshold before / after consolidation

    def scene(x0, levels, title, note, tap, weak=None, lowered=False):
        xs = [x0 + i * (tw + tg) for i in range(4)]
        mid = x0 + (4 * tw + 3 * tg) / 2
        ax.text(mid, yb + th + 1.30, title, ha="center", va="bottom",
                fontsize=9.5, fontweight="bold", color=INK)
        for i, (x, lv) in enumerate(zip(xs, levels)):
            ax.add_patch(Rectangle((x, yb), tw, lv * th, facecolor=WATER, edgecolor="none", zorder=1))
            ax.plot([x, x, x + tw, x + tw], [yb + th, yb, yb, yb + th], color=INK, lw=1.4,
                    solid_joinstyle="round", zorder=3)
            ax.text(x + tw / 2, yb - 0.22, rf"$r_{i}$", ha="center", va="top", fontsize=10)
            ax.text(x + tw / 2, yb - 0.74, sub[i], ha="center", va="top", fontsize=8, color=MUTED)
            if i < 3:
                lw_pipe = 2.0 if weak == i else 5.0
                ax.annotate("", xy=(x + tw + tg, yb + 0.36), xytext=(x + tw, yb + 0.36),
                            arrowprops=dict(arrowstyle="-|>", color=GREEN, lw=lw_pipe,
                                            shrinkA=0, shrinkB=0, mutation_scale=9), zorder=4)
                ax.text(x + tw + tg / 2, yb + 0.68, r"$\kappa$", ha="center", va="bottom",
                        fontsize=9.5, color=GREEN)
        xl, xr = x0 - 0.25, x0 + 4 * tw + 3 * tg + 0.25
        ax.plot([xl, xr], [line_hi, line_hi], color=INK, ls=":", lw=1.2, zorder=2)
        if lowered:
            ax.plot([xl, xr], [line_lo, line_lo], color=PINK, ls="--", lw=1.2, zorder=2)
        if tap:
            ax.annotate("", xy=(xs[0] + tw / 2, yb + th + 0.05), xytext=(xs[0] + tw / 2, yb + th + 0.95),
                        arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=2.0, mutation_scale=12))
            ax.text(xs[0] + tw / 2 + 0.25, yb + th + 0.52, r"input to the root, $u$",
                    ha="left", va="center", fontsize=8.5, color=ORANGE)
        # the fifth domain: evidence Q, fed by all four tanks, lowering the line
        yq0, yq1, ybr = 0.10, 0.74, 1.30
        ax.plot([xs[0], xs[0], xs[3] + tw, xs[3] + tw], [ybr + 0.12, ybr, ybr, ybr + 0.12],
                color=PINK, lw=1.0, zorder=2)
        ax.annotate("", xy=(mid, yq1 + 0.02), xytext=(mid, ybr),
                    arrowprops=dict(arrowstyle="-|>", color=PINK, lw=1.4, mutation_scale=10,
                                    shrinkA=0, shrinkB=0))
        ax.text(mid + 0.18, (ybr + yq1) / 2, "evidence accumulation, rate " r"$\propto r_0 r_1 r_2 r_3$",
                ha="left", va="center", fontsize=7.5, color=PINK)
        ax.add_patch(Rectangle((xs[0], yq0), xs[3] + tw - xs[0], yq1 - yq0, facecolor="white",
                               edgecolor=PINK, lw=1.3, zorder=3))
        ax.text(mid, (yq0 + yq1) / 2, "evidence " r"$Q$" ":  the fifth domain (slow volatility)",
                ha="center", va="center", fontsize=8.5, color=PINK, zorder=4)
        xf = xl - 0.42
        ax.plot([xs[0], xf, xf], [(yq0 + yq1) / 2, (yq0 + yq1) / 2, line_hi], color=PINK, lw=1.4,
                solid_joinstyle="round", zorder=2)
        ax.annotate("", xy=(xl, line_hi), xytext=(xf, line_hi),
                    arrowprops=dict(arrowstyle="-|>", color=PINK, lw=1.4, mutation_scale=10,
                                    shrinkA=0, shrinkB=0))
        ax.text(xf - 0.16, (yq1 + line_hi) / 2 - 0.25, "lowers the threshold", rotation=90,
                ha="right", va="center", fontsize=7.5, color=PINK)
        ax.text(mid, yq0 - 0.26, note, ha="center", va="top", fontsize=8, color=INK, linespacing=1.3)
        return xs, xr

    xs1, xr1 = scene(1.20, [0.22, 0.22, 0.22, 0.22], "Nothing has recovered",
                     "Below the line a tank drains; above it, its own pump fills it.\n"
                     "Pipes only level the water, so no tank can rise above the fullest:\n"
                     "only the tap on the first tank can start a recovery.", tap=True)
    ax.text(xr1 + 0.10, line_hi, "threshold\n" r"$a(Q)$", ha="left", va="center", fontsize=8, color=INK,
            linespacing=1.15)
    xs2, xr2 = scene(10.95, [1.0, 0.07, 0.03, 0.01], "A recovery has stalled",
                     "The first tank is full, but the next stays below the line,\n"
                     r"even at its lowest, until the pipe into it is widened ($\kappa > a^2/4$)." "\n"
                     "Filling the first tank further, or more evidence, does not help.",
                     tap=False, weak=0, lowered=True)
    ax.text(xr2 + 0.10, line_lo, "lowest line\n(" r"$Q$" " complete)",
            ha="left", va="center", fontsize=7.5, color=PINK, linespacing=1.15)
    ax.text(xs2[1] + tw / 2, yb + 1.22, "narrow\npipe", ha="center", va="center", fontsize=7.5,
            color=GREEN, linespacing=1.1)
    ax.annotate("", xy=(xs2[0] + tw + tg * 0.55, yb + 0.50), xytext=(xs2[1] + tw * 0.30, yb + 0.95),
                arrowprops=dict(arrowstyle="-", color=GREEN, lw=0.8))

    # ---- b: running maximum -------------------------------------------------
    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "b", dx=-0.24)
    for (label, d), (c, ls) in zip(R["confinement_examples"].items(), SERIES):
        ax.plot(d["t"], d["running_max"], color=c, ls=ls, label=label)
    ax.axhline(A0, color=INK, ls=":", lw=1.2)
    ax.text(0.02, A0 + 0.015, r"threshold $a_0$", transform=ax.get_yaxis_transform(),
            fontsize=8, color=INK)
    ax.set_xlabel("time"); ax.set_ylabel(r"$\max_k r_k(t)$")
    ax.set_ylim(-0.02, 0.75); ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.62))
    c = R["confinement"]
    ax.text(0.97, 0.06, f"{c['reached_threshold']} of {c['n_systems']} runs reached "
            r"$a_0$;" "\n" f"largest sampled rise: {max(0.0, c['largest_rise_of_running_max']):.0e}",
            transform=ax.transAxes, ha="right", fontsize=8, color=INK)

    # ---- c: pulse grid ------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "c", dx=-0.24)
    taus = [row["tau"] for row in R["pulse"]["rows"]]
    for i, row in enumerate(R["pulse"]["rows"]):
        for cell in row["cells"]:
            ax.plot(cell["r0_at_tau"], i,
                    marker="o" if cell["converted"] else "x",
                    color=BLUE if cell["converted"] else ORANGE,
                    ms=6 if cell["converted"] else 7, mew=1.8, ls="none")
    ax.axvline(A0, ymax=0.89, color=INK, ls=":", lw=1.2)
    ax.text(A0 + 0.012, -0.5, r"$a_0 = 0.60$", ha="left", va="center", fontsize=8)
    ax.set_yticks(range(len(taus)))
    ax.set_yticklabels([rf"$\tau = {t:g}$" for t in taus])
    ax.set_ylim(-0.8, len(taus) + 0.15)
    ax.set_xlabel("root value at the end\n" r"of the pulse,  $r_0(\tau)$")
    ax.set_ylabel("pulse duration")
    ax.plot([], [], "o", color=BLUE, ms=6, label="recovers")
    ax.plot([], [], "x", color=ORANGE, ms=7, mew=1.8, label="collapses")
    ax.legend(loc="upper center", ncol=2, handletextpad=0.3, columnspacing=1.0)

    # ---- d: propagation is set by the coupling ------------------------------
    ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "d", dx=-0.24)
    s = R["propagation_sweep"]
    ax.plot(s["kappa"], s["r3"], color=BLUE, ls="-", label=r"$r_3$")
    ax.plot(s["kappa"], s["r1"], color=ORANGE, ls="--", marker="o", ms=3,
            label=r"$r_1$")
    ax.axvline(s["kappa_c"], color=INK, ls=":", lw=1.2)
    ax.text(s["kappa_c"] * 0.93, 0.45, r"$\kappa_c = a_0^2/4$", rotation=90,
            ha="right", fontsize=8)
    ax.set_xscale("log"); ax.set_xlabel(r"coupling  $\kappa$")
    ax.set_ylabel("final state after the crossing")
    ax.text(0.03, 0.80, "root crossed at\n$v = 0.65$ in every run",
            transform=ax.transAxes, va="top", fontsize=8, color=INK)
    ax.text(0.03, 0.62, f"boundary located\nat "
            f"{R['branch']['propagation_boundary_a0']:.5f}",
            transform=ax.transAxes, va="top", fontsize=8, color=MUTED)
    ax.text(0.965, 0.985, r"$r_3$", transform=ax.transAxes, color=BLUE, fontsize=9,
            ha="right", va="center")
    ax.text(0.05, 0.13, r"$r_1$", transform=ax.transAxes, color=ORANGE, fontsize=9)
    ax.set_ylim(-0.05, 1.12)
    fig.savefig(path)
    plt.close(fig)
    return path


def fig2(R, path="Fig2.png"):
    fig = plt.figure(figsize=(9.6, 3.4))
    gs = fig.add_gridspec(1, 3, wspace=0.38, left=0.07, right=0.98,
                          top=0.88, bottom=0.19)

    # ---- a: the branch ------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.24)
    b = R["branch_curves"]
    ks = np.array(b["kappa"]); ex = np.array(b["exact"]); cf = np.array(b["closed_form"])
    for j, (c, ls) in zip((1, 2, 3), SERIES[:3]):
        ax.plot(ks, ex[:, j], color=c, ls=ls, label=rf"$r_{j}$")
        ax.plot(ks, cf[:, j], color="0.55", lw=1.0, ls="-", zorder=1)
    ax.axvline(b["kappa_c"], color=INK, ls=":", lw=1.2)
    ax.text(b["kappa_c"] * 0.97, 2e-11, r"$\kappa_c = a_1^2/4$", rotation=90,
            ha="right", va="bottom", fontsize=8)
    ax.set_yscale("log"); ax.set_ylim(1e-12, 5e-1)
    ax.set_xlabel(r"coupling  $\kappa$"); ax.set_ylabel("partial-branch capacity")
    for j, c in zip((1, 2, 3), (BLUE, GREEN, ORANGE)):
        ax.text(1.005, ex[-1, j], rf"$r_{j}$", transform=ax.get_yaxis_transform(),
                color=c, fontsize=9, va="center")
    ax.text(0.30, 0.045, "colour: exact equilibrium\ngrey: stage-wise closed form",
            transform=ax.transAxes, fontsize=7.5, color=MUTED)
    axi = ax.inset_axes([0.44, 0.22, 0.44, 0.24])
    err = np.array(b["percent_above"])
    for j, (c, ls) in zip((1, 2, 3), SERIES[:3]):
        axi.plot(ks, err[:, j], color=c, ls=ls, lw=1.2)
    axi.set_title("% above exact", fontsize=7, pad=2)
    axi.tick_params(labelsize=6); axi.set_xticks([])
    axi.text(0.97, 0.05, r"$r_1$: 0", transform=axi.transAxes, fontsize=6, color=BLUE,
             ha="right", va="bottom")
    axi.set_ylim(-2.2, 8.2)

    # ---- b: three regimes ---------------------------------------------------
    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.24)
    c2 = R["regime_curve"]
    a = np.array(c2["a"]); kc = np.array(c2["kappa_c"])
    ax.fill_between(a, A0 ** 2 / 4, 0.115, color=BLUE, alpha=0.12, lw=0)
    ax.fill_between(a, A1 ** 2 / 4, A0 ** 2 / 4, color=GREEN, alpha=0.12, lw=0)
    ax.fill_between(a, 0.0, A1 ** 2 / 4, color=ORANGE, alpha=0.12, lw=0)
    ax.plot(a, kc, color=INK, lw=1.8)
    for k in (0.05, 0.08):
        ax.plot(2 * math.sqrt(k), k, "o", color=INK, ms=5)
    ax.set_xlim(A1, A0); ax.set_ylim(0, 0.115)
    ax.set_yticks([0, A1 ** 2 / 4, 0.05, A0 ** 2 / 4])
    ax.set_yticklabels(["0", "0.0056", "0.050", "0.090"])
    ax.set_xlabel(r"threshold  $a(Q)$"); ax.set_ylabel(r"coupling  $\kappa$")
    ax.text(0.50, 0.93, "propagates at once", transform=ax.transAxes, ha="center",
            fontsize=8)
    ax.text(0.16, 0.55, "stalls, completes later", transform=ax.transAxes, fontsize=8)
    ax.text(0.55, 0.035, "confined to the branch", transform=ax.transAxes, fontsize=8)
    ax.annotate("$\\kappa_c(a) = a^2/4$,\nread across: $Q^{*}(\\kappa)$",
                xy=(2 * math.sqrt(0.05), 0.05), xytext=(0.52, 0.20),
                textcoords="axes fraction", fontsize=7.5,
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    axt = ax.secondary_xaxis("top", functions=(
        lambda x: ((A0 - np.clip(x, A1, A0)) / (A0 - A1)) ** (1 / P_EXP),
        lambda q: A0 - (A0 - A1) * np.clip(q, 0, 1) ** P_EXP))
    axt.set_xlabel("evidence  $Q$", fontsize=9); axt.tick_params(labelsize=8)
    axt.set_xticks([0.95, 0.8, 0.6, 0.4, 0.0])

    # ---- c: identification --------------------------------------------------
    ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c", dx=-0.24)
    ident = R["identification"]; kt = ident["kappa_true"]
    xs = [0, 1, 2, 3]; labels = ["0", "1%", "5%", "10%"]
    fs_med = [ident["first_stage_exact"] / kt]
    fs_lo, fs_hi = [ident["first_stage_exact"] / kt], [ident["first_stage_exact"] / kt]
    tr_med = [(1 + ident["two_ratio_kappa_bias_pct"] / 100)]
    tr_lo, tr_hi = list(tr_med), list(tr_med)
    for cv in (0.01, 0.05, 0.10):
        q = ident["noise"][cv] if cv in ident["noise"] else ident["noise"][str(cv)]
        fs_lo.append(q["first_stage"][0] / kt); fs_med.append(q["first_stage"][1] / kt)
        fs_hi.append(q["first_stage"][2] / kt)
        tr_lo.append(q["two_ratio"][0] / kt); tr_med.append(q["two_ratio"][1] / kt)
        tr_hi.append(q["two_ratio"][2] / kt)
    off = 0.10
    ax.errorbar(np.array(xs) - off, tr_med,
                yerr=[np.array(tr_med) - np.array(tr_lo),
                      np.array(tr_hi) - np.array(tr_med)],
                fmt="o", color=ORANGE, ms=5, capsize=0, lw=1.4,
                label="two stage ratios")
    ax.errorbar(np.array(xs) + off, fs_med,
                yerr=[np.array(fs_med) - np.array(fs_lo),
                      np.array(fs_hi) - np.array(fs_med)],
                fmt="s", color=BLUE, ms=5, capsize=0, lw=1.4,
                label=r"$\kappa = a r_1 - r_1^2$")
    ax.axhline(1.0, color=INK, ls=":", lw=1.2)
    ax.set_xticks(xs); ax.set_xticklabels(labels)
    ax.set_xlabel("lognormal noise on the stage ratios")
    ax.set_ylabel(r"$\hat{\kappa}$ / true value")
    ax.text(0.03, 0.97, "evaluated on the exact equilibrium", transform=ax.transAxes,
            va="top", fontsize=8, color=MUTED)
    ax.legend(loc="lower left")
    fig.savefig(path); plt.close(fig)
    return path


def figS1(R, path="FigS1.png"):
    fig = plt.figure(figsize=(9.6, 3.2))
    gs = fig.add_gridspec(1, 3, wspace=0.36, left=0.07, right=0.98,
                          top=0.88, bottom=0.20)

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.22)
    s = R["stage_sweep"]; F = np.array(s["final"])
    for j, (c, ls) in enumerate(SERIES[:3]):
        ax.plot(s["kappa2"], F[:, j], color=c, ls=ls, label=rf"$r_{j+1}$")
    ax.axvline(s["boundary"], color=INK, ls=":", lw=1.2)
    ax.text(s["boundary"] * 1.02, 0.55, r"$a_0^2/4$", fontsize=8)
    ax.set_xlabel(r"coupling of the second stage  $\kappa_2$")
    ax.set_ylabel("final capacity")
    ax.text(0.03, 0.62, r"$\kappa_1 = \kappa_3 = 0.2$", transform=ax.transAxes,
            fontsize=8, color=MUTED)
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.35))

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.22)
    nc = R["noise_curves"]
    for (sig, d), (c, ls) in zip(sorted(nc["curves"].items(),
                                        key=lambda kv: float(kv[0])), SERIES):
        ax.plot(d["t"], d["fraction"], color=c, ls=ls,
                label=rf"$\sigma = {float(sig):g}$")
    ax.set_xlabel("time"); ax.set_ylabel("fraction still on the branch")
    ax.set_ylim(-0.02, 1.08); ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.60))
    ax.text(0.03, 0.06, f"barrier {nc['barrier']:.1e} at "
            r"$\kappa = 0.003$", transform=ax.transAxes, fontsize=8, color=MUTED)

    ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c", dx=-0.22)
    rows = R["decay_rates"]
    d = [r["d"] for r in rows]
    ax.plot(d, [r["closed_form"] for r in rows], color=INK, lw=1.4,
            label=r"$\sqrt{a^2-4\kappa}\,(1-r_1)$", zorder=1)
    ax.plot(d, [r["minus_lam1"] for r in rows], "o", color=BLUE, ms=5,
            label=r"$-\lambda_1$, numerical", zorder=2)
    ax.plot(d, [r["minus_lam2"] for r in rows], "s", color=GREEN, ms=5,
            label=r"$-\lambda_2$", zorder=2)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"distance from the fold  $1 - \kappa/\kappa_c$")
    ax.set_ylabel("decay rate on the branch")
    ax.text(0.06, 0.55, "slope 1/2", transform=ax.transAxes, fontsize=8)
    ax.legend(loc="lower right")
    fig.savefig(path); plt.close(fig)
    return path


def figS2(R, path="FigS2.png"):
    fig = plt.figure(figsize=(9.6, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.28,
                          left=0.09, right=0.97, top=0.94, bottom=0.09)
    kc = A1 ** 2 / 4; kbase = 0.003

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
    for cell in R["modulation"]["cells"]:
        ax.plot(cell["duty"], cell["mult"] * kc,
                marker="o" if cell["observed"] else "x",
                color=BLUE if cell["observed"] else ORANGE,
                mfc="white" if cell.get("boundary") else None,
                ms=6 if cell["observed"] else 7, mew=1.8, ls="none")
    f = np.linspace(0.03, 0.78, 200)
    ax.plot(f, (kc - (1 - f) * kbase) / f, color=INK, lw=1.5)
    ax.set_yscale("log"); ax.set_xlabel(r"duty fraction  $f$")
    ax.set_ylabel(r"elevated coupling  $\kappa_{\mathrm{high}}$")
    ax.text(0.36, 0.853, r"$f\kappa_{\mathrm{high}} + (1-f)\kappa_{\mathrm{low}} = \kappa_c$",
            transform=ax.transAxes, fontsize=9)
    ax.plot([], [], "o", color=BLUE, ms=6, label="escape")
    ax.plot([], [], "x", color=ORANGE, ms=7, mew=1.8, label="no escape")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2,
              handletextpad=0.3, columnspacing=1.2)

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
    ps = R["period_sweep"]
    xs = [r["period_over_static"] for r in ps["rows"] if r["ratio"]]
    ys = [r["ratio"] for r in ps["rows"] if r["ratio"]]
    ax.plot(xs, ys, color=BLUE, marker="o", ms=4)
    for r in ps["rows"]:
        if r["ratio"] and r["inside_first_phase"]:
            ax.plot(r["period_over_static"], r["ratio"], "D", color=ORANGE, ms=6)
    ax.axhline(1.0, color=INK, ls=":", lw=1.2)
    ax.text(0.02, 1.04, "averaging prediction", transform=ax.get_yaxis_transform(),
            fontsize=8, color=MUTED)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("modulation period / static escape time")
    ax.set_ylabel("escape time / static escape time")
    ax.text(0.03, 0.28, "diamonds: escape completes\nwithin the first elevated phase",
            transform=ax.transAxes, fontsize=8, color=ORANGE)
    ax.text(0.03, 0.10, "below the line: the modulated system escapes\n"
            "sooner than the average predicts",
            transform=ax.transAxes, fontsize=8, color=INK)

    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
    e = R["escape"]; ex = np.array(e["excess"]); t = np.array(e["escape_time"])
    ok = np.isfinite(t); lx, ly = np.log(ex[ok]), np.log(t[ok])
    local = -(np.diff(ly) / np.diff(lx))
    mid = np.sqrt(ex[ok][1:] * ex[ok][:-1])
    ax.plot(mid, local, color=BLUE, marker="o", ms=4)
    ax.axhline(0.5, color=INK, ls=":", lw=1.2)
    ax.text(mid.min() * 1.15, 0.503, "1/2", fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel(r"excess  $(\kappa - \kappa_c)/\kappa_c$")
    ax.set_ylabel(r"$-\Delta\,\log T\;/\;\Delta\,\log$ excess")
    ax.text(0.05, 0.20, f"exponent {e['local_slope_smallest']:.4f} at the smallest excess",
            transform=ax.transAxes, fontsize=8)
    axi = ax.inset_axes([0.16, 0.62, 0.52, 0.34])
    fe = R["full_exponents"]
    for eps, c, mk, lab in ((0.0, "0.35", "o", r"$\varepsilon = 0$"),
                            (0.02, ORANGE, "s", r"$\varepsilon = 0.02$")):
        rows = fe[eps] if eps in fe else fe[str(eps)]
        aa = [v["a"] for v in rows.values()]; yy = [v["exponent"] for v in rows.values()]
        o = np.argsort(aa)
        axi.plot(np.array(aa)[o], np.array(yy)[o], marker=mk, ms=4, color=c,
                 lw=1.2, label=lab)
    axi.set_title("exponent fitted up to 5% excess", fontsize=7, pad=2)
    axi.set_xlabel(r"threshold  $a(Q_0)$", fontsize=7)
    axi.tick_params(labelsize=6)
    axi.legend(fontsize=6, loc="upper right", bbox_to_anchor=(1.0, 1.02),
               handlelength=1.6, borderaxespad=0.2)

    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
    st = R["staircase"]; Y = np.array(st["Y"])
    lab_y = [1.0, 0.90, None]
    for j, (c, ls) in enumerate(SERIES[:3]):
        ax.plot(st["t_over_T"], Y[j], color=c, ls=ls)
        ax.text(1.02, lab_y[j] if lab_y[j] is not None else Y[j][-1],
                rf"$r_{j+1}$", transform=ax.get_yaxis_transform(),
                color=c, fontsize=9, va="center")
    ax.axhline(st["a"], color=INK, ls=":", lw=1.0)
    ax.text(0.01, st["a"] + 0.015, r"$a_1$", transform=ax.get_yaxis_transform(),
            fontsize=8)
    ax.set_xlabel("time / escape time"); ax.set_ylabel("capacity")
    c1, c2 = st["crossings"][0], st["crossings"][1]
    ax.text(0.03, 0.99, r"$r_1$ and $r_2$ cross $a_1$ at "
            f"{c1['cross_fraction']:.2f} and {c2['cross_fraction']:.2f}"
            f"\nof the escape interval",
            transform=ax.transAxes, va="top", fontsize=8.5)
    ax.text(0.03, 0.80, r"$r_3$ crosses at 1.00 by construction",
            transform=ax.transAxes, va="top", fontsize=8.5, color=MUTED)
    ax.set_ylim(-0.04, 1.16)
    fig.savefig(path); plt.close(fig)
    return path


def figS3(R, path="FigS3.png"):
    """Structural robustness (Proposition 10): four kinetics, one separation."""
    S = R["structural"]; names = list(S["kappa_c"])
    fig = plt.figure(figsize=(9.6, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.28,
                          left=0.09, right=0.97, top=0.95, bottom=0.09)
    marks = ["o", "s", "^", "D"]

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
    x = np.array(S["shape"]["x"])
    for nm, (c, ls) in zip(names, SERIES):
        h = np.array(S["shape"]["h"][nm])
        ax.plot(x[1:-1], h[1:-1], color=c, ls=ls, label=nm)
        k = S["kappa_c"][nm][f"{A1}"]
        ax.plot([k["argmax"]], [k["closed"]], "o", color=c, ms=5, zorder=3)
    ax.set_yscale("log"); ax.set_ylim(1e-4, 0.3)
    ax.set_xlabel(r"level of the stage  $x$")
    ax.set_ylabel(r"$-f(x)/(1-x)$")
    ax.text(0.03, 0.93, r"$\kappa_c$ is the maximum (dots);  $a = a_1$",
            transform=ax.transAxes, fontsize=8, color=MUTED)
    ax.legend(loc="lower center", ncol=2, fontsize=8)

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
    m = np.array(S["sweep"]["mult"])
    for nm, (c, ls), mk in zip(names, SERIES, marks):
        ax.plot(m, S["sweep"]["final"][nm], marker=mk, ms=4, color=c, ls=ls, lw=1.0, label=nm)
    ax.axvline(1.0, color=INK, ls=":", lw=1.2)
    ax.set_xlabel(r"coupling relative to its critical value  $\kappa/\kappa_c(f)$")
    ax.set_ylabel("final level of the stage")
    ax.set_ylim(-0.04, 1.08)
    ax.text(0.04, 0.50, "predecessor at 1,\ncollapsed start", transform=ax.transAxes,
            fontsize=8, color=MUTED)

    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
    for nm, (c, ls), mk in zip(names, SERIES, marks):
        row = [r for r in S["chains"][nm] if r["N"] == 16][0]
        ax.plot(range(1, 17), row["profile"], marker=mk, ms=4, color=c, ls=ls, lw=1.0, label=nm)
    ax.axvline(9, color=INK, ls=":", lw=1.2)
    ax.text(9.4, 0.72, r"$\kappa_9 = 0.8\,\kappa_c$" "\n" r"others $1.5\,\kappa_c$", fontsize=8)
    ax.set_xlabel("stage"); ax.set_ylabel("final level")
    ax.set_xticks([1, 4, 8, 9, 12, 16]); ax.set_ylim(-0.04, 1.08)
    ax.legend(loc="center right", fontsize=8)

    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
    for e in S["confinement"]["examples"]:
        ax.plot(e["t"], e["max_over_min_a"], color=BLUE if e["form"] == "linear" else ORANGE,
                ls="-" if e["form"] == "linear" else "--", lw=1.0)
    ax.axhline(1.0, color=INK, ls=":", lw=1.2)
    ax.plot([], [], color=BLUE, label="linear")
    ax.plot([], [], color=ORANGE, ls="--", label="saturating")
    ax.set_xscale("log"); ax.set_xlim(0.01, 400)
    ax.set_xlabel("time"); ax.set_ylabel(r"$\max_k r_k\;/\;\min_k a_k$")
    ax.set_ylim(-0.04, 1.12)
    ax.text(0.03, 0.05, "mixed kinetics, a threshold per unit,\n3 to 30 units",
            transform=ax.transAxes, fontsize=8, color=MUTED)
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.76), fontsize=8)
    fig.savefig(path); plt.close(fig)
    return path


# ============================================================================
# 13.  Secondary analysis of published aggregate data (Results, Fig. 3)
# ----------------------------------------------------------------------------
# Source, open access, no individual patient records:
#   ref. 15  Bot L. et al. Acta Psychiatr Scand 154, 99-115 (2026), Tables 1, 2
# ----------------------------------------------------------------------------
BOT_T2 = [  # label, N, BFCRS pre, SD pre, BFCRS post, mean dose (mg)
    ("Bush 1996 G1", 16, 17.7, 6.8, 2.07, 3.0), ("Bush 1996 G2", 5, 17.4, 3.5, 13.08, 5.5),
    ("Johnson 2022 C3", 1, 13, None, 13, 8.0), ("Lee 2000", 24, 15.52, 3.72, 2.48, 6.0),
    ("Lin and Huang 2013 G1", 13, 8.9, 2.8, 0, 2.0), ("Lin and Huang 2013 G2", 3, 11.7, 2.5, 0, 4.0),
    ("Lin and Huang 2013 G3", 2, 11.5, 3.5, 0, 8.25), ("Lin and Huang 2013 G4", 3, 11.7, 3.1, 0, 8.25),
    ("Miles 2019 C5", 1, 26, None, 0, 14.0), ("Sakhardande 2022 C1", 1, 22, None, 17, 6.0),
    ("Sakhardande 2022 C2", 1, 10, None, 0, 6.0), ("Sakhardande 2022 C3", 1, 8, None, 0, 4.0),
    ("Seetharaman 2021 C1", 1, 18, None, 0, 8.0), ("Seetharaman 2021 C2", 1, 27, None, 4, 10.0),
    ("Seetharaman 2021 C3", 1, 32, None, 6, 10.0), ("Sharma 2017", 5, 16.3, 4.5, 0, 2.2),
    ("Suchandra 2021 2mg", 37, 12, None, 6, 2.0), ("Suchandra 2021 4mg", 20, 15, None, 7.5, 4.0),
    ("Thamizh 2016 C2", 1, 12, None, 0, 10.0), ("Thamizh 2016 C4", 1, 9, None, 0, 8.0)]

BOT_T1 = [  # study, N, highest daily lorazepam-equivalent dose, response %, remission %
    ("Aloysi 2011",4,6,100,0), ("Appiani 2023",22,2,27,None), ("Benazzi 1991",4,14,100,None),
    ("Bhattacharjee 2023",3,14,0,0), ("Brelinski 2009",3,15,100,None), ("Bruijn and Blom 2010",3,60,100,100),
    ("Bush 1996",21,8,76,52), ("Cottencin 2007",12,20,100,83), ("Dutt 2011",51,12,18,None),
    ("England 2011",25,16,96,28), ("Fricchione 1983",4,24,100,100), ("Hatta 2007",41,13.6,49,2),
    ("Huang 2005",14,7.2,100,None), ("Huang 2013",12,7.2,100,100), ("Hung and Huang 2006",7,7.2,100,100),
    ("Jaimes-Albornoz 2013",7,10,71,43), ("Johnson 2022",3,14,0,0), ("Kritzinger 2001",9,2,67,0),
    ("Layek 2022",66,16,82,None), ("Lee 2000",24,16,79,67), ("Lin and Huang 2013",21,8.25,100,None),
    ("Lin 2016",30,8.25,84,79), ("Lin 2017",21,8.25,90,86), ("Martenyi 1989",4,6,100,None),
    ("Miles 2019",7,20,100,14), ("Mishra 2023",3,2,100,100), ("Nahar 2017",36,8,75,50),
    ("Narayanaswamy 2012",99,8,32,32), ("Northoff 1995",18,10,67,None), ("Northoff 1998",22,4,59,59),
    ("Payee 1999",30,8,70,70), ("Ramdurg 2013",61,12,67,None), ("Rosebush 1990",15,2,87,80),
    ("Rosebush and Mazurek 1996",5,3,100,None), ("Sakhardande 2022",5,8,100,40), ("Salam 1987",3,5,100,100),
    ("Salam and Kilzieh 1988",5,6,60,20), ("Schmider 1999",17,6,59,None), ("Seethalakshmi 2008",16,4,100,75),
    ("Seetharaman 2021",4,12,100,33), ("Sharma 2017",5,2,100,100), ("Smith 2015",4,6.7,100,100),
    ("Suchandra 2021",57,4,68,0), ("Thamizh 2016",4,24,50,50), ("Tibrewal 2010",99,6,69,32),
    ("Tuerlings 2010",26,12,21,13), ("Unal 2017",55,15,24,24), ("Ungvari 1994",18,6,100,22),
    ("Ungvari 1999",18,6,0,0), ("Wetzel and Benkert 1988",10,5,100,None), ("White 2015",3,18,67,33),
    ("Wilson 2015",232,5.8,96,85), ("Yassa 1990",10,6,100,100)]


MID_LO, MID_HI, P_GRADED, MIN_N = 35.0, 65.0, 0.28, 10


def run_published_data():
    """Depth of recovery against dose, and the case-level partial window."""
    from scipy import stats
    ind = sorted([(l, pre, post, 100.0 * (pre - post) / pre)
                  for l, N, pre, sd, post, d in BOT_T2 if N == 1], key=lambda r: r[3])
    red = np.array([r[3] for r in ind]); n = len(red)
    mid = int(((red > MID_LO) & (red < MID_HI)).sum())
    srt = np.sort(red); j = int(np.argmax(np.diff(srt)))
    rows = [(s, N, d, r, m, m / r) for s, N, d, r, m in BOT_T1
            if r not in (None, 0) and m is not None and N >= MIN_N]
    D = np.array([x[2] for x in rows]); Qd = np.array([x[5] for x in rows])
    Rr = np.array([x[3] for x in rows], float)
    lr = stats.linregress(np.log(D), Qd); sp = stats.spearmanr(D, Qd)
    lr2 = stats.linregress(np.log(D), Rr)
    tcrit = float(stats.t.ppf(0.975, len(D) - 2))
    ci = (float(lr.slope - tcrit * lr.stderr), float(lr.slope + tcrit * lr.stderr))
    loo = []
    for i in range(len(D)):
        keep = np.arange(len(D)) != i
        loo.append(float(stats.linregress(np.log(D[keep]), Qd[keep]).pvalue))
    allr = [(d, r) for s, N, d, r, m in BOT_T1 if r is not None and d is not None and N >= MIN_N]
    lr3 = stats.linregress(np.log([x[0] for x in allr]), [x[1] for x in allr])
    return dict(
        cases=[dict(label=l, pre=pre, post=post, reduction=pct) for l, pre, post, pct in ind],
        n_cases=n, n_in_window=mid,
        gap_lo=float(srt[j]), gap_hi=float(srt[j + 1]), gap=float(np.diff(srt)[j]),
        p_binomial=float(stats.binomtest(mid, n, P_GRADED, alternative="less").pvalue),
        bias_curve=[(f, float(P_GRADED * f / (P_GRADED * f + 1 - P_GRADED)),
                     float(stats.binom.pmf(0, n, P_GRADED * f / (P_GRADED * f + 1 - P_GRADED))))
                    for f in (1.0, 0.7, 0.5, 0.3, 0.2, 0.1, 0.05)],
        studies=[dict(study=s, n=N, dose=d, response=r, remission=m, depth=q) for s, N, d, r, m, q in rows],
        k_studies=len(rows), dose_lo=float(D.min()), dose_hi=float(D.max()),
        depth_lo=float(Qd.min()), depth_hi=float(Qd.max()),
        depth_slope=float(lr.slope), depth_p=float(lr.pvalue),
        depth_rho=float(sp.statistic), depth_rho_p=float(sp.pvalue),
        response_slope=float(lr2.slope), response_p=float(lr2.pvalue),
        depth_slope_ci_lo=ci[0], depth_slope_ci_hi=ci[1],
        depth_per_doubling_lo=float(math.log(2) * ci[0]), depth_per_doubling_hi=float(math.log(2) * ci[1]),
        loo_p_min=float(min(loo)), loo_p_max=float(max(loo)),
        k_response_rows=len(allr), response_p_all_rows=float(lr3.pvalue))





def fig3(R, path="Fig3.png"):
    """Published data: depth against dose, the case-level window, and its bound."""
    from scipy import stats
    P = R["published"]
    fig = plt.figure(figsize=(9.6, 3.2))
    gs = fig.add_gridspec(1, 3, wspace=0.36, left=0.07, right=0.98,
                          top=0.88, bottom=0.20)

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.22)
    d = np.array([s["dose"] for s in P["studies"]])
    q = np.array([s["depth"] for s in P["studies"]])
    nn = np.array([s["n"] for s in P["studies"]], float)
    ax.scatter(d, q, s=12 + 90 * nn / nn.max(), color=BLUE, alpha=0.75,
               edgecolors="none", zorder=3)
    lx = np.log(d); xs = np.linspace(d.min(), d.max(), 120)
    lr = stats.linregress(lx, q)
    fit = lr.intercept + lr.slope * np.log(xs)
    s2 = np.sum((q - (lr.intercept + lr.slope * lx)) ** 2) / (len(d) - 2)
    se = np.sqrt(s2 * (1.0 / len(d) + (np.log(xs) - lx.mean()) ** 2
                       / np.sum((lx - lx.mean()) ** 2)))
    ax.fill_between(xs, fit - 1.96 * se, fit + 1.96 * se, color=INK, alpha=0.12,
                    lw=0, zorder=1)
    ax.plot(xs, fit, color=INK, lw=1.4, zorder=2)
    ax.set_xscale("log")
    ax.set_xlabel("highest daily dose (mg lorazepam-equivalent)")
    ax.set_ylabel("remission-to-response ratio")
    ax.set_ylim(-0.08, 1.10)
    ax.text(0.03, 0.06, rf"$P = {P['depth_p']:.2f}$", transform=ax.transAxes, fontsize=8)

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.22)
    red = [c["reduction"] for c in P["cases"]]
    ax.axhspan(MID_LO, MID_HI, color=ORANGE, alpha=0.15, lw=0, zorder=1)
    ax.plot(np.arange(1, len(red) + 1), red, "o", color=BLUE, ms=6, zorder=3)
    ax.set_xlabel("individually reported patient")
    ax.set_ylabel("BFCRS reduction (%)")
    ax.set_ylim(-8, 110); ax.set_xticks(range(1, len(red) + 1))
    ax.text(0.04, 0.46, "window empty", transform=ax.transAxes, fontsize=8)

    ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c", dx=-0.22)
    f = [b[0] for b in P["bias_curve"]]; pr = [b[2] for b in P["bias_curve"]]
    ax.plot(f, pr, "-o", color=GREEN, ms=5)
    ax.axvline(0.2, color=INK, ls=":", lw=1.2)
    ax.text(0.215, 0.10, "fivefold\nsuppression", fontsize=8, color=MUTED)
    ax.set_xlabel("relative publication rate,\npartial versus other cases")
    ax.set_ylabel(r"$P$(no patient in the window)")
    ax.set_ylim(-0.04, 1.04)
    fig.savefig(path); plt.close(fig)
    return path


def fig4(R, path="Fig4.png"):
    """Withdrawal: trajectories, outcome against duration, critical duration."""
    W = R["withdrawal_curves"]
    fig = plt.figure(figsize=(9.6, 3.2))
    gs = fig.add_gridspec(1, 3, wspace=0.36, left=0.07, right=0.98,
                          top=0.88, bottom=0.20)

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.22)
    tr = W["trajectories"]; t = np.array(tr["t"])
    Ts, Tl = tr["T_short"], tr["T_long"]
    ax.axvspan(0, Ts, color=ORANGE, alpha=0.16, lw=0, zorder=1)
    ax.axvspan(Ts, Tl, color=ORANGE, alpha=0.07, lw=0, zorder=1)
    ax.axhline(W["x_plus"], color=INK, ls=":", lw=1.0)
    ax.axhline(W["x_minus"], color=INK, ls=":", lw=1.0)
    ax.plot(t, tr["long"], color=BLUE, ls="-", label=rf"raised for $T = {Tl:g}$")
    ax.plot(t, tr["short"], color=ORANGE, ls="--", label=rf"raised for $T = {Ts:g}$")
    ax.text(t[-1] * 0.985, W["x_plus"] + 0.03, r"$x_+$", ha="right", fontsize=8, color=MUTED)
    ax.text(t[-1] * 0.985, W["x_minus"] + 0.03, r"$x_-$", ha="right", fontsize=8, color=MUTED)
    ax.set_xlim(0, t[-1]); ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel("time"); ax.set_ylabel("arrested stage, $x$")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.62))

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.22)
    oc = W["outcome"]; T = np.array(oc["T"])
    for (key, (col, ls)) in zip(sorted(oc["curves"], key=float, reverse=True), SERIES):
        ax.plot(T, oc["curves"][key], color=col, ls=ls, marker="o", ms=2.2,
                label=rf"$\kappa_{{on}} = {float(key):g}$")
        ax.axvline(oc["T_star"][key], color=col, ls=":", lw=1.0)
    ax.set_xlim(0, T[-1]); ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel("duration of the raised coupling, $T$")
    ax.set_ylabel("stage long after withdrawal")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.36), fontsize=7.5,
              frameon=True, framealpha=1.0, facecolor="white", edgecolor="none")

    ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c", dx=-0.22)
    cr = W["critical"]
    ax.plot(cr["kappa_on"], cr["T_star"], color=GREEN)
    ax.axvline(W["fold"], color=INK, ls=":", lw=1.2)
    ax.text(W["fold"] + 0.0004, 0.90, r"$a_1^2/4$", transform=ax.get_xaxis_transform(),
            fontsize=8, color=MUTED)
    ax.plot([W["kappa_on"]], [W["T_star"]], "o", color=BLUE, ms=5)
    ax.set_yscale("log")
    ax.set_xticks([0.006, 0.010, 0.014, 0.018]); ax.set_xticklabels(["0.006", "0.010", "0.014", "0.018"])
    ax.set_xlabel(r"raised coupling, $\kappa_{on}$")
    ax.set_ylabel(r"critical duration, $T^*$")
    fig.savefig(path); plt.close(fig)
    return path


# ============================================================================
#  PART IV.  Source-data workbook, one sheet per panel
# ============================================================================
def write_source_data(R, path="two_axes_source_data.xlsx"):
    from openpyxl import Workbook
    wb = Workbook(); wb.remove(wb.active)

    def sheet(name, header, rows):
        ws = wb.create_sheet(name[:31]); ws.append(header)
        for r in rows:
            ws.append(list(r))

    ce = R["confinement_examples"]
    keys = list(ce.keys())
    sheet("Fig1b", ["time"] + keys,
          zip(ce[keys[0]]["t"], *[ce[k]["running_max"] for k in keys]))
    sheet("Fig1c", ["tau", "amplitude_multiple", "r0_at_tau", "converted"],
          [(row["tau"], c["mult"], c["r0_at_tau"], c["converted"])
           for row in R["pulse"]["rows"] for c in row["cells"]])
    s = R["propagation_sweep"]
    sheet("Fig1d", ["kappa", "r1_final", "r3_final"], zip(s["kappa"], s["r1"], s["r3"]))
    b = R["branch_curves"]
    sheet("Fig2a", ["kappa", "r1_exact", "r2_exact", "r3_exact",
                    "r1_closed", "r2_closed", "r3_closed",
                    "pct_above_r2", "pct_above_r3"],
          [(k, e[1], e[2], e[3], c[1], c[2], c[3], p[2], p[3])
           for k, e, c, p in zip(b["kappa"], b["exact"], b["closed_form"],
                                 b["percent_above"])])
    c2 = R["regime_curve"]
    sheet("Fig2b", ["a", "kappa_c", "Q"], zip(c2["a"], c2["kappa_c"], c2["Q"]))
    sheet("Fig2b_markers", ["kappa", "a_at_fold", "Q_star"],
          [(k, 2 * math.sqrt(k), Q_star(k)) for k in (0.05, 0.08)])
    ident = R["identification"]; kt = ident["kappa_true"]
    rows = [("0", ident["first_stage_exact"] / kt, ident["first_stage_exact"] / kt,
             ident["first_stage_exact"] / kt,
             1 + ident["two_ratio_kappa_bias_pct"] / 100,
             1 + ident["two_ratio_kappa_bias_pct"] / 100,
             1 + ident["two_ratio_kappa_bias_pct"] / 100)]
    for cv in (0.01, 0.05, 0.10):
        q = ident["noise"][cv] if cv in ident["noise"] else ident["noise"][str(cv)]
        rows.append((f"{cv:.0%}", *[v / kt for v in q["first_stage"]],
                     *[v / kt for v in q["two_ratio"]]))
    sheet("Fig2c", ["noise", "first_stage_q25", "first_stage_q50", "first_stage_q75",
                    "two_ratio_q25", "two_ratio_q50", "two_ratio_q75"], rows)
    s = R["stage_sweep"]
    sheet("FigS1a", ["kappa2", "r1_final", "r2_final", "r3_final"],
          [(k, *f) for k, f in zip(s["kappa2"], s["final"])])
    nc = R["noise_curves"]
    sig = sorted(nc["curves"], key=float)
    sheet("FigS1b", ["time"] + [f"sigma={s_}" for s_ in sig],
          zip(nc["curves"][sig[0]]["t"], *[nc["curves"][s_]["fraction"] for s_ in sig]))
    sheet("FigS1c", ["distance_from_fold", "kappa", "minus_lambda1",
                    "closed_form", "minus_lambda2"],
          [(r["d"], r["kappa"], r["minus_lam1"], r["closed_form"], r["minus_lam2"])
           for r in R["decay_rates"]])
    sheet("FigS2a", ["duty", "kappa_high", "duty_weighted_mean", "predicted", "observed",
                     "mean_equals_kappa_c"],
          [(c["duty"], c["mult"] * A1 ** 2 / 4, c["duty_weighted_mean"],
            c["predicted"], c["observed"], c.get("boundary", False))
           for c in R["modulation"]["cells"]])
    sheet("FigS2b", ["period_over_static", "escape_over_static", "inside_first_phase"],
          [(r["period_over_static"], r["ratio"], r["inside_first_phase"])
           for r in R["period_sweep"]["rows"]])
    e = R["escape"]
    sheet("FigS2c", ["excess", "escape_time"], zip(e["excess"], e["escape_time"]))
    fe = R["full_exponents"]
    rows = []
    for eps in (0.02, 0.0):
        d = fe[eps] if eps in fe else fe[str(eps)]
        for Q0, v in d.items():
            rows.append((float(eps), float(Q0), float(v["a"]), float(v["exponent"])))
    sheet("FigS2c_inset", ["epsilon", "Q0", "a", "exponent"], rows)
    st = R["staircase"]
    sheet("FigS2d", ["t_over_T", "r1", "r2", "r3"],
          zip(st["t_over_T"], *st["Y"]))
    P = R.get("published")
    if P:
        sheet("Fig3a", ["study", "n", "highest_daily_dose_mg", "response_pct",
                        "remission_pct", "depth"],
              [(s["study"], s["n"], s["dose"], s["response"], s["remission"], s["depth"])
               for s in P["studies"]])
        sheet("Fig3b", ["case", "bfcrs_pre", "bfcrs_post", "pct_reduction"],
              [(c["label"], c["pre"], c["post"], c["reduction"]) for c in P["cases"]])
        sheet("Fig3c", ["relative_publication_rate", "expected_window_fraction",
                        "P_none_of_ten"], [(a, b, c) for a, b, c in P["bias_curve"]])
    W = R.get("withdrawal_curves")
    if W:
        tr = W["trajectories"]
        sheet("Fig4a", ["time", "x_raised_for_T%g" % tr["T_short"], "x_raised_for_T%g" % tr["T_long"]],
              zip(tr["t"], tr["short"], tr["long"]))
        oc = W["outcome"]; keys = sorted(oc["curves"], key=float)
        sheet("Fig4b", ["T"] + [f"final_x_kappa_on={k}" for k in keys],
              zip(oc["T"], *[oc["curves"][k] for k in keys]))
        sheet("Fig4b_Tstar", ["kappa_on", "T_star"], [(float(k), oc["T_star"][k]) for k in keys])
        cr = W["critical"]
        sheet("Fig4c", ["kappa_on", "T_star"], zip(cr["kappa_on"], cr["T_star"]))
    S = R.get("structural")
    if S:
        names = list(S["kappa_c"])
        sheet("FigS3a", ["x"] + [f"minus_f_over_1_minus_x_{nm}" for nm in names],
              zip(S["shape"]["x"], *[S["shape"]["h"][nm] for nm in names]))
        sheet("FigS3a_kappa_c", ["kinetics", "threshold_a", "kappa_c_closed_form",
                                 "kappa_c_numerical_maximum", "maximiser"],
              [(nm, float(a), v["closed"], v["numeric"], v["argmax"])
               for nm in names for a, v in S["kappa_c"][nm].items() if isinstance(v, dict)])
        sheet("FigS3b", ["kappa_over_kappa_c"] + [f"final_level_{nm}" for nm in names],
              zip(S["sweep"]["mult"], *[S["sweep"]["final"][nm] for nm in names]))
        prof = {nm: [r for r in S["chains"][nm] if r["N"] == 16][0]["profile"] for nm in names}
        sheet("FigS3c", ["stage"] + [f"final_level_{nm}" for nm in names],
              zip(range(1, 17), *[prof[nm] for nm in names]))
        ex = S["confinement"]["examples"]
        sheet("FigS3d", ["time"] + [f"max_over_min_a_{i + 1}_{e['family']}_{e['form']}_n{e['n']}"
                                    for i, e in enumerate(ex)],
              zip(ex[0]["t"], *[e["max_over_min_a"] for e in ex]))
    wb.save(path)
    return path
# ----------------------------------------------------------------------------
# 13. Self-check against every value printed in the manuscript
# ----------------------------------------------------------------------------
def self_check(R):
    print("\n=== self-check against the printed values ===")
    check("kappa_c at consolidated evidence (a1^2/4)", R["branch"]["kappa_c_a1"], 0.005625, 1e-12)
    A = R["review_additions"]
    check("Remark 1: unstable rest point r+ at kappa=0.01 (printed 0.5828)", A["remark2_r_plus"], 0.5828, 5e-5)
    check("Remark 1: stage 1 from 0.59 recovers (printed 1)", A["remark2_final_from_0.59"][1], 1.0, 1e-3)
    check("Remark 1: stage 2 from 0.59 arrests below a (printed below 0.60)", float(A["remark2_final_from_0.59"][2] < A0), 1.0, 0)
    check("Remark 1: stage 1 from 0.57 stays at r- (printed 0.0172)", A["remark2_final_from_0.57"][1], A["remark2_r_minus"], 1e-3)
    check("Remark 1: stage 1 from 0 stays at r- (printed 0.0172)", A["remark2_final_from_0.00"][1], A["remark2_r_minus"], 1e-3)
    check("Prop 7(ii): T / prediction at delta=1e-6 (printed 0.99)", A["passage_time"][2]["ratio"], 0.99, 5e-3)
    check("Prop 7(ii): T - prediction bounded, delta=1e-4 vs 1e-6 (printed O(1))", A["passage_time"][0]["excess_time"] - A["passage_time"][2]["excess_time"], 0.0, 2.0)
    check("Prop 8: exact two-stage inversion recovers a (printed 0.15000000000001)", A["two_stage_recovered_a"], 0.15, 1e-9)
    check("Prop 8: sensitivity of a to +1% in r2 (printed 5.8%)", 100 * A["two_stage_sens_r2_1pct_a"], 5.8, 0.1)
    check("Prop 8: sensitivity of kappa to +1% in r2 (printed 6.9%)", 100 * A["two_stage_sens_r2_1pct_kappa"], 6.9, 0.1)
    check("Prop 8: sensitivity of a to +1% in r1 (printed -8.8%)", 100 * A["two_stage_sens_r1_1pct_a"], -8.8, 0.1)
    check("Prop 8: sensitivity of kappa to +1% in r1 (printed -9.7%)", 100 * A["two_stage_sens_r1_1pct_kappa"], -9.7, 0.1)
    check("Prop 8: first-stage kappa for +1% in r1 (printed 0.8%)", 100 * A["first_stage_sens_r1_1pct_kappa"], 0.8, 0.05)
    check("kappa_c at depleted evidence (a0^2/4)", R["branch"]["kappa_c_a0"], 0.090, 1e-12)
    check("propagation boundary, printed 0.09000 to five decimals", R["branch"]["propagation_boundary_a0"], 0.090, 2e-5)
    check("closed-form error r2 (printed 2.0%)", 100 * R["branch"]["closed_form_rel_error_r2"], 2.0, 0.15)
    check("closed-form error r3 (printed 4.0%)", 100 * R["branch"]["closed_form_rel_error_r3"], 4.0, 0.3)
    check("analytic residual stage 2 (printed -1.396e-6)", R["branch"]["analytic_residual_stage2"], -1.396e-6, 5e-9)
    check("C(r) on branch (printed 1.02e-10)", R["branch"]["C_on_branch_kappa0.003"], 1.02e-10, 5e-12)
    check("first stage r1 at kappa=0.003 (printed 2.377e-2)", R["branch"]["profile_kappa0.003_a1"][1], 2.377e-2, 5e-6)
    check("pulse boundary a0 (printed a0 to 12 digits)", R["pulse"]["located_boundary"], A0, 1e-9)
    check("per-stage boundary 1 (printed 0.0900000)", R["unequal"]["per_stage_boundaries"][0], 0.09, 5e-6)
    check("per-stage boundary 2 (printed 0.0900000)", R["unequal"]["per_stage_boundaries"][1], 0.09, 5e-6)
    check("per-stage boundary 3 (printed 0.0900000)", R["unequal"]["per_stage_boundaries"][2], 0.09, 5e-6)
    check("kappa_c at chain length 12 (printed 0.005625000000)", R["unequal"]["kappa_c_by_chain_length"][12], 0.005625, 1e-9)
    check("spectrum discrepancy (printed 1.1e-16)", R["spectrum"]["max_abs_discrepancy"], 0.0, 5e-16)
    check("root independence of kappa (printed solver tolerance)", R["root_kappa"]["max_pointwise_root_difference"], 0.0, 1e-8)
    check("confinement: systems reaching threshold (printed 0)", R["confinement"]["reached_threshold"], 0, 0)
    check("confinement: largest rise of running max (printed none)", max(R["confinement"]["largest_rise_of_running_max"], 0.0), 0.0, 1e-9)
    check("heterogeneous thresholds: reached (printed 0)", R["confinement_het"]["reached_min_threshold"], 0, 0)
    check("additive complete graph, S=r (printed 0.100)", R["scope"]["additive_complete_lin_wc"], 0.100, 5e-6)
    check("additive complete graph, sigmoidal S (printed 0.060)", R["scope"]["additive_complete_sig_wc"], 0.060, 5e-6)
    check("symmetric-subspace prediction, S=r", R["scope"]["symmetric_subspace_wc_lin"], 0.100, 1e-12)
    check("symmetric-subspace prediction, sigmoidal S", R["scope"]["symmetric_subspace_wc_sig"], 0.060, 1e-12)
    check("additive on derived chain, r3 (printed 0.376518)", R["scope"]["additive_chain_lin_wc_r3"], 0.376518, 5e-6)
    check("additive on derived chain, r1 (printed 0.979380)", R["scope"]["additive_chain_lin_wc_r1"], 0.979380, 5e-6)
    check("additive on derived chain, root never converts", R["scope"]["additive_chain_max_root"], 0.0, 1e-6)
    check("collapse criterion at a0 (printed 0.040000)", R["collapse"][A0]["bisected"], 0.040000, 5e-7)
    check("collapse criterion at a1 (printed 0.180625)", R["collapse"][A1]["bisected"], 0.180625, 5e-7)
    check("max g/x at a1 equals (1-a1)^2/4 (ref. 11 prints 0.1806)", R["collapse"]["max_g_over_x_at_a1"], 0.180625, 1e-6)
    check("collapse/recovery ratio at a1 (printed 32)", R["collapse"]["ratio_at_a1"], 32.111, 0.01)
    check("first-stage estimator, exact (printed machine precision)", R["identification"]["first_stage_exact"], 0.003, 1e-15)
    check("two-ratio threshold bias (printed -9.4%)", R["identification"]["two_ratio_a_bias_pct"], -9.4, 0.25)
    check("two-ratio coupling bias (printed -11.2%)", R["identification"]["two_ratio_kappa_bias_pct"], -11.2, 0.3)
    check("estimator ratio using a=0.30 (printed 2.19)", R["identification"]["ratio_using_a=0.30"], 2.19, 0.02)
    check("estimator ratio using a0 (printed 4.56)", R["identification"]["ratio_using_a=a0"], 4.56, 0.02)
    check("ratio under 10% threshold error (printed 1.12)", R["identification"]["ratio_10pct_threshold_error"], 1.12, 0.02)
    check("Q*(0.05) in (0,1)", 1.0 if 0 < R["band"]["Q_star"][0.05] < 1 else 0.0, 1.0, 0)
    check("Q*(0.08) in (0,1)", 1.0 if 0 < R["band"]["Q_star"][0.08] < 1 else 0.0, 1.0, 0)
    check("noise barrier (printed 1.7e-4)", R["noise"]["barrier"], 1.7e-4, 2e-5)
    fs = R["band"].get("full_system")
    if isinstance(fs, dict):
        check("fold-to-escape lag, kappa=0.05 narrow (printed 0.003%)",
              fs["kappa=0.05,s=0.01"]["lag_percent"], 0.003, 5e-4)
        check("fold-to-escape lag, kappa=0.08 narrow (printed 0.11%)",
              fs["kappa=0.08,s=0.01"]["lag_percent"], 0.11, 5e-3)
        check("fold-to-escape lag, kappa=0.08 wide (printed 0.002%)",
              fs["kappa=0.08,s=1.0"]["lag_percent"], 0.002, 5e-4)
        check("waiting time, kappa=0.08 narrow (printed 8.8e5)",
              fs["kappa=0.08,s=0.01"]["t_escape"] / 1e5, 8.8, 0.1)
        check("waiting time, kappa=0.05 narrow (printed 4.9e7)",
              fs["kappa=0.05,s=0.01"]["t_escape"] / 1e7, 4.9, 0.1)
        check("waiting time, kappa=0.08 wide (printed 3.4e8)",
              fs["kappa=0.08,s=1.0"]["t_escape"] / 1e8, 3.4, 0.1)
        check("selector-scale factor (printed 380)",
              fs["kappa=0.08,s=1.0"]["t_escape"] / fs["kappa=0.08,s=0.01"]["t_escape"],
              380.0, 15.0)
    check("local slope at the smallest excess (printed 0.501)",
          R["escape"]["local_slope_smallest"], 0.501, 0.01)
    check("regression over the full range (reference 0.529)",
          R["escape"]["fit_full_range"], 0.529, 0.02)
    check("regression up to 5% excess (reference 0.509)",
          R["escape"]["fit_below_5pct"], 0.509, 0.02)
    ctrl = R["escape"]["zero_evidence_rate_control"]
    lo = min(v["eps0_small"] for v in ctrl.values())
    hi = max(v["eps0_small"] for v in ctrl.values())
    check("zero-rate control, smallest small-excess fit (reference 0.527)", lo, 0.527, 0.02)
    check("zero-rate control, largest small-excess fit (reference 0.532)", hi, 0.532, 0.02)
    # Of the 42 schedules one has a duty-weighted mean equal to kappa_c, where
    # the averaged criterion is undecided.  The counts are asserted exactly.
    M = R["modulation"]
    if M["n_cells"] == 42:
        check("modulation: schedules with mean equal to kappa_c (1 of 42)", M["n_boundary"], 1, 0)
        check("modulation: decided schedules following the criterion (41)", M["n_decided_agree"], 41, 0)
        check("modulation: decided schedules in all (41)", M["n_decided"], 41, 0)
        check("modulation: the boundary schedule escapes", M["n_boundary_escape"], 1, 0)
    else:
        check("modulation: decided schedules all follow the criterion (reduced grid)",
              M["n_decided_agree"] / M["n_decided"], 1.0, 0)

    P = R.get("published")
    if P:
        check("published data: studies with N >= 10 (printed 21)", P["k_studies"], 21, 0)
        check("published data: lowest dose (printed 2 mg)", P["dose_lo"], 2.0, 1e-9)
        check("published data: highest dose (printed 20 mg)", P["dose_hi"], 20.0, 1e-9)
        check("depth spans 0.00 (printed)", P["depth_lo"], 0.0, 1e-9)
        check("depth spans 1.00 (printed)", P["depth_hi"], 1.0, 1e-9)
        check("depth on log dose, slope (printed -0.04)", P["depth_slope"], -0.04, 5e-3)
        check("depth on log dose, P (printed 0.77)", P["depth_p"], 0.77, 5e-3)
        check("depth Spearman rho (printed -0.06)", P["depth_rho"], -0.06, 5e-3)
        check("depth Spearman P (printed 0.79)", P["depth_rho_p"], 0.79, 5e-3)
        check("response rate on dose, P (printed 0.31)", P["response_p"], 0.31, 5e-3)
        check("individually reported patients (printed ten)", P["n_cases"], 10, 0)
        check("patients in the 35-65 per cent window (printed none)", P["n_in_window"], 0, 0)
        check("empty interval (printed 58 points)", P["gap"], 58.0, 0.6)
        check("lower edge of the empty interval (printed 23)", P["gap_lo"], 23.0, 0.5)
        check("upper edge of the empty interval (printed 81)", P["gap_hi"], 81.0, 0.5)
        check("binomial P against a graded response (printed 0.037)", P["p_binomial"], 0.037, 5e-4)
        b20 = [b[2] for b in P["bias_curve"] if abs(b[0] - 0.2) < 1e-9][0]
        check("fivefold suppression reproduces the observation", b20, 0.47, 0.02)
        check("slope 95% CI, lower (printed -0.32)", P["depth_slope_ci_lo"], -0.32, 5e-3)
        check("slope 95% CI, upper (printed 0.24)", P["depth_slope_ci_hi"], 0.24, 5e-3)
        check("change per doubling of dose, lower (printed -0.22)", P["depth_per_doubling_lo"], -0.22, 5e-3)
        check("change per doubling of dose, upper (printed 0.17)", P["depth_per_doubling_hi"], 0.17, 5e-3)
        check("leave-one-out: smallest P (printed 0.30)", P["loo_p_min"], 0.30, 5e-3)
        check("rows with a response rate and n >= 10 (printed 31)", P["k_response_rows"], 31, 0)
        check("response rate on dose in those rows (printed P = 0.85)", P["response_p_all_rows"], 0.85, 5e-3)
    Wd = R["withdrawal"]
    check("Cor 1: fold at a=0.60 (printed 0.09)", Wd["fold"], 0.09, 1e-12)
    check("Cor 1: low rest point off treatment (printed 0.10)", Wd["x_minus"], 0.10, 1e-9)
    check("Cor 1: unstable rest point off treatment (printed 0.50)", Wd["x_plus"], 0.50, 1e-9)
    check("Cor 1: critical duration T* (printed 11.48)", Wd["T_star"], 11.48, 5e-3)
    check("Cor 1: state at withdrawal, T=8 (printed 0.383)", Wd["x_at_T8"], 0.383, 5e-4)
    check("Cor 1: after withdrawal at T=8 returns (printed 0.10)", Wd["x_final_T8"], 0.10, 1e-6)
    check("Cor 1: state at withdrawal, T=12 (printed 0.521)", Wd["x_at_T12"], 0.521, 5e-4)
    check("Cor 1: after withdrawal at T=12 recovers (printed 1)", Wd["x_final_T12"], 1.0, 1e-6)
    check("Cor 1: threshold fall to match initial velocity (printed 0.80)", Wd["delta_a_to_match_initial_velocity"], 0.80, 1e-9)
    C = R["coupling_identification"]
    check("Corollary 2: low-predecessor velocity increment", C["low"], 0.051, 1e-12)
    check("Corollary 2: high-predecessor velocity increment", C["high"], 0.091, 1e-12)
    check("Corollary 2: matched contrast recovers coupling", C["exact_coupling"], 0.08, 1e-12)
    check("Corollary 2: maximum rival contrast", C["rival_bound"], 0.011, 1e-12)
    check("Corollary 2: robust coupling lower bound", C["lower_bound"], 0.058, 1e-12)
    check("Corollary 2: bound attained at both matched states", C["sharp_bound_error"], 0, 1e-12)
    check("Corollary 2: third-state velocity increment", C["third"], 0.06875, 1e-12)
    for parameter, got, expected in zip(("coupling", "threshold drop", "direct input"),
                                        C["recovered_parameters"], (0.08, 0.10, 0.010)):
        check(f"Corollary 2: three-state inversion of {parameter}", got, expected, 1e-12)
    Wc = R["withdrawal_curves"]; oc = Wc["outcome"]
    check("Fig. 4: rest level at consolidated evidence (printed 0.025)", Wc["x_minus"], 0.025, 1e-9)
    check("Fig. 4: unstable rest point (printed 0.125)", Wc["x_plus"], 0.125, 1e-9)
    check("Fig. 4: critical duration T* (printed 33.99)", Wc["T_star"], 33.99, 5e-3)
    check("Fig. 4: state at withdrawal, T=25 (printed 0.095)", Wc["x_at_T_short"], 0.095, 5e-4)
    check("Fig. 4: after withdrawal at T=25 returns (printed 0.025)", Wc["x_final_T_short"], 0.025, 1e-6)
    check("Fig. 4: state at withdrawal, T=45 (printed 0.224)", Wc["x_at_T_long"], 0.224, 5e-4)
    check("Fig. 4: after withdrawal at T=45 recovers (printed 1)", Wc["x_final_T_long"], 1.0, 1e-6)
    for key in sorted(oc["curves"], key=float):
        Ts, fin, ts = oc["T"], oc["curves"][key], oc["T_star"][key]
        split = all((f < 0.5) == (T < ts) for T, f in zip(Ts, fin))
        check(f"Fig. 4b: outcome switches at T* for kappa_on = {key}", float(split), 1.0, 0)
    b = R["branch_curves"]
    check("Fig. 2a: closed form over exact at the smallest coupling, r3 (0.00133%)", b["percent_above"][0][3], 0.00133333, 1e-6)
    V = R["v36"]; am = V["amplitude"]
    for A in (0.25, 0.5):
        check(f"prediction 1: collapsed downstream start, A={A}, r1 (printed 0.229)", am[f"r1(0)=0.0,A={A}"]["final"][1], 0.229, 5e-4)
    check("prediction 1: r1(0)=0.5, A=0.25, r1 (0.229)", am["r1(0)=0.5,A=0.25"]["final"][1], 0.229, 5e-4)
    check("prediction 1: r1(0)=0.5, A=0.50, r1 (1)", am["r1(0)=0.5,A=0.5"]["final"][1], 1.0, 1e-6)
    L = V["lemma1"]
    check("Lemma 1: field bound at 0.0901 (printed 7.0e-5)", L[0]["mu"], 7.0e-5, 5e-7)
    check("Lemma 1: eta at 0.0901 (printed 7.8e-4)", L[0]["eta_max"], 7.8e-4, 5e-6)
    check("Lemma 1: field bound at 0.20 (printed 0.047)", L[3]["mu"], 0.047, 1e-9)
    check("Lemma 1: eta at 0.20 (printed 0.235)", L[3]["eta_max"], 0.235, 1e-9)
    for row, printed, tol in zip(L, (627.0, 82.0, 29.0, 9.3), (0.5, 0.5, 0.5, 0.05)):
        check(f"Lemma 1: crossing time at {row['kappa']} (printed {printed:g})", row["crossing_time"], printed, tol)
    check("Lemma 1: crossing times inside the bound", float(all(r["crossing_time"] < r["bound"] for r in L)), 1.0, 0)
    check("arrest depth is the first subcritical stage, all vectors", float(R["unequal"]["arrest_depth_matches_first_subcritical"]), 1.0, 0)
    F = V["threshold_fall"]
    check("Prop 9: target 0.15 on the low branch is reproduced", F[0]["low_root"], 0.15, 1e-9)
    check("Prop 9: target 0.25 is not; low root (printed 0.20)", F[1]["low_root"], 0.20, 1e-9)
    check("Prop 9: threshold fall for target 0.25 (printed to 0.45)", A0 - F[1]["fall"], 0.45, 1e-9)
    check("full system at kappa=0.085: Q (printed 0.0150)", V["full_vs_fixed"]["full"][4], 0.0150, 5e-5)
    check("full system at kappa=0.085: r1 (printed 0.2295)", V["full_vs_fixed"]["full"][1], 0.2295, 5e-5)
    check("fixed threshold at kappa=0.085: r1 (printed 0.2293)", V["full_vs_fixed"]["fixed_r1"], 0.2293, 5e-5)
    check("confined regime: Q after 5e10 (printed 1.5e-5)", V["confined"]["Q_end"], 1.5e-5, 5e-7)
    check("confined regime: r1 after 5e10 (printed 0.0050)", V["confined"]["r1_end"], 0.0050, 5e-5)
    check("confined regime: r1 at full evidence (printed 0.0238)", V["confined"]["r1_at_full_evidence"], 0.0238, 5e-5)
    ex = [e for r in V["stagewise"] for e in r["excess"]]; gp = [p for r in V["stagewise"] for p in r["gap_percent"]]
    check("stage-wise completion: fifteen completions", len(ex), 15, 0)
    check("stage-wise completion: all above the running maximum", float(min(ex) > 0), 1.0, 0)
    check("stage-wise completion: largest excess (printed 0.078)", max(ex), 0.078, 5e-4)
    check("stage-wise completion: in chain order", float(min(gp) > 0), 1.0, 0)
    check("stage-wise completion: largest interval, % of time elapsed (printed 0.54)", max(gp), 0.54, 5e-3)
    for k_, v_ in V["root_boundary"].items():
        check(f"root boundary with no input at kappa={k_}", v_, A0, 1e-9)
    ad = V["additive_collapsed"]
    check("additive chain from the collapsed corner, linear: stays at 0", max(ad["linear"]), 0.0, 1e-12)
    check("additive chain from the collapsed corner, sigmoidal: later stages 1", min(ad["sigmoidal"][1:]), 1.0, 1e-6)
    check("additive chain from the collapsed corner, sigmoidal: root 0", ad["sigmoidal"][0], 0.0, 1e-12)
    ov = V["overlap"]
    check("without Tibrewal 2010: slope (printed -0.05)", ov["Tibrewal 2010"]["slope"], -0.05, 5e-3)
    check("without Tibrewal 2010: P (printed 0.71)", ov["Tibrewal 2010"]["p"], 0.71, 5e-3)
    check("without Narayanaswamy 2012: slope (printed -0.04)", ov["Narayanaswamy 2012"]["slope"], -0.04, 5e-3)
    check("without Narayanaswamy 2012: P (printed 0.76)", ov["Narayanaswamy 2012"]["p"], 0.76, 5e-3)
    if R["noise_curves"]["runs"][0.008]["n_paths"] == 500:
        check("Fig. S1b: paths escaped at sigma=0.008 (printed 481 of 500)", R["noise_curves"]["runs"][0.008]["n_escaped"], 481, 0)
        check("Fig. S1b: paths escaped at sigma=0.002 (printed none)", R["noise_curves"]["runs"][0.002]["n_escaped"], 0, 0)
    st = R["staircase"]["crossings"]
    check("Fig. S2d: r1 crosses a1 (printed 0.31)", st[0]["cross_fraction"], 0.31, 5e-3)
    check("Fig. S2d: r2 crosses a1 (printed 0.65)", st[1]["cross_fraction"], 0.65, 5e-3)
    check("Fig. S2d: r1 from a1 to 0.9 (printed 3.3%)", 100 * (st[0]["reach09_fraction"] - st[0]["cross_fraction"]), 3.3, 0.05)
    check("Fig. S2d: r2 from a1 to 0.9 (printed 3.3%)", 100 * (st[1]["reach09_fraction"] - st[1]["cross_fraction"]), 3.3, 0.05)
    S = R["structural"]
    pr = {"cubic": (0.005625, 0.0900), "skewed quartic": (0.006948, 0.1797),
          "Hill": (0.03619, 0.1325), "piecewise linear": (0.08108, 0.4286)}
    for nm, (k1, k0) in pr.items():
        K = S["kappa_c"][nm]
        check(f"Prop 10: kappa_c at a1, {nm} (printed {k1:g})", K[f"{A1}"]["closed"], k1, 5e-6 if k1 < 0.01 else 5e-5)
        check(f"Prop 10: kappa_c at a0, {nm} (printed {k0:g})", K[f"{A0}"]["closed"], k0, 5e-5)
        check(f"Prop 10: closed form equals the numerical maximum, {nm}", max(abs(K[f"{a}"]["closed"] - K[f"{a}"]["numeric"]) for a in (A1, A0)), 0.0, 1e-9)
        check(f"Prop 10: kappa_c increases with the threshold, {nm}", float(K["increasing_in_a"]), 1.0, 0)
        sw = S["sweep"]; m = sw["mult"]; fin = sw["final"][nm]; low = sw["low_root"][nm]
        check(f"Prop 10: below kappa_c the stage rests at the low rest point, {nm}", max(abs(f - l) for mm, f, l in zip(m, fin, low) if mm < 1), 0.0, 1e-6)
        check(f"Prop 10: above kappa_c the stage recovers, {nm}", min(f for mm, f in zip(m, fin) if mm > 1), 1.0, 1e-6)
        ch = S["chains"][nm]
        check(f"Prop 10: every chain length recovers when all couplings exceed kappa_c, {nm}", min(r["all_supercritical_min"] for r in ch), 1.0, 1e-6)
        check(f"Prop 10: stages before the subcritical one recover, {nm}", min(r["before_min"] for r in ch), 1.0, 1e-6)
        check(f"Prop 10: the subcritical stage rests at its low rest point, {nm}", max(abs(r["at_m"] - r["bound"]) for r in ch), 0.0, 1e-6)
        check(f"Prop 10: every later stage stays below it, {nm}", float(all(r["after_max"] <= r["bound"] for r in ch if r["after_max"] == r["after_max"])), 1.0, 0)
        ad = S["additive"][nm]
        check(f"outside the class: additive drive below w* leaves the chain failed, {nm}", ad["final_max"]["0.9"], 0.0, 1e-6)
        check(f"outside the class: additive drive above w* converts it, {nm}", float(ad["final_max"]["1.1"] > 0.99), 1.0, 0)
        ce = S["ceiling"][nm]
        check(f"Prop 10: falling threshold does not carry the stage above its ceiling, {nm}", max(ce["max_reached"] - ce["xi"], 0.0), 0.0, 1e-9)
    check("Prop 10: ratio kappa_c(a0)/kappa_c(a1), skewed quartic (printed 25.9)", S["kappa_c"]["skewed quartic"]["ratio_a0_over_a1"], 25.9, 0.05)
    check("Prop 10: ratio, Hill (printed 3.66)", S["kappa_c"]["Hill"]["ratio_a0_over_a1"], 3.66, 5e-3)
    check("Prop 10: ratio, piecewise linear (printed 5.29)", S["kappa_c"]["piecewise linear"]["ratio_a0_over_a1"], 5.29, 5e-3)
    check("Prop 10: low rest point at 0.8 kappa_c, skewed quartic (printed 0.0474)", S["ceiling"]["skewed quartic"]["xi"], 0.0474, 5e-5)
    check("Prop 10: low rest point at 0.8 kappa_c, Hill (printed 0.0398)", S["ceiling"]["Hill"]["xi"], 0.0398, 5e-5)
    check("Prop 10: low rest point at 0.8 kappa_c, piecewise linear (printed 0.0609)", S["ceiling"]["piecewise linear"]["xi"], 0.0609, 5e-5)
    cf = S["confinement"]
    if cf["n_graphs"] == 240:
        check("Prop 10: mixed-kinetics graphs integrated (printed 240)", cf["n_graphs"], 240, 0)
    check("Prop 10: mixed-kinetics graphs reaching the smallest threshold (printed none)", cf["n_reached"], 0, 0)
    check("Prop 10: largest rise of the running maximum, mixed kinetics", cf["largest_rise"], 0.0, 1e-9)
    dg = S["dags"]
    check("Prop 10: acyclic graphs, units predicted to recover that did", dg["recover_observed"], dg["recover_predicted"], 0)
    check("Prop 10: acyclic graphs, units predicted to arrest that stayed within the bound", dg["arrest_within_bound"], dg["arrest_predicted"], 0)
    if dg["n_dags"] == 120:
        check("Prop 10: acyclic graphs integrated (printed 120)", dg["n_dags"], 120, 0)
        check("Corollary 4: units whose own and ancestral weights are all supercritical (printed 373)", dg["all_supercritical"], 373, 0)
    check("Corollary 4: all of these are within 1e-6 of 1 at the endpoint", dg["all_supercritical_near_one"], dg["all_supercritical"], 0)
    check("Corollary 4: every unit left unclassified by the local rules has a subcritical ancestor", dg["undecided_with_subcritical_ancestor"], dg["undecided"], 0)
    es = S["escape"]
    if len(es["cubic"]["T"]) == 6:
        for nm in ("cubic", "skewed quartic", "Hill"):
            check(f"Prop 10: escape exponent at a smooth maximum, {nm} (printed -0.50)", es[nm]["exponent"], -0.50, 0.01)
        check("Prop 10: logarithmic passage at the kink, slope (printed 2.01)", es["piecewise linear"]["log_slope"], es["piecewise linear"]["log_slope_predicted"], 0.01)
        check("Prop 10: predicted logarithmic slope 2/(1 - kappa_c^2) (printed 2.01)", es["piecewise linear"]["log_slope_predicted"], 2.01, 5e-3)
    n_ok = sum(c["ok"] for c in CHECKS)
    print(f"\n{n_ok}/{len(CHECKS)} checks passed")
    return n_ok == len(CHECKS)



# ============================================================================
#  PART V.  Print formats and entry point
# ============================================================================

# ----------------------------------------------------------------------------
#  Print formats (--print-figures)
# ----------------------------------------------------------------------------
def _flatten_alpha(fig):
    """Replace every partially transparent colour by the opaque colour it shows on white.

    EPS has no transparency, and a partially transparent artist is written
    fully opaque, so a 12 per cent band would be drawn solid and hide what
    lies on it.  c' = alpha * c + (1 - alpha) is what the PNG and TIFF show.
    """
    from matplotlib import colors as mc
    from matplotlib.collections import Collection
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    def flat(rgba):
        rgba = np.atleast_2d(np.asarray(rgba, float)).copy()
        al = rgba[:, 3:4]
        rgba[:, :3] = al * rgba[:, :3] + (1 - al)
        rgba[:, 3] = np.where(rgba[:, 3] > 0, 1.0, 0.0)
        return rgba

    for art in fig.findobj():
        if isinstance(art, Collection):
            fc, ec = art.get_facecolor(), art.get_edgecolor()
            if (len(fc) and np.any((fc[:, 3] > 0) & (fc[:, 3] < 1))) or \
               (len(ec) and np.any((ec[:, 3] > 0) & (ec[:, 3] < 1))):
                art.set_alpha(None)
                if len(fc): art.set_facecolor(flat(fc))
                if len(ec): art.set_edgecolor(flat(ec))
        elif isinstance(art, Patch):
            fc, ec = mc.to_rgba(art.get_facecolor()), mc.to_rgba(art.get_edgecolor())
            if 0 < fc[3] < 1 or 0 < ec[3] < 1:
                art.set_alpha(None)
                art.set_facecolor(tuple(flat(fc)[0])); art.set_edgecolor(tuple(flat(ec)[0]))
        elif isinstance(art, Line2D):
            al = art.get_alpha()
            if al is not None and 0 < al < 1:
                c = flat(mc.to_rgba(art.get_color(), al))[0]
                art.set_alpha(None); art.set_color(tuple(c))


def write_print_figures(R, width_mm=174.0, dpi=600, font="Liberation Sans",
                        formats=("eps", "tiff", "png")):
    """Redraw Fig1 ... Fig4 and FigS1 ... FigS3 in print formats (EPS with embedded fonts, TIFF, PNG).

    The figure functions above are reused unchanged.  Only the figure size, the
    lettering and the output format are set here: each figure is drawn at its
    final printed width so that the lettering is 8-9 pt on the page, in a
    Helvetica/Arial-compatible sans serif (Liberation Sans by default, embedded
    in the EPS as a Type 42 font).  Panel labels are lower case.  Width,
    resolution, font and formats are options, so the same code serves whatever
    a publisher asks for.
    """
    import matplotlib.figure, matplotlib.ticker as mticker
    native_w = 9.6                                   # inches, as in every figure function
    scale = (width_mm / 25.4) / native_w             # final / native
    plt.rcParams.update({
        "font.family": font, "mathtext.fontset": "custom",
        "mathtext.rm": font, "mathtext.it": font + ":italic",
        "mathtext.bf": font + ":bold",
        "font.size": 8.5, "axes.labelsize": 8.5, "axes.titlesize": 8.5,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "lines.linewidth": 1.2, "axes.linewidth": 0.6,
        "savefig.dpi": dpi, "figure.dpi": 150,
        "ps.fonttype": 42, "pdf.fonttype": 42,
    })

    _figure = plt.figure
    def figure(*a, **k):
        if "figsize" in k:
            w, h = k["figsize"]; k["figsize"] = (w * scale, h * scale)
        return _figure(*a, **k)
    plt.figure = figure

    def _panel_label(ax, s, dx=-0.16, dy=1.06):
        ax.text(dx, dy, s.lower(), transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="top", ha="left")
    _saved_label = globals()["panel_label"]
    globals()["panel_label"] = _panel_label

    # On log axes the minor tick labels (2x10^0, 3x10^0, ...) collide at the
    # reduced printed width; keep the major labels only.
    _savefig = matplotlib.figure.Figure.savefig
    def savefig(self, *a, **k):
        if a and str(a[0]).lower().endswith(".eps"):
            _flatten_alpha(self)
        for ax in self.axes:
            for axis, sc in ((ax.xaxis, ax.get_xscale()), (ax.yaxis, ax.get_yscale())):
                if sc == "log":
                    lo, hi = axis.get_view_interval()
                    ticks = [t for t in (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5,
                                         1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
                             if lo <= t <= hi]
                    if 2 <= len(ticks) <= 7:
                        axis.set_major_locator(mticker.FixedLocator(ticks))
                        axis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
                    axis.set_minor_formatter(mticker.NullFormatter())
        if a and str(a[0]).lower().endswith(".png"):
            k["dpi"] = 300
        elif a and str(a[0]).lower().endswith((".tiff", ".tif")):
            k.setdefault("pil_kwargs", {"compression": "tiff_lzw"})
        return _savefig(self, *a, **k)
    matplotlib.figure.Figure.savefig = savefig

    try:
        for k, fn in (("1", fig1), ("2", fig2), ("3", fig3), ("4", fig4), ("S1", figS1), ("S2", figS2), ("S3", figS3)):
            for ext in formats:
                fn(R, path=f"Fig{k}.{ext}")
                plt.close("all")
            print("wrote", ", ".join(f"Fig{k}.{e}" for e in formats))
    finally:
        plt.figure = _figure
        globals()["panel_label"] = _saved_label
        matplotlib.figure.Figure.savefig = _savefig
    print(f"width {width_mm} mm (scale {scale:.2f} of the native 9.6 in); lettering 8-8.5 pt")


# ----------------------------------------------------------------------------
# v3: the preprint manuscript text, its formatting audit and the docx
# renderer that earlier versions carried here were removed.  The manuscript is
# maintained separately; this script reproduces its numbers, figures and
# source data only.
# ----------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(
        description="Reproduce every reported value, Figs. 1-4, Supplementary Figs. S1-S3 and the source data.")
    ap.add_argument("--quick", action="store_true",
                    help="reduced sample sizes; the structure of every run is unchanged")
    ap.add_argument("--no-figures", action="store_true",
                    help="skip the figures and the source-data workbook")
    ap.add_argument("--figures-only", action="store_true",
                    help="redraw the figures from an existing two_axes_results.json")
    ap.add_argument("--print-figures", action="store_true",
                    help="write Fig1-Fig4 and FigS1-FigS3 in print formats from an existing two_axes_results.json")
    ap.add_argument("--width-mm", type=float, default=174.0,
                    help="printed width for --print-figures (default 174)")
    ap.add_argument("--dpi", type=int, default=600,
                    help="raster resolution for --print-figures (default 600)")
    ap.add_argument("--font", default="Liberation Sans",
                    help="lettering for --print-figures (default Liberation Sans)")
    ap.add_argument("--formats", default="eps,tiff,png",
                    help="comma-separated formats for --print-figures (default eps,tiff,png)")
    # parse_known_args so that the script also runs when pasted into a notebook
    # cell (Jupyter/Colab pass kernel arguments such as -f ... in sys.argv).
    args, _ = ap.parse_known_args()
    q = args.quick
    t0 = time.time()
    if args.print_figures:
        with open("two_axes_results.json") as fh:
            R = json.load(fh)
        fmts = [f.strip() for f in args.formats.split(",") if f.strip()]
        write_print_figures(R, args.width_mm, args.dpi, args.font, fmts)
        return 0
    if args.figures_only:
        with open("two_axes_results.json") as fh:
            R = json.load(fh)
        for fn in (fig1, fig2, fig3, fig4, figS1, figS2, figS3):
            print("wrote", fn(R))
        print("wrote", write_source_data(R))
        return 0
    R = {}
    print("=== 1. confinement below threshold ===")
    R["confinement"] = run_confinement(25 if q else 100)
    R["confinement_het"] = run_confinement_heterogeneous(40 if q else 200)
    R["confinement_examples"] = run_confinement_examples()
    R["reverse_counterexample"] = run_reverse_counterexample()
    R["root_kappa"] = run_root_kappa_independence()
    print("=== 2. root pulse ===");              R["pulse"] = run_pulse_sweep()
    print("=== 3. partial branch ===");          R["branch"] = run_branch()
    R["propagation_sweep"] = run_propagation_sweep()
    R["branch_curves"] = run_branch_curves()
    R["regime_curve"] = run_regime_curve()
    print("=== 4. unequal coupling ===");        R["unequal"] = run_unequal()
    R["stage_sweep"] = run_stage_sweep()
    print("=== 5. spectrum ===");                R["spectrum"] = run_spectrum()
    R["decay_rates"] = run_decay_rates()
    print("=== 6. intermediate band ===");       R["band"] = run_band(q)
    print("=== 7. escape scaling ===");          R["escape"] = run_escape_scaling(q)
    R["full_exponents"] = run_full_exponents(q)
    R["staircase"] = run_staircase()
    print("=== 8. identification ===");          R["identification"] = run_identification(quick=q)
    print("=== 9. intermittent modulation ==="); R["modulation"] = run_modulation(q)
    R["period_sweep"] = run_period_sweep(quick=q)
    print("=== 10. noise on the branch ===");    R["noise"] = run_noise(quick=q)
    R["noise_curves"] = run_noise_curves(quick=q)
    print("=== 11. scope of confinement (Supplementary Note Confinement) ==="); R["scope"] = run_scope()
    print("=== 12. collapse criterion (not used in the manuscript) ==="); R["collapse"] = run_collapse()
    print("=== 13. v2 additions (Remark 1, Prop. 7(ii), Prop. 8) ==="); R["review_additions"] = run_review_additions()
    print("=== 14. published aggregate data (Results, Fig. 3) ===")
    R["published"] = run_published_data(); P = R["published"]
    print("      %d studies, depth %.2f to %.2f, uncorrelated with dose (P = %.2f)"
          % (P["k_studies"], P["depth_lo"], P["depth_hi"], P["depth_p"]))
    print("      %d individual patients, %d in the 35-65 per cent window, binomial P = %.3f"
          % (P["n_cases"], P["n_in_window"], P["p_binomial"]))

    print("=== 15. withdrawal criterion (Corollary 1, Supplementary Note Withdrawal and predecessor contrast) ===")
    R["withdrawal"] = run_withdrawal()
    R["withdrawal_curves"] = run_withdrawal_curves()
    print("=== 16. matched-state coupling identification (Corollary 2) ===")
    R["coupling_identification"] = run_coupling_identification()

    print("=== 17. computations added in v3.6.0 ===")
    R["v36"] = run_v36_additions(q)

    print("=== 18. structural robustness (Proposition 10, Supplementary Note Structural robustness) ===")
    R["structural"] = run_structural_robustness(q)

    ok = self_check(R)

    if not args.no_figures:
        print("\n=== figures and source data ===")
        for fn in (fig1, fig2, fig3, fig4, figS1, figS2, figS3):
            print("  wrote", fn(R))
        print("  wrote", write_source_data(R))

    R["_meta"] = dict(quick=q, seconds=time.time() - t0, all_checks_passed=bool(ok))
    with open("two_axes_results.json", "w") as fh:
        json.dump(R, fh, indent=1, default=str)
    print(f"\nwrote two_axes_results.json  ({time.time() - t0:.1f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
