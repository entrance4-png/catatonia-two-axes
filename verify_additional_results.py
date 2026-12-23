"""Independent checks accompanying v3.7.2.

Run with Python 3 and NumPy, SciPy and openpyxl, for example
    python verify_additional_results.py source_data/Supplementary_Data_1.xlsx

The workbook is read only.
These checks supplement the 237 internal checks in the original script.
This file does not alter the manuscript, the original code or its output.
"""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.stats import linregress


def check_overlap(workbook):
    """Section 3.4, OLS re-estimated directly from the figure data."""
    wb = load_workbook(workbook, read_only=True, data_only=True)
    try:
        records = list(wb["Fig3a"].values)[1:]
    finally:
        wb.close()
    if len(records) != 21:
        raise ValueError("Fig3a should have 21 study rows")
    studies = ("Tibrewal 2010", "Narayanaswamy 2012")
    for excluded, target in zip(
        ((), studies[:1], studies[1:], studies), (0.77, 0.71, 0.76, 0.70)
    ):
        data = [
            (np.log(dose), remission / response)
            for study, n, dose, response, remission, ratio in records
            if study not in excluded
        ]
        if len(data) != 21 - len(excluded):
            raise ValueError("Unexpected study labels or repeated rows")
        fit = linregress(*zip(*data))
        print(f"Excluded {excluded or 'none'}  n={len(data)}  "
              f"slope={fit.slope:.9f}  P={fit.pvalue:.9f}")
        if round(fit.pvalue, 2) != target:
            raise ArithmeticError("Regression does not match the manuscript")


def check_graphs():
    """Supplementary Note "Structural robustness". Enumerate ancestors separately from local labels."""
    rng = np.random.default_rng(20261223)
    # Section 18 of the original script uses a single random stream. Advance it
    # through the 240 confinement graphs without doing any ODE integration.
    for _ in range(240):
        n = int(rng.integers(3, 31))
        rng.uniform(1e-9, 1, size=(n, n))
        rng.choice([0, 0.5, 3, 30], size=(n, n), p=[1/3, 2/9, 2/9, 2/9])
        rng.uniform(0.2, 0.8, n)
        rng.integers(0, 4, n)
        rng.uniform(0.0, 0.999, n)

    counts, combinations = Counter(), Counter()
    for _ in range(120):
        n = int(rng.integers(5, 13))
        parents = [set()]
        weights = [np.inf]  # Source excluded from the minimum test.
        labels = ["R"]
        for k in range(1, n):
            number = int(rng.integers(1, min(k, 3) + 1))
            incoming = set(rng.choice(k, size=number, replace=False))
            parents.append(incoming)
            ratio = 0.8 if rng.random() < 0.3 else 1.5
            weights.append(ratio)
            rng.dirichlet(np.ones(number))  # Positive shares, no change of total.
            kinds = {labels[j] for j in incoming}
            if ratio <= 1 or kinds == {"S"}:
                label = "S"
            elif kinds == {"R"}:
                label = "R"
            else:
                label = "U"
                combinations["".join(sorted(kinds))] += 1
            labels.append(label)
            counts[label] += 1

            ancestors, stack = {k}, [k]
            while stack:
                unseen = parents[stack.pop()] - ancestors
                stack.extend(unseen)
                ancestors.update(unseen)
            exact = min(weights[j] for j in ancestors) > 1
            if exact != (label == "R"):
                raise ArithmeticError("Mismatch in Corollary 4")
    print(f"Local labels {dict(counts)}  Parent labels for U {dict(combinations)}")
    if counts != {"R": 373, "S": 402, "U": 183} or combinations != {
        "RS": 107, "RSU": 10, "RU": 18, "SU": 25, "U": 23
    }:
        raise ArithmeticError("Unexpected graph counts")
    print("117 U nodes have both R and S parents. 76 U nodes have a U parent.")
    print("10 U nodes belong to both groups. The remaining 66 after the first group all have a U parent.")


def check_schedule(period, raised, horizon=60_000.0):
    """Supplementary Note "Intermittent coupling". Integrate each constant phase separately."""
    a, base, on = 0.15, 0.003, 1.715
    mean = base + (raised - base) * on / period

    def drift(x, previous, k):
        return x * (1 - x) * (x - a) + k * (previous - x)

    # From the fully recovered root, find successive low equilibria at baseline.
    start = [1.0]
    for _ in range(3):
        start.append(brentq(drift, 0.0, a/2, args=(start[-1], base), xtol=1e-16))
    y = start[1:]
    peak = y[0]

    def rhs(t, state, k):
        x1, x2, x3 = state
        return drift(x1, 1.0, k), drift(x2, x1, k), drift(x3, x2, k)

    def crosses(t, state, k):
        return state[2] - a

    crosses.terminal = True
    crosses.direction = 1
    for cycle in range(int(np.ceil(horizon / period))):
        for offset, length, k in ((0.0, on, raised), (on, period - on, base)):
            start_time = cycle * period + offset
            duration = min(length, horizon - start_time)
            if duration <= 0:
                break
            sol = solve_ivp(rhs, (0, duration), y, args=(k,), method="DOP853",
                            rtol=1e-12, atol=1e-15, events=crosses)
            if not sol.success:
                raise RuntimeError(sol.message)
            y = sol.y[:, -1]
            # The first stage obeys an autonomous scalar ODE in each phase,
            # so its maximum occurs at one of the phase endpoints.
            peak = max(peak, y[0])
            if sol.t_events[0].size:
                crossing = start_time + sol.t_events[0][0]
                print(f"Period {period:.2f}  mean={mean:.8f}  "
                      f"r3 crosses a at t={crossing:.6f}")
                return crossing, peak
    print(f"Period {period:.2f}  mean={mean:.8f}  "
          f"no r3 crossing through t={horizon:g}  max r1={peak:.10f}")
    return None, peak


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="source-data workbook, e.g. source_data/Supplementary_Data_1.xlsx")
    args = parser.parse_args()
    check_overlap(args.workbook)
    check_graphs()
    first, _ = check_schedule(4.90, 0.0104988)
    second, peak = check_schedule(2.45, 0.0067494)
    if first is None or round(first) != 4704 or second is not None or peak >= 0.076:
        raise ArithmeticError("Unexpected intermittent coupling result")
    print("All supplementary calculations completed.")


if __name__ == "__main__":
    main()
