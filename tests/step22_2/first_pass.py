"""SPEC_22 Step 2: the first pass of `voyager_fit_3` alone, at the other end of the range the hinge rule must hold
over (section 3b item 2), and the tabulation's search (item 1). No fit is run.

Run from the repository root: `python tests/step22_2/first_pass.py`. Writes `reports/step22_2/first_pass.log` and
`first_pass.pkl`.

1. The points per layer at the starting state, the initial hypothesis on the fit's basis, by the truncation
   tolerance (`driver.find_points`).
2. One linearization there as the fit makes it: the targets' runs from the fit's anchor at those points, the
   product's reference (no level offset yet) and its section at every delivered latitude, the one-sided rows.
3. The pass's solve, settled (`driver.settle`), and the stability outcome by the rows' own linear prediction: the
   layers over the adiabat before and after, and how far past it the layers that were over come to rest.
"""

from __future__ import annotations

import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casspian.tools.wind.estimation import driver, solver

HERE = Path("reports/step22_2")
CONTROL = Path("fits/voyager_fit_3/voyager_fit_3.toml")
LINES = []


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def main() -> int:
    HERE.mkdir(parents=True, exist_ok=True)
    began = time.time()
    problem = driver.read_control(CONTROL)
    field = problem.everywhere
    say("SPEC_22 Step 2: the first pass of voyager_fit_3 alone (no fit is run)")
    say(f"the control file read and the prior built: {time.time() - began:.0f} s; stability rows at {field.latitudes_deg.size} "
        f"latitudes, tolerance {field.tolerance}, sigma {field.sigma}, width {field.width}; truncation tolerance "
        f"{problem.tabulation.tolerance_K} K")
    start = problem.basis.project(driver.base_shear(problem), problem.lat, problem.pressure)
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        began = time.time()
        driver.find_points(problem, start, pool)
        tab = problem.tabulation
        say()
        say(f"1. The tabulation at the starting state ({time.time() - began:.0f} s):")
        for test in tab.tests:
            say(f"   {test['points']} against {test['points'] // 2} point(s) per layer: largest difference in layer mean T "
                + ", ".join(f"{k} {v:.3f} K" for k, v in test["estimate_K"].items()))
        say(f"   found: {tab.points} points per layer; the fit's anchors made: "
            + ", ".join(f"{n} per layer {a['pressure_Pa'].size} levels" for n, a in sorted(tab.anchors.items())))
        began = time.time()
        current = driver.linearize(problem, start, problem.directory / "work", pool)
        say()
        say(f"2. One linearization at the starting state ({time.time() - began:.0f} s): {current.observed.y.size} observation rows, "
            f"{current.field_start} one-sided rows at the targets, {current.constraint.z.size - current.field_start} at the delivered "
            f"latitudes; the product's reference itself, smallest margin {current.reference_margin.min():+.5f}")
    first = driver.outcome(problem, current.excess)
    say(f"   stability of the product's section there: {driver.describe_outcome(first)}")
    began = time.time()
    solution, weighted, weights = driver.settle(problem, current)
    dx = solution.state - start
    free, _, _ = solver.robust(problem.prior, start, current.observed, problem.huber_threshold)
    rows = current.constraint
    without = driver.on_grid(current, rows.predicted(free.state - start)[current.field_start:])
    after = driver.on_grid(current, rows.predicted(dx)[current.field_start:])
    with np.errstate(invalid="ignore"):
        watched = (current.excess > 0.0) | (without > 0.0)
        over_first = current.excess > 0.0
    predicted = driver.outcome(problem, after, watched)
    say()
    say(f"3. The pass's solve, settled ({time.time() - began:.0f} s; {int((weighted.groups == 'stability').sum())} live one-sided rows "
        "in the settled blocks), by the rows' own linear prediction:")
    say(f"   without any one-sided row: {int(np.nansum(without > 0))} delivered layers over the adiabat, largest excess "
        f"{np.nanmax(without):+.5f}")
    say(f"   with them: {driver.describe_outcome(predicted)}")
    past = -after[watched & np.isfinite(after)]
    say(f"   the {past.size} layers that were over or would be: more than the tolerance past the adiabat {int((past > field.tolerance).sum())}; "
        f"percentiles of how far past (50, 90, 100): {np.percentile(past, 50):.5f}, {np.percentile(past, 90):.5f}, {past.max():.5f}")
    past_first = -after[over_first & np.isfinite(after)]
    say(f"   of them, the {past_first.size} over the adiabat at the linearization itself: more than the tolerance past it "
        f"{int((past_first > field.tolerance).sum())}; the farthest {past_first.max():.5f}")
    own = problem.pressure_out >= problem.pressure.min() * (1 - 1e-12)
    band = (problem.pressure_out[own] >= 20.0) & (problem.pressure_out[own] <= 1.3e5)
    du = problem.basis.wind_change(dx - (free.state - start), problem.lat, problem.pressure_out[own])
    say(f"   the wind against the solve without the rows, 0.2 mbar to 1.3 bar: largest change {np.abs(du[:, band]).max():.2f} m/s; "
        "the pass's own change in the wind, largest "
        f"{np.abs(problem.basis.wind_change(dx, problem.lat, problem.pressure_out[own])[:, band]).max():.1f} m/s")
    pickle.dump({"tests": tab.tests, "points": tab.points, "excess": current.excess, "without": without, "after": after,
                 "watched": watched, "latitudes_deg": field.latitudes_deg, "nodes_Pa": field.nodes,
                 "reference_margin": current.reference_margin}, open(HERE / "first_pass.pkl", "wb"))
    (HERE / "first_pass.log").write_bytes(("\n".join(LINES) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
