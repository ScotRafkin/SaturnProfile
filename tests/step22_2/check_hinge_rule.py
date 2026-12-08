"""SPEC_22 Step 2 item 2 (section 3b): the hinge rule tried before anything is run with it.

Run from the repository root after Step 1's acceptance script (it reads `reports/step22_1/final.pkl`):
`python tests/step22_2/check_hinge_rule.py`. Writes `reports/step22_2/hinge_rule.log`.

The rule: `sigma = width = tolerance / 4` (`stability.hinge_keys`), tolerance 0.002. The outcome wanted: no delivered
layer over the normal adiabat, and none that was over it moved more than the tolerance past it.

Tried here on one linearization, `voyager_fit_2`'s final one, with the rows of the product's section
(`sections/voyager_fit_2_product`, 71 latitudes) formed by the fit's own classes: the rows are settled by the
fit's own convex minimization (`stability.settle`), and the layers that are over the adiabat without the rows are
followed. The same with narrower hinges, which separates what the hinge's width does from what the state's
resolution does: the shear's basis has knots every 0.5 in ln p and 2.5 deg, so one layer's slope cannot move alone.
The first try, the solve repeated with the hinge at its own prediction, diverged at tolerance / 4 (60 repeats, slopes
moving by order one); `--repeat` shows it.
"""

from __future__ import annotations

import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr

from casspian.tools.estimation import driver, solver
from casspian.tools.estimation.gradient import Systematic
from scipy.linalg import cho_solve

from casspian.tools.estimation import stability
from casspian.tools.estimation.stability import GROUP as STABILITY, FieldStability

HERE = Path("reports/step22_2")
CONTROL = Path("fits/voyager_fit_2/voyager_fit_2.toml")
SECTION = Path("sections/voyager_fit_2_product/voyager_fit_2_product_section.nc")
TOLERANCE = 0.002
LINES = []


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def repeated(prior, state, observed, constraint, threshold, sweeps=60):
    """The first try: the solve repeated with the hinge at its own prediction until no row's `z` moves by a hundredth
    of the width. Returns the solution, the state change and the count of sweeps."""
    dx = np.zeros(state.size)
    for sweep in range(1, sweeps + 1):
        blocks = solver.concatenate([observed, constraint.block(dx)])
        solution, _, _ = solver.robust(prior, state, blocks, threshold, exempt=(STABILITY,))
        new = solution.state - state
        moved = float(np.max(np.abs(constraint.D @ (new - dx))))
        dx = new
        if moved < 0.01 * constraint.width:
            return solution, dx, sweep, moved
    return solution, dx, sweeps, moved


def main():
    HERE.mkdir(parents=True, exist_ok=True)
    kept = pickle.load(open("reports/step22_1/final.pkl", "rb"))
    problem = driver.read_control(CONTROL)
    # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
    # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
    problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], kept["sizes"].values())))
    state = np.asarray(kept["state"], dtype="float64")
    blocks = kept["blocks"]
    data = blocks.groups != STABILITY
    observed = solver.Blocks(blocks.y[data], blocks.h[data], blocks.H[data], blocks.R[np.ix_(data, data)], blocks.groups[data])

    with xr.open_dataset(SECTION) as handle:
        section = handle.load()
    lat_s = np.asarray(section["latitude_planetocentric_deg"].values, dtype="float64")
    labels = np.asarray(section["pressure_label_Pa"].values, dtype="float64")
    cache = HERE / "hinge_rule_weights.npy"
    if cache.exists():
        unit = np.load(cache)
    else:
        start = time.time()
        wind = driver.wind_dataset(problem, state)
        chunks = np.array_split(np.arange(labels.size), driver.WORKERS)
        with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
            unit = np.vstack(list(pool.map(driver._weight_job, [(wind, problem.composition, problem.gravity, problem.rotation,
                                                                  labels[c], problem.lat.size) for c in chunks if c.size])))
        np.save(cache, unit)
        print(f"the balance weights on the section's {labels.size} labels: {time.time() - start:.0f} s", flush=True)

    say("SPEC_22 Step 2: the hinge rule, sigma = width = tolerance / 4, tried on voyager_fit_2's final linearization")
    say(f"the rows: the product's section, {lat_s.size} latitudes; tolerance {TOLERANCE}")
    # The observations and the prior alone: a Gaussian in the state, Huber's weights as that solve leaves them.
    _, weighted, _ = solver.robust(problem.prior, state, observed, problem.huber_threshold)
    free = solver.linearized(problem.prior, state, weighted)
    m = free.state - state
    results = {}
    for fraction in ((4.0,) if "--repeat" in sys.argv else (4.0, 16.0, 64.0, 0.4)):
        sigma = width = TOLERANCE / fraction
        field = FieldStability(sigma, width, TOLERANCE, problem.composition, lat_s, float(problem.radio.reference.latitude_deg),
                               problem.pressure)
        constraint = field.constraint(problem.basis, lat_s, labels, section["pressure_Pa"].values, section["temperature_K"].values,
                                      unit, problem.lat)
        z0 = constraint.z
        without = constraint.predicted(m)
        was = (z0 > 0.0) | (without > 0.0)
        say()
        say(f"sigma = width = tolerance / {fraction:g} = {sigma:.6f}: {constraint.z.size} rows, {int((z0 > 0).sum())} over the adiabat at "
            f"the linearization (largest {z0.max():+.4f}), {int((without > 0).sum())} over it in the solve without the rows "
            f"(largest {without.max():+.4f}); {int(was.sum())} layers were over in one or the other")
        start = time.time()
        if "--repeat" in sys.argv:
            _, dx, count, moved = repeated(problem.prior, state, observed, constraint, problem.huber_threshold)
            say(f"   the solve repeated {count} times ({time.time() - start:.0f} s), the last moving a slope by {moved:.2e}")
        else:
            BDt = problem.prior.apply(constraint.D).T
            CDt = BDt - free.BHt @ cho_solve(free.factor, weighted.H @ BDt)
            G = constraint.D @ CDt
            v, count = stability.settle(G, without, sigma, width)
            dx = m + CDt @ v
            say(f"   settled in {count} Newton steps ({time.time() - start:.0f} s); rows with a multiplier {int((v != 0).sum())}")
            # The solve made once with the hinge taken there reproduces the minimum.
            blocks = solver.concatenate([weighted, constraint.block(dx)])
            once = solver.linearized(problem.prior, state, blocks)
            say(f"   the solve made once with the hinge taken there: {int(blocks.y.size - weighted.y.size)} live rows; against the minimum, "
                f"largest difference in a row's slope {np.max(np.abs(constraint.D @ (once.state - state - dx))):.2e}")
        z1 = constraint.predicted(dx)
        over = z1 > 0.0
        past = -z1[was]
        say(f"   after: {int(over.sum())} layers over the adiabat, largest excess {z1.max():+.5f}")
        say(f"   the layers that were over: now between {-past.max():+.5f} and {-past.min():+.5f}; moved past the adiabat by more than the "
            f"tolerance: {int((past > TOLERANCE).sum())} of {int(was.sum())}; percentiles of how far past (50, 90, 100): "
            f"{np.percentile(past, 50):.5f}, {np.percentile(past, 90):.5f}, {past.max():.5f}")
        first = -z1[z0 > 0.0]
        say(f"   of them, the {first.size} over the adiabat at the linearization itself: now between {-first.max():+.5f} and "
            f"{-first.min():+.5f}; more than the tolerance past it: {int((first > TOLERANCE).sum())}")
        held = np.abs(z1) < TOLERANCE
        say(f"   layers within the tolerance of the adiabat after: {int(held.sum())}; of the {int(was.sum())} that were over, "
            f"{int((held & was).sum())}")
        slope = constraint.D @ (dx - m)
        say(f"   every layer's slope against the solve without the rows: largest change {np.abs(slope).max():.4f}; layers not over "
            f"before and moved by more than the tolerance: {int(((np.abs(slope) > TOLERANCE) & ~was).sum())}")
        own = problem.pressure_out >= problem.pressure.min() * (1 - 1e-12)
        du = problem.basis.wind_change(dx - m, problem.lat, problem.pressure_out[own])
        band = (problem.pressure_out[own] >= 20.0) & (problem.pressure_out[own] <= 1.3e5)
        say(f"   the wind against the solve without the rows, 0.2 mbar to 1.3 bar: largest change {np.abs(du[:, band]).max():.2f} m/s")
        def grid(values):
            out = np.full(field.rows.shape, np.nan)
            out[field.rows >= 0] = values[field.rows[field.rows >= 0]]
            return out

        results[f"{fraction:g}"] = {"at_linearization": grid(z0), "without_rows": grid(without), "settled": grid(z1)}
    if "--repeat" not in sys.argv:
        np.savez(HERE / "hinge_rule.npz", latitudes_deg=lat_s, nodes_Pa=np.sort(problem.pressure),
                 **{f"{name}_{k}": v for k, parts in results.items() for name, v in parts.items()})
    (HERE / ("hinge_rule_repeat.log" if "--repeat" in sys.argv else "hinge_rule.log")).write_bytes(("\n".join(LINES) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
