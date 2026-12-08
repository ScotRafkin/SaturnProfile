"""SPEC_22 Step 0, part A: hypothesis 4's final state from its committed wind, and one linearization there.

Run from the repository root: `python tests/step22_0/linearize_h4.py`. No module of the model or the fit is changed.

The state is not stored with the wind file, and `reports/step21_1/resume.pkl` predates the layer averaging. The
committed wind is `u_ref + A c X^T`, with `A` the latitude functions and `X` the integrated `ln p` functions, so the
coefficients `c` follow from the stored wind by least squares. Three conditions (reviewing agent, 12 November 2026):

1. the projected state reproduces the stored wind to round-off within the state's own domain (the levels the fit
   added above 1 Pa left out);
2. after the linearization, delivered temperatures at the three targets match hypothesis 4's committed runs to about
   0.1 K;
3. the IRIS 110 mbar systematic term is the final fit's (read from the wind file), the group's ratio about 1.12.

Writes `reports/step22_0/linearization.pkl` and prints the checks.
"""

from __future__ import annotations

import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

from casspian.tools.estimation import driver, solver
from casspian.tools.estimation.gradient import Systematic
from casspian.tools.estimation.stability import GROUP as STABILITY

CONTROL = Path("fits/voyager_fit_2/voyager_fit_2.toml")
OUT = Path("reports/step22_0")
WORK = Path("fits/voyager_fit_2/work_step22_0")
COMMITTED = {"31.2 S": "lindal_voyager_fit_2", "74.2 S": "lindal_voyager_fit_2_74s", "3.0 S": "lindal_voyager_fit_2_03s"}
STANDARD_MBAR = (730.0, 290.0, 110.0, 30.0, 10.0, 1.0)


def project_wind(problem, stored):
    """`c` from the stored wind's `u_shear_ms` on the base wind's own levels, by least squares, and the largest
    difference of the rebuilt wind from the stored one, on those levels and on the levels added above them."""
    p_file = np.asarray(stored["pressure_Pa"].values, dtype="float64")
    if not np.allclose(p_file, problem.pressure_out, rtol=1e-12):
        raise ValueError("the stored wind is not on the fit's output grid")
    own = np.isin(np.arange(p_file.size), np.flatnonzero(p_file >= problem.pressure.min() * (1 - 1e-12)))
    A = problem.basis.lat_matrix(problem.lat)
    X = problem.basis.x_integral(problem.pressure_out)
    u_ref = np.asarray(stored["u_reference_ms"].values, dtype="float64")
    change = np.asarray(stored["u_total_ms"].values, dtype="float64") - u_ref[:, None]
    c = np.linalg.pinv(A) @ change[:, own] @ np.linalg.pinv(X[own]).T
    rebuilt = A @ c @ X.T
    return c.ravel(), {"own levels": float(np.max(np.abs(rebuilt[:, own] - change[:, own]))),
                       "added levels": float(np.max(np.abs(rebuilt[:, ~own] - change[:, ~own]))),
                       "rank lat": int(np.linalg.matrix_rank(A)), "n_lat": A.shape[1],
                       "rank x": int(np.linalg.matrix_rank(X[own])), "n_x": X.shape[1],
                       "largest wind change": float(np.max(np.abs(change)))}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    problem = driver.read_control(CONTROL)
    stored = xr.open_dataset(problem.output).load()
    state, check = project_wind(problem, stored)
    print(f"condition 1, the projection: ranks {check['rank lat']} of {check['n_lat']} in latitude, {check['rank x']} of "
          f"{check['n_x']} in ln p; the rebuilt wind minus the stored, largest |difference| {check['own levels']:.3e} m/s "
          f"on the base wind's levels, {check['added levels']:.3e} on the levels above 1 Pa; the largest |wind change| "
          f"itself {check['largest wind change']:.1f} m/s", flush=True)
    # The IRIS systematic parts the final fit used, from the wind file's own record.
    sizes = {}
    for part in str(stored.attrs["iris_systematic_per_rad"]).split(","):
        name, value = part.strip().rsplit(" ", 1)
        sizes[name] = float(value)
    # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
    # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
    problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], sizes.values())))
    print(f"condition 3, the IRIS systematic parts from the wind file, per radian: {sizes}", flush=True)

    kept = {}
    original = problem.radio.delivered

    def keeping(*args, **kwargs):
        kept["delivered"] = original(*args, **kwargs)
        return kept["delivered"]

    problem.radio.delivered = keeping
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        current = driver.linearize(problem, state, WORK, pool)
    blocks = current.blocks
    solution, weighted, weights = solver.robust(problem.prior, state, blocks, problem.huber_threshold, exempt=(STABILITY,))
    moved = blocks.H @ (solution.state - state)
    expected = {t.name: float(np.max(np.abs(moved[blocks.groups == t.name] * np.exp(blocks.y[blocks.groups == t.name]))))
                for t in problem.radio.targets}
    print(f"the solve at the projected state: its linear change in layer-mean T (K) {expected}; tolerance "
          f"{problem.tolerance_K}", flush=True)
    parts = solver.cost_parts(problem.prior, state, weighted, solution, current.shared)
    print("the cost's parts before -> after: " + "; ".join(
        f"{k} {parts['before'][k]:.4g} -> {parts['after'][k]:.4g}" for k in parts["before"]), flush=True)
    ratios = solver.consistency(weighted, solution, exclude=(STABILITY,))
    print("condition 3, misfit over expected: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in ratios.items()), flush=True)
    down = weights < 1.0
    print(f"Huber's rule downweighted {int(down.sum())} of {down.size} rows; the smallest weight {float(weights.min()):.3f}; "
          f"by group {dict(zip(*np.unique(blocks.groups[down], return_counts=True)))}", flush=True)
    print(f"stability active at {current.active}", flush=True)

    worst = {}
    products = {}
    for target in problem.radio.targets:
        root = current.products[target.name].to_dataset(inherit=False)
        p = np.asarray(root["pressure_Pa"].values, dtype="float64")
        T = np.asarray(root["temperature_K"].values, dtype="float64")
        labels = np.asarray(root["pressure_label_Pa"].values, dtype="float64")
        products[target.name] = {"pressure_Pa": p, "temperature_K": T, "pressure_label_Pa": labels,
                                 "variables": {k: np.asarray(v.values) for k, v in root.data_vars.items()}}
        run = COMMITTED[target.name]
        with xr.open_dataset(problem.root / "forward" / run / "output" / f"{run}_profile.nc") as committed:
            pc = np.asarray(committed["pressure_Pa"].values, dtype="float64")
            Tc = np.asarray(committed["temperature_K"].values, dtype="float64")
        order, order_c = np.argsort(p), np.argsort(pc)
        at = np.interp(np.log(p[order]), np.log(pc[order_c]), Tc[order_c])
        diff = T[order] - at
        inside = (p[order] >= 100.0) & (p[order] <= 1.3e5) & np.isfinite(diff)
        std = np.interp(np.log(np.array(STANDARD_MBAR) * 100.0), np.log(p[order]), diff)
        worst[target.name] = float(np.nanmax(np.abs(diff[inside])))
        print(f"condition 2, {target.name}: delivered at the projected state minus the committed run ({run}); same "
              f"levels {p.size == pc.size and bool(np.allclose(np.sort(p), np.sort(pc), rtol=1e-9))}; largest "
              f"|difference| 1 mbar to 1.3 bar {worst[target.name]:.4f} K, anywhere {float(np.nanmax(np.abs(diff))):.4f} K; "
              f"at 730, 290, 110, 30, 10, 1 mbar " + " ".join(f"{v:+.3f}" for v in std), flush=True)

    with open(OUT / "linearization.pkl", "wb") as handle:
        pickle.dump({"state": state, "projection": check, "blocks": blocks, "weighted": weighted, "weights": weights,
                     "solution_state": solution.state, "innovation": solution.innovation, "shared": current.shared,
                     "delivered": kept["delivered"], "products": products, "active": current.active,
                     "iris_systematic": sizes, "ratios": ratios, "expected_change_K": expected, "committed_worst_K": worst,
                     "cost_parts": parts}, handle)
    print(f"wrote {OUT / 'linearization.pkl'}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
