"""SPEC_24 Step 3: a fit of the Cassini epoch, run and kept for the acceptance script.

Run from the repository root: `python tests/step24_3/fit_step24_3.py <control file> [--start base|prior|voyager]
[--resume]`. It is `casspian-wind-fit` on the control file (`driver.run`), with what the acceptance script needs of
the fit's memory written to `reports/step24_3/<fit name>.pkl`: what `tests/step23_1/fit_step23_1.py` kept, and for
this specification the radio profiles as the fit reduced them under the first state's wind and under the last
(SPEC_24 section 11j item 2). `--start`: where the passes start, the base run's wind (the tool's own start), the
prior mean (no wind), or `voyager_fit_4`'s final state (section 6 item 4). `--resume` starts from the state and level
offset of the fit's `work_anchors/checkpoint.npz`.
"""

from __future__ import annotations

import argparse
import pickle
import sys
import time
from pathlib import Path

import numpy as np

from casspian.tools.estimation import driver, solver
from casspian.tools.estimation.stability import GROUP as STABILITY

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_2"))
from fit_step22_2 import profiles  # noqa: E402

HERE = Path("reports/step24_3")
VOYAGER = Path("fits/voyager_fit_4/work_anchors/checkpoint.npz")

def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("control")
    parser.add_argument("--start", choices=("base", "prior", "voyager"), default="base")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    CONTROL = Path(args.control)
    HERE.mkdir(parents=True, exist_ok=True)
    start, offset = None, None
    if args.resume:
        kept = np.load(CONTROL.parent / "work_anchors" / "checkpoint.npz")
        start, offset = kept["state"], (kept["offset_K"] if kept["offset_K"].size else None)
        print(f"resuming from the checkpoint: {int(kept['points'])} points per layer when it was written", flush=True)
    elif args.start != "base":
        start = np.asarray(np.load(VOYAGER)["state"], dtype="float64")
        if args.start == "prior":
            start = np.zeros(start.size)
    began = time.time()
    problem, fit, record = driver.run(CONTROL, start=start, start_offset_K=offset)
    seconds = time.time() - began
    print(f"the fit: {seconds:.0f} s", flush=True)
    basis = problem.basis
    level = driver.level_offset(problem, fit)
    final = fit.final
    weighted, solution = level["weighted"], level["solution"]
    data = final.blocks.groups != STABILITY

    lat_c = problem.lat
    lat_g = np.asarray(problem.wind["latitude_planetographic_deg"].values, dtype="float64")
    at_grid = np.hstack([np.zeros((lat_c.size, basis.size)), basis.ref_matrix(lat_c)])
    kept = {
        "state": fit.state, "passes": (record["first"].passes, fit.passes), "changes_K": fit.changes_K,
        "first_changes_K": record["first"].changes_K, "seconds": seconds,
        "sizes": record["sizes"], "before": record["before"], "after": record["after"],
        "consistency_final": solver.consistency(weighted, solution, exclude=(STABILITY,)),
        "weights": fit.weights, "outcomes": record["outcomes"], "product": record["product"],
        "tabulation": {"points": problem.tabulation.points, "tests": problem.tabulation.tests,
                       "product_points": problem.tabulation.product_points,
                       "product_estimate_K": problem.tabulation.product_estimate_K,
                       "estimate_K": problem.tabulation.estimate_K, "tolerance_K": problem.tabulation.tolerance_K,
                       "anchor_levels": {n: int(a["pressure_Pa"].size) for n, a in problem.tabulation.anchors.items()}},
        "final_profiles": profiles(final.products), "final_layer_means": driver.layer_means(problem, final.products),
        "excess": final.excess, "rows": final.rows, "watched": fit.watched, "offset_at_final_K": final.offset_K,
        "reference_margin": final.reference_margin, "field_latitudes_deg": problem.everywhere.latitudes_deg,
        "nodes_Pa": problem.everywhere.nodes, "active": final.active,
        "level": {k: level[k] for k in ("pressure_top_Pa", "pressure_bottom_Pa", "level_offset_K", "covariance_K2",
                                        "prior_covariance_K2", "reference_temperature_K")},
        "observed_groups": final.blocks.groups[data], "observed_y": final.blocks.y[data], "observed_h": final.blocks.h[data],
        "stability_rows": int((~data).sum()),
        # SPEC_23: the reference wind.
        "latitude_planetocentric_deg": lat_c, "latitude_planetographic_deg": lat_g,
        "reference_start_ms": record["first"].reference_winds[0],
        "reference_first_fit_ms": record["first"].reference_winds, "reference_second_fit_ms": fit.reference_winds,
        "reference_final_ms": basis.reference_wind(fit.state, lat_c),
        "reference_sd_ms": np.sqrt(np.maximum(solver.posterior_variance(problem.prior, solution, at_grid), 0.0)),
        "reference_prior_sd_ms": np.sqrt(np.maximum(np.einsum("mi,mi->m", problem.prior.apply(at_grid), at_grid), 0.0)),
        "winds": {w.name: {"latitude_planetocentric_deg": w.latitude_deg, "u_ms": w.u_ms, "sigma_ms": w.sigma_ms,
                           "range_Pa": w.range_Pa, "nominal_Pa": w.nominal_Pa,
                           "level_error_d_ms": _level_d(problem, w, fit.state)} for w in problem.winds.datasets},
        "start": args.start, "wind_sd_ms": fit.sigma_wind, "pressure_out_Pa": problem.pressure_out,
        "first_reduced": problem.first_reduced, "last_reduced": {k: problem.radio.profiles[k] for k in problem.manifests},
        "limit_Pa": dict(problem.radio.limit_Pa), "reference": problem.radio.reference.name,
        "targets": [t.name for t in problem.radio.targets], "groups": [v.name for v in problem.gradients.levels],
        "solution_state": solution.state,
        "n_shear": basis.size, "n_ref": basis.n_ref, "reading": basis.reading,
    }
    pickle.dump(kept, open(HERE / f"{problem.name}.pkl", "wb"))
    print(f"wrote {HERE / (problem.name + '.pkl')}; the wind {problem.output}; the level file {record['level']}")
    for name, check in (("before the systematic parts", record["before"]), ("after", record["after"])):
        print(f"misfit over expected, {name}: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in check.items()))
    return 0


def _level_d(problem, wind, state):
    """The operator's change across the dataset's level range at `state`, by row: the level error's vector."""
    basis = problem.basis
    lat_part = basis.lat_matrix(wind.latitude_deg)
    n = wind.u_ms.size
    at = lambda p: basis.row(lat_part, np.repeat(basis.x_integral_forward(p, problem.pressure), n, axis=0))
    return (at(wind.range_Pa[1]) - at(wind.range_Pa[0])) @ state[:basis.size]


if __name__ == "__main__":
    sys.exit(main())
