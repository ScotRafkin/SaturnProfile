"""SPEC_22 Step 2 deliverable 4: the fit `voyager_fit_3`, run and kept for the acceptance script.

Run from the repository root: `python tests/step22_2/fit_step22_2.py [--resume]`. It is `casspian-wind-fit` on
`fits/voyager_fit_3/voyager_fit_3.toml` (`driver.run`), with what the acceptance script needs of the fit's memory
written to `reports/step22_2/fit.pkl`: the final state and linearization, the level offset, the tabulation's tests
and the stability outcome at every linearization. `--resume` starts the passes from the state and level offset of
`fits/voyager_fit_3/work_anchors/checkpoint.npz`, which the fit writes after every pass.
"""

from __future__ import annotations

import argparse
import pickle
import sys
import time
from pathlib import Path

import numpy as np

from casspian.tools.wind.estimation import driver, solver
from casspian.tools.wind.estimation.stability import GROUP as STABILITY

HERE = Path("reports/step22_2")
CONTROL = Path("fits/voyager_fit_3/voyager_fit_3.toml")


def profiles(products) -> dict:
    out = {}
    for name, product in products.items():
        root = product.to_dataset(inherit=False)
        p = np.asarray(root["pressure_Pa"].values, dtype="float64")
        order = np.argsort(p)
        out[name] = {"p": p[order], "T": np.asarray(root["temperature_K"].values, dtype="float64")[order],
                     "labels": np.asarray(root["pressure_label_Pa"].values, dtype="float64")[order],
                     "identity": float(np.nanmax(np.abs(root["pressure_identity_residual"].values)))}
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    HERE.mkdir(parents=True, exist_ok=True)
    start, offset = None, None
    if args.resume:
        kept = np.load(CONTROL.parent / "work_anchors" / "checkpoint.npz")
        start, offset = kept["state"], (kept["offset_K"] if kept["offset_K"].size else None)
        print(f"resuming from the checkpoint: {int(kept['points'])} points per layer when it was written", flush=True)
    began = time.time()
    problem, fit, record = driver.run(CONTROL, start=start, start_offset_K=offset)
    print(f"the fit: {time.time() - began:.0f} s", flush=True)
    level = driver.level_offset(problem, fit)
    final = fit.final
    data = final.blocks.groups != STABILITY
    kept = {
        "state": fit.state, "passes": (record["first"].passes, fit.passes), "changes_K": fit.changes_K,
        "sizes": record["sizes"], "before": record["before"], "after": record["after"],
        "consistency_final": solver.consistency(level["weighted"], level["solution"], exclude=(STABILITY,)),
        "weights": fit.weights, "outcomes": record["outcomes"], "product": record["product"],
        "tabulation": {"points": problem.tabulation.points, "tests": problem.tabulation.tests,
                       "estimate_K": problem.tabulation.estimate_K, "tolerance_K": problem.tabulation.tolerance_K,
                       "anchor_levels": {n: int(a["pressure_Pa"].size) for n, a in problem.tabulation.anchors.items()}},
        "final_profiles": profiles(final.products), "final_layer_means": driver.layer_means(problem, final.products),
        "excess": final.excess, "rows": final.rows, "watched": fit.watched, "offset_at_final_K": final.offset_K,
        "reference_margin": final.reference_margin, "field_latitudes_deg": problem.everywhere.latitudes_deg,
        "nodes_Pa": problem.everywhere.nodes, "active": final.active,
        "level": {k: level[k] for k in ("pressure_top_Pa", "pressure_bottom_Pa", "level_offset_K", "covariance_K2",
                                        "prior_covariance_K2", "reference_temperature_K")},
        "observed_groups": final.blocks.groups[data], "observed_y": final.blocks.y[data], "observed_h": final.blocks.h[data],
        "stability_rows": int((~data).sum()), "start_offset_given": offset is not None,
        "wind_file_attrs": None,
    }
    pickle.dump(kept, open(HERE / "fit.pkl", "wb"))
    print(f"wrote {HERE / 'fit.pkl'}; the wind {problem.output}; the level file {record['level']}")
    for name, check in (("before the systematic parts", record["before"]), ("after", record["after"])):
        print(f"misfit over expected, {name}: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in check.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
