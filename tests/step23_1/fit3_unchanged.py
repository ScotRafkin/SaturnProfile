"""SPEC_23 Step 1, acceptance 1: `voyager_fit_3`'s control file gives `voyager_fit_3` under the new code.

Run from the repository root, once with each code:

    PYTHONPATH=<a checkout of the commit before Step 1>/src python tests/step23_1/fit3_unchanged.py make reports/step23_1/fit3_before.npz
    python tests/step23_1/fit3_unchanged.py make reports/step23_1/fit3_after.npz
    python tests/step23_1/fit3_unchanged.py compare reports/step23_1/fit3_before.npz reports/step23_1/fit3_after.npz

`make` reads `fits/voyager_fit_3/voyager_fit_3.toml`, makes one linearization at the fit's final state
(`reports/step22_2/fit.pkl`) as a pass makes it, at 2 points per layer, and solves it, and keeps every array of it:
the prior, the wind, the rows' `y`, `h`, `H` and `R`, the one-sided rows, the section's excess and the solve's state.
`compare` asks that every array of the two files be equal in every value, and writes
`reports/step23_1/fit3_unchanged.log`.
"""

import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path("reports/step23_1")
CONTROL = Path("fits/voyager_fit_3/voyager_fit_3.toml")
POINTS = 2


def make(out) -> int:
    import casspian
    from casspian.tools.wind.estimation import driver

    kept = pickle.load(open("reports/step22_2/fit.pkl", "rb"))
    problem = driver.read_control(CONTROL)
    problem.tabulation.points = POINTS
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        driver.ensure_anchors(problem, pool, (POINTS,))
        current = driver.linearize(problem, kept["state"], (HERE / "work_fit3").resolve(), pool,
                                   offset_K=kept["offset_at_final_K"])
        solution, weighted, weights = driver.settle(problem, current)
    np.savez(out, code=np.array(str(Path(casspian.__file__).resolve())), prior=problem.prior.covariance(),
             u_total=current.wind["u_total_ms"].values, u_reference=current.wind["u_reference_ms"].values,
             y=current.observed.y, h=current.observed.h, H=current.observed.H, R=current.observed.R,
             groups=current.observed.groups.astype(str), z=current.constraint.z, D=current.constraint.D,
             excess=current.excess, rows=current.rows, reference_margin=current.reference_margin,
             settled_y=current.blocks.y, settled_h=current.blocks.h, settled_H=current.blocks.H, settled_R=current.blocks.R,
             state=solution.state, weights=weights, weighted_R=weighted.R)
    print(f"written {out} with the code at {Path(casspian.__file__).resolve()}", flush=True)
    return 0


def compare(a, b) -> int:
    one, two = np.load(a), np.load(b)
    lines = [f"voyager_fit_3's linearization at its final state, {POINTS} points per layer, and its solve:",
             f"  before: {one['code']}", f"  after:  {two['code']}"]
    same = sorted(one.files) == sorted(two.files)
    for key in one.files:
        if key == "code":
            continue
        x, y = one[key], two[key]
        equal = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y))
        same &= bool(equal)
        worst = "" if equal or x.shape != y.shape or x.dtype.kind != "f" else f", largest |difference| {np.nanmax(np.abs(x - y)):.3e}"
        lines.append(f"  {key:16s} {str(x.shape):14s} {'equal in every value' if equal else 'DIFFERS'}{worst}")
    lines.append("every array equal: " + ("yes" if same else "NO"))
    print("\n".join(lines))
    (HERE / "fit3_unchanged.log").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return 0 if same else 1


if __name__ == "__main__":
    raise SystemExit(make(sys.argv[2]) if sys.argv[1] == "make" else compare(sys.argv[2], sys.argv[3]))
