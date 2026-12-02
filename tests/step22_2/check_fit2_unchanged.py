"""SPEC_22 Step 2: `voyager_fit_2` is kept, so the changed driver, forward model and stability module must give its
linearization exactly as before.

Run from the repository root: `python tests/step22_2/check_fit2_unchanged.py`. One linearization of `voyager_fit_2`
at its final state, made as Step 1's acceptance script made it (`tests/step22_1/accept_step22_1.py`, whose
`final_state` this calls), against the one that script kept in `reports/step22_1/final.pkl` on 12 November: every
row's data, model value, operator and error, the groups and the shared reference term. A control file without
`[tabulation]` and without a stability tolerance takes the path it took then.
"""

from __future__ import annotations

import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_1"))
import accept_step22_1 as step1  # noqa: E402
from casspian.tools.wind.estimation import driver  # noqa: E402

HERE = Path("reports/step22_2")


def main() -> int:
    HERE.mkdir(parents=True, exist_ok=True)
    old = pickle.load(open("reports/step22_1/final.pkl", "rb"))
    problem = driver.read_control(step1.CONTROL)
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        new = step1.final_state(problem, pool)
    lines = ["SPEC_22 Step 2: voyager_fit_2's final linearization, the code now against the code of 12 November"]
    worst = 0.0
    for name in ("y", "h", "H", "R"):
        a, b = getattr(new["blocks"], name), getattr(old["blocks"], name)
        d = float(np.max(np.abs(a - b))) if a.shape == b.shape else float("inf")
        worst = max(worst, d)
        lines.append(f"   blocks.{name}: shape {a.shape}, largest |difference| {d:.3e}")
    same_groups = bool(np.array_equal(new["blocks"].groups, old["blocks"].groups))
    d = float(np.max(np.abs(new["shared"] - old["shared"])))
    worst = max(worst, d)
    lines.append(f"   the groups equal: {same_groups}; the shared reference term, largest |difference| {d:.3e}; the state, largest "
                 f"|difference| {float(np.max(np.abs(new['state'] - old['state']))):.3e}")
    for name in old["delivered"]:
        d = float(np.max(np.abs(new["delivered"][name][1] - old["delivered"][name][1])))
        worst = max(worst, d)
        lines.append(f"   {name}: delivered ln T, largest |difference| {d:.3e}")
    lines.append(f"{'[PASS]' if worst == 0.0 and same_groups else '[FAIL]'} the linearization is equal in every value: largest "
                 f"|difference| {worst:.3e}")
    print("\n".join(lines))
    (HERE / "fit2_unchanged.log").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return 0 if worst == 0.0 and same_groups else 1


if __name__ == "__main__":
    sys.exit(main())
