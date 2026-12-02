"""SPEC_22 Step 1b items 1 to 3 (REVIEW_22_step1 section 3): the references at finer tabulations, and their runs.

Run from the repository root: `python tests/step22_1b/build_step22_1b.py`. No change to the forward model or the
fit. Everything is written under `reports/step22_1b/` (ignored by git) and `forward/step22_1b_*` (not for commit).

For each of the two fits (`voyager_fit_2`, reference Lindal; its swap, reference the Voyager 2 egress):
* the product's reference, smoothed with the level offset, at 4 and 8 points per layer beside Step 1's 2;
* runs from each to 3.0 S and 74.2 S under the fit's own wind.
For Lindal's reference alone: his own profile, not smoothed and without the offset, at 4 and 8 points per layer
(linear in `ln T` against `ln p` between his rows, his own rows kept), and a run from each to 3.0 S and 74.2 S.
"""

import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_1"))
import build_product as bp  # noqa: E402
from casspian.tools.wind.estimation import reference  # noqa: E402

HERE = Path("reports/step22_1b")
#: Fit, its short name in a run's name, its reference's own reduction manifest.
FITS = {"voyager_fit_2": ("lindal", "occul_data/lindal/lindal_reduction.toml"),
        "voyager_fit_2_reference_31s": ("swap", "occul_data/lindal/voyager2_egress_reduction.toml")}
POINTS = (4, 8)
TAGS = {"03s": "voyager1_egress", "74s": "voyager1_ingress"}


def references():
    """`(fit, suffix, points, offset, smooth)` for every derived reference of the step."""
    jobs = [(fit, f"reference_p{n}", n, True, True) for fit in FITS for n in POINTS]
    jobs += [("voyager_fit_2", f"own_p{n}", n, False, False) for n in POINTS]
    return jobs


def build_reference(job):
    fit, suffix, points, offset, smooth = job
    start = time.time()
    out = reference.build(HERE / f"{fit}_level.nc", FITS[fit][1], offset=offset, suffix=suffix, points=points, smooth=smooth)
    return f"{out['slug']}: {out['pressure_Pa'].size} levels, smallest stability margin {out['stability']['margin'].min():.4f}, {time.time() - start:.0f} s"


def run(job):
    fit, suffix = job[0], job[1]
    start = time.time()
    names = []
    for tag, anchor in TAGS.items():
        name = f"step22_1b_{FITS[fit][0]}_{suffix}_{tag}"
        bp.make_run(name, f"{fit}_{suffix}", HERE.as_posix(), f"fits/voyager_fit_2/{fit}_wind.nc", bp.latitude(anchor),
                    f"Step 1b, {fit}'s {suffix} transferred to the {anchor} latitude")
        names.append(name)
    return f"ran {names}: {time.time() - start:.0f} s"


if __name__ == "__main__":
    HERE.mkdir(parents=True, exist_ok=True)
    for fit in FITS:
        shutil.copyfile(Path("fits/voyager_fit_2") / f"{fit}_level.nc", HERE / f"{fit}_level.nc")
    jobs = references()
    with ProcessPoolExecutor(max_workers=3) as pool:
        for line in pool.map(build_reference, jobs):
            print(line, flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        for line in pool.map(run, jobs):
            print(line, flush=True)
