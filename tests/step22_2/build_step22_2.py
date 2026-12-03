"""SPEC_22 Step 2 deliverable 4 and what its acceptance compares against: the product of `voyager_fit_3`.

Run from the repository root after the fit (`tests/step22_2/fit_step22_2.py`): `python tests/step22_2/build_step22_2.py`.

* The derived reference, by `casspian-level-reference` at the points per layer the level file records, under
  `fits/voyager_fit_3/`; the product's four runs `forward/voyager_fit_3_product_<tag>` and its section
  `sections/voyager_fit_3_product`.
* For acceptance 5, the swap's existing product (the Voyager 2 egress as reference, `voyager_fit_2_reference_31s`,
  not refitted) at the same points per layer, with its four runs `forward/step22_2_swap_<tag>`.
* For acceptance 6, the product of `voyager_fit_2` at the same points per layer, with its four runs
  `forward/step22_2_fit2_<tag>` and its section `sections/step22_2_fit2`, so that the change from `voyager_fit_2` is
  not mixed with a change of tabulation.
* For acceptance 1, Lindal's full-resolution single-anchor run of hypothesis 4 made again by the forward model as it
  now is, `forward/step22_2_lindal_check`.
The two comparison references are written under `reports/step22_2/` (ignored by git), from copies of their level
files, with the points per layer given.
"""

import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_1"))
import build_product as bp  # noqa: E402
from casspian.tools.run import new_run  # noqa: E402
from casspian.tools.estimation import reference  # noqa: E402

HERE = Path("reports/step22_2")
FIT = Path("fits/voyager_fit_3")
LINDAL = "occul_data/lindal/lindal_reduction.toml"
#: The comparison products: the fit, its short name, its reference's own reduction manifest.
OTHERS = {"voyager_fit_2_reference_31s": ("swap", "occul_data/lindal/voyager2_egress_reduction.toml"),
          "voyager_fit_2": ("fit2", LINDAL)}


def build_reference(job):
    level, manifest, points, suffix = job
    made = reference.build(level, manifest, points=points, suffix=suffix)
    return made["slug"], int(made["pressure_Pa"].size), float(made["stability"]["margin"].min())


def lindal_check():
    name = "step22_2_lindal_check"
    if (Path("forward") / name).exists():
        shutil.rmtree(Path("forward") / name)
    new_run.new_run(name, bp.BASE)
    # SPEC_R2: `casspian-new-run` writes the spline; this run reads linearly, as it did when the step was accepted.
    _namelist = Path("forward") / name / f"{name}.toml"
    _namelist.write_bytes(new_run.with_wind_reading(_namelist.read_bytes().decode("utf-8"), "linear").encode("utf-8"))
    for command in (["casspian-run-inputs", f"forward/{name}/{name}_build.toml"], ["casspian-forward", f"forward/{name}/{name}.toml"]):
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f"{name}: {done.stderr[-2000:]}")
    return name


if __name__ == "__main__":
    began = time.time()
    points = reference.recorded_points(reference.read_level(FIT / "voyager_fit_3_level.nc"))
    print(f"the level file records {points} points per layer", flush=True)
    jobs = [(str(FIT / "voyager_fit_3_level.nc"), LINDAL, None, "reference")]
    for fit, (short, manifest) in OTHERS.items():
        shutil.copyfile(Path("fits/voyager_fit_2") / f"{fit}_level.nc", HERE / f"{fit}_level.nc")
        jobs.append((str(HERE / f"{fit}_level.nc"), manifest, points, f"reference_p{points}"))
    with ProcessPoolExecutor(max_workers=3) as pool:
        made = list(pool.map(build_reference, jobs))
    for slug, levels, margin in made:
        print(f"{slug}: {levels} levels, smallest stability margin {margin:+.4f}", flush=True)

    runs = [(f"voyager_fit_3_product_{tag}", "voyager_fit_3_reference", FIT.as_posix(), "fits/voyager_fit_3/voyager_fit_3_wind.nc",
             bp.latitude(anchor), f"the product of voyager_fit_3, its derived reference transferred to the {anchor} latitude")
            for tag, anchor in bp.TARGETS.items()]
    for fit, (short, _) in OTHERS.items():
        runs += [(f"step22_2_{short}_{tag}", f"{fit}_reference_p{points}", HERE.as_posix(), f"fits/voyager_fit_2/{fit}_wind.nc",
                  bp.latitude(anchor), f"Step 2, the product of {fit} at {points} points per layer transferred to the {anchor} latitude")
                 for tag, anchor in bp.TARGETS.items()]
    with ThreadPoolExecutor(max_workers=4) as pool:
        check = pool.submit(lindal_check)
        for name in pool.map(lambda job: bp.make_run(*job), runs):
            print(f"ran {name} ({time.time() - began:.0f} s)", flush=True)
        print(f"ran {check.result()}", flush=True)
    print("section:", bp.write_section("voyager_fit_3_product", "voyager_fit_3_reference", FIT.as_posix(), "voyager_fit_3_product_31s",
                                       "the product of voyager_fit_3, its derived reference (the fit's reference smoothed to the wind "
                                       "grid, with the level offset)"), flush=True)
    print("section:", bp.write_section("step22_2_fit2", f"voyager_fit_2_reference_p{points}", HERE.as_posix(), "step22_2_fit2_31s",
                                       f"the product of voyager_fit_2 at {points} points per layer"), flush=True)
    print(f"done in {time.time() - began:.0f} s")
