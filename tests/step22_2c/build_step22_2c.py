"""SPEC_22 Step 2c item 5: the product of `voyager_fit_3` made again with the wind read as a spline in `ln p`, and
what its acceptance compares against.

Run from the repository root after `tests/step22_2c/first_run.py`, whose three checks must pass:
`python tests/step22_2c/build_step22_2c.py`. The fit is not rerun.

* The product's four runs `forward/voyager_fit_3_product_<tag>`, each with `[wind] vertical_reading = "spline"`, and
  its section `sections/voyager_fit_3_product` (the section takes the reading from its base run).
* For acceptance 2 under the spline: the product at 4 points per layer at 31.2 S and 74.2 S,
  `forward/step22_2c_spline_p4_<tag>` (3.0 S is `first_run.py`'s).
* For acceptance 5: the swap's existing product (`voyager_fit_2_reference_31s`, not refitted) at the level file's
  points per layer, read the same way, `forward/step22_2c_swap_<tag>`.
* For the figures and the record: the product of `voyager_fit_2` at the same tabulation and reading,
  `forward/step22_2c_fit2_<tag>` and `sections/step22_2c_fit2`; and Lindal's full-resolution single-anchor run of
  hypothesis 4 made again by the forward model as it now is, which says nothing of the reading and so reads by
  decision L, `forward/step22_2c_lindal_check`.
The comparison references are written under `reports/step22_2c/` (ignored by git).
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

HERE = Path("reports/step22_2c")
FIT = Path("fits/voyager_fit_3")
LINDAL = "occul_data/lindal/lindal_reduction.toml"
READING = "spline"
OTHERS = {"voyager_fit_2_reference_31s": ("swap", "occul_data/lindal/voyager2_egress_reduction.toml"),
          "voyager_fit_2": ("fit2", LINDAL)}


def build_reference(job):
    level, manifest, points, suffix = job
    made = reference.build(level, manifest, points=points, suffix=suffix)
    return made["slug"], int(made["pressure_Pa"].size), float(made["stability"]["margin"].min())


def lindal_check():
    name = "step22_2c_lindal_check"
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
    print(f"the level file records {points} points per layer; the reading {READING}", flush=True)
    jobs = []
    for fit, (short, manifest) in OTHERS.items():
        shutil.copyfile(Path("fits/voyager_fit_2") / f"{fit}_level.nc", HERE / f"{fit}_level.nc")
        jobs.append((str(HERE / f"{fit}_level.nc"), manifest, points, f"reference_p{points}"))
    with ProcessPoolExecutor(max_workers=2) as pool:
        for slug, levels, margin in pool.map(build_reference, jobs):
            print(f"{slug}: {levels} levels, smallest stability margin {margin:+.4f}", flush=True)

    wind = "fits/voyager_fit_3/voyager_fit_3_wind.nc"
    runs = [(f"voyager_fit_3_product_{tag}", "voyager_fit_3_reference", FIT.as_posix(), wind, bp.latitude(anchor),
             f"the product of voyager_fit_3, its derived reference transferred to the {anchor} latitude", READING)
            for tag, anchor in bp.TARGETS.items()]
    runs += [(f"step22_2c_spline_p{points // 2}_{tag}", f"voyager_fit_3_reference_p{points // 2}", HERE.as_posix(), wind,
              bp.latitude(bp.TARGETS[tag]),
              f"Step 2c, the product of voyager_fit_3 at {points // 2} points per layer transferred to the {bp.TARGETS[tag]} latitude",
              READING) for tag in ("31s", "74s")]
    for fit, (short, _) in OTHERS.items():
        runs += [(f"step22_2c_{short}_{tag}", f"{fit}_reference_p{points}", HERE.as_posix(), f"fits/voyager_fit_2/{fit}_wind.nc",
                  bp.latitude(anchor), f"Step 2c, the product of {fit} at {points} points per layer transferred to the {anchor} latitude",
                  READING) for tag, anchor in bp.TARGETS.items()]
    with ThreadPoolExecutor(max_workers=4) as pool:
        check = pool.submit(lindal_check)
        for name in pool.map(lambda job: bp.make_run(*job), runs):
            print(f"ran {name} ({time.time() - began:.0f} s)", flush=True)
        print(f"ran {check.result()}", flush=True)
    print("section:", bp.write_section("voyager_fit_3_product", "voyager_fit_3_reference", FIT.as_posix(), "voyager_fit_3_product_31s",
                                       "the product of voyager_fit_3, its derived reference (the fit's reference smoothed to the wind "
                                       "grid, with the level offset), the wind read as a spline in ln p"), flush=True)
    print("section:", bp.write_section("step22_2c_fit2", f"voyager_fit_2_reference_p{points}", HERE.as_posix(), "step22_2c_fit2_31s",
                                       f"the product of voyager_fit_2 at {points} points per layer, the wind read as a spline in ln p"),
          flush=True)
    print(f"done in {time.time() - began:.0f} s")
