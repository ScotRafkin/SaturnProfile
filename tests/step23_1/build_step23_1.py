"""SPEC_23 Step 1 deliverable 4: the product of `voyager_fit_4`, as SPEC_22 defines it.

Run from the repository root after the fit (`tests/step23_1/fit_step23_1.py`): `python tests/step23_1/build_step23_1.py`.

* The derived reference, by `casspian-level-reference` at the points per layer the level file records, under
  `fits/voyager_fit_4/`; the product's four runs `forward/voyager_fit_4_product_<tag>`, each with
  `[wind] vertical_reading = "spline"`, the fit's own reading, and its section `sections/voyager_fit_4_product`.
* For the product's own truncation: the same product at half the points per layer at the three targets,
  `forward/step23_1_half_<tag>`, its reference written under `reports/step23_1/` (ignored by git).
* For acceptance 1: Lindal's full-resolution single-anchor run of hypothesis 4 made again by the forward model as it
  now is, `forward/step23_1_lindal_check`.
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

HERE = Path("reports/step23_1")
FIT = Path("fits/voyager_fit_4")
LINDAL = "occul_data/lindal/lindal_reduction.toml"
READING = "spline"


def build_reference(job):
    level, manifest, points, suffix = job
    made = reference.build(level, manifest, points=points, suffix=suffix)
    return made["slug"], int(made["pressure_Pa"].size), float(made["stability"]["margin"].min())


def lindal_check():
    name = "step23_1_lindal_check"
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
    points = reference.recorded_points(reference.read_level(FIT / "voyager_fit_4_level.nc"))
    half = points // 2
    print(f"the level file records {points} points per layer; the reading {READING}", flush=True)
    shutil.copyfile(FIT / "voyager_fit_4_level.nc", HERE / "voyager_fit_4_level.nc")
    jobs = [(str(FIT / "voyager_fit_4_level.nc"), LINDAL, None, "reference"),
            (str(HERE / "voyager_fit_4_level.nc"), LINDAL, half, f"reference_p{half}")]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for slug, levels, margin in pool.map(build_reference, jobs):
            print(f"{slug}: {levels} levels, smallest stability margin {margin:+.4f}", flush=True)

    wind = "fits/voyager_fit_4/voyager_fit_4_wind.nc"
    runs = [(f"voyager_fit_4_product_{tag}", "voyager_fit_4_reference", FIT.as_posix(), wind, bp.latitude(anchor),
             f"the product of voyager_fit_4, its derived reference transferred to the {anchor} latitude", READING)
            for tag, anchor in bp.TARGETS.items()]
    runs += [(f"step23_1_half_{tag}", f"voyager_fit_4_reference_p{half}", HERE.as_posix(), wind, bp.latitude(bp.TARGETS[tag]),
              f"SPEC_23 Step 1, the product of voyager_fit_4 at {half} point(s) per layer transferred to the {bp.TARGETS[tag]} latitude",
              READING) for tag in ("31s", "74s", "03s")]
    with ThreadPoolExecutor(max_workers=4) as pool:
        check = pool.submit(lindal_check)
        for name in pool.map(lambda job: bp.make_run(*job), runs):
            print(f"ran {name} ({time.time() - began:.0f} s)", flush=True)
        print(f"ran {check.result()}", flush=True)
    print("section:", bp.write_section("voyager_fit_4_product", "voyager_fit_4_reference", FIT.as_posix(), "voyager_fit_4_product_31s",
                                       "the product of voyager_fit_4, its derived reference (the fit's reference smoothed to the wind "
                                       "grid, with the level offset), the wind read as a spline in ln p"), flush=True)
    print(f"done in {time.time() - began:.0f} s")
