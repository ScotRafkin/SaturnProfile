"""SPEC_24 Step 3 deliverable: the product of `cassini_fit_1`, as SPEC_22 defines it.

Run from the repository root after the fit (`tests/step24_3/fit_step24_3.py`): `python tests/step24_3/build_step24_3.py`.

* The derived reference, by `casspian-level-reference` at the points per layer the level file records, under
  `fits/cassini_fit_1/`. The fit reduced its reference under its own assumptions (SPEC_24 section 11i item 1), so
  the reference is derived `under` that reduction's run, `fits/cassini_fit_1/reduced/rev123e_reduced`, which the
  fit's last linearization left under the fitted wind (section 11j item 2).
* The product's three runs `forward/cassini_fit_1_product_<tag>`, made by `casspian-new-run` from `cassini_base`
  with only the anchor, its composition, the target and the wind's source changed, the wind read as a spline; and
  its section `sections/cassini_fit_1_product`.
* For the product's own truncation: the same product at half the points per layer at the two targets,
  `forward/step24_3_half_<tag>`, its reference written under `reports/step24_3/` (ignored by git).
"""

import re
import shutil
import subprocess
import sys
import time
import tomllib
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_1"))
import build_product as bp  # noqa: E402
from casspian.tools.estimation import reference  # noqa: E402
from casspian.tools.run import new_run  # noqa: E402

HERE = Path("reports/step24_3")
FIT = Path("fits/cassini_fit_1")
NAME = "cassini_fit_1"
READING = "spline"
#: The tag of each radio profile in the names of the product's runs.
TAGS = {"Rev 123E": "123e", "Rev 125I": "125i", "Rev 125E": "125e"}
NEWLINE = chr(10)


def make_run(name, base, anchor_slug, directory, wind, target_deg, note, reading):
    """A run made by `casspian-new-run` from `base` with only the anchor, its composition (the derived reference's
    own kind C, on its levels), the target and the wind's source changed; built and run."""
    run_directory = Path("forward") / name
    if run_directory.exists():
        shutil.rmtree(run_directory)
    new_run.new_run(name, base)
    namelist = run_directory / f"{name}.toml"
    text = namelist.read_bytes().decode("utf-8")
    for pattern, line in ((r'(?m)^slug\s*=.*$', f'slug   = "{anchor_slug}"'),
                          (r'(?m)^path\s*=.*$', f'path   = "../../{directory}/{anchor_slug}_refractivity.nc"'),
                          (r'(?m)^composition\s*=.*$', f'composition = "../../{directory}/{anchor_slug}_composition.nc"'),
                          (r'(?m)^latitude_planetocentric_deg\s*=.*$', f"latitude_planetocentric_deg = {target_deg!r}"),
                          (r'(?m)^description\s*=.*$', f'description = "{note}"')):
        text, count = re.subn(pattern, line, text)
        if count != 1:
            raise RuntimeError(f"{namelist}: {pattern} was not found once")
    text = f"# SPEC_24 Step 3: {note}, made from {Path(base).name} by casspian-new-run{NEWLINE}" + text
    text = text.replace("figures = true", "figures = false")
    namelist.write_bytes(new_run.with_wind_reading(text, reading).encode("utf-8"))
    build = run_directory / f"{name}_build.toml"
    text = build.read_bytes().decode("utf-8")
    text, count = re.subn(r'(?ms)(^\[shear\].*?^source\s*=\s*)"[^"]*"', lambda m: f'{m.group(1)}"../../{wind}"', text)
    if count != 1:
        raise RuntimeError(f"{build}: the [shear] source was not found once")
    build.write_bytes(text.encode("utf-8"))
    for command in (["casspian-run-inputs", str(build)], ["casspian-forward", str(namelist)]):
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f"{name}: {' '.join(command)}: {done.stderr[-3000:]}")
    return name


def build_reference(job):
    level, manifest, points, suffix, under = job
    made = reference.build(level, manifest, points=points, suffix=suffix, under=under)
    return made["slug"], int(made["pressure_Pa"].size), float(made["stability"]["margin"].min())


if __name__ == "__main__":
    began = time.time()
    with open(FIT / f"{NAME}.toml", "rb") as handle:
        control = tomllib.load(handle)
    radio = control["radio"]
    manifest = radio["reference"]["manifest"]
    slug = Path(manifest).name.replace("_reduction.toml", "")
    under = str(FIT / "reduced" / f"{slug}_reduced" / f"{slug}_reduced.toml")
    entries = [radio["reference"], *radio["target"]]
    base = Path("forward") / control["base"]["run"]

    points = reference.recorded_points(reference.read_level(FIT / f"{NAME}_level.nc"))
    half = max(points // 2, 1)
    print(f"the level file records {points} points per layer; the reading {READING}; the reference under {under}", flush=True)
    shutil.copyfile(FIT / f"{NAME}_level.nc", HERE / f"{NAME}_level.nc")
    jobs = [(str(FIT / f"{NAME}_level.nc"), manifest, None, "reference", under),
            (str(HERE / f"{NAME}_level.nc"), manifest, half, f"reference_p{half}", under)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for made, levels, margin in pool.map(build_reference, jobs):
            print(f"{made}: {levels} levels, smallest stability margin {margin:+.4f}", flush=True)

    wind = f"{FIT.as_posix()}/{NAME}_wind.nc"
    runs = [(f"{NAME}_product_{TAGS[e['name']]}", base, f"{NAME}_reference", FIT.as_posix(), wind,
             float(e["latitude_planetocentric_deg"]),
             f"the product of {NAME}, its derived reference transferred to the latitude of {e['name']}", READING)
            for e in entries]
    runs += [(f"step24_3_half_{TAGS[e['name']]}", base, f"{NAME}_reference_p{half}", HERE.as_posix(), wind,
              float(e["latitude_planetocentric_deg"]),
              f"SPEC_24 Step 3, the product of {NAME} at {half} point(s) per layer transferred to the latitude of {e['name']}",
              READING) for e in radio["target"]]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for name in pool.map(lambda job: make_run(*job), runs):
            print(f"ran {name} ({time.time() - began:.0f} s)", flush=True)
    print("section:", bp.write_section(f"{NAME}_product", f"{NAME}_reference", FIT.as_posix(), f"{NAME}_product_125i",
                                       f"the product of {NAME}, its derived reference (the fit's reference smoothed to the wind "
                                       "grid, with the level offset), the wind read as a spline in ln p"), flush=True)
    print(f"done in {time.time() - began:.0f} s")
