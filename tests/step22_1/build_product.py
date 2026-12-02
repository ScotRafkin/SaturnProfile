"""SPEC_22 Step 1 deliverables 3 to 5: a fit's derived reference, the product's four runs and its section.

`python tests/step22_1/build_product.py <fit>` from the repository root, `<fit>` one of the names in `FITS`.
The derived reference is `casspian-level-reference`'s. Each run is made by `casspian-new-run` from
`lindal_voyager_fit_2` with only the anchor (and its composition, on its levels), the target and the wind's source
changed, as SPEC_20's matrix runs were; its inputs are built by `casspian-run-inputs` and it runs by
`casspian-forward`. The section is `casspian-section`'s, from the 31.2 S run of the same product, whose wind is the
fit's.
"""

import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import xarray as xr

from casspian.tools.run import new_run
from casspian.tools.wind.estimation import reference

BASE = Path("forward/lindal_voyager_fit_2")
#: Tag and anchor slug of each of the four profile latitudes; the target is that anchor's own planetocentric latitude.
TARGETS = {"36n": "lindal", "31s": "voyager2_egress", "74s": "voyager1_ingress", "03s": "voyager1_egress"}
#: Each fit: its directory, its reference's own reduction manifest, and its product's name.
FITS = {"voyager_fit_2": ("fits/voyager_fit_2", "occul_data/lindal/lindal_reduction.toml", "voyager_fit_2_product"),
        "voyager_fit_2_reference_31s": ("fits/voyager_fit_2", "occul_data/lindal/voyager2_egress_reduction.toml",
                                        "voyager_fit_2_reference_31s_product")}


def latitude(slug) -> float:
    root = xr.open_datatree(f"occul_data/lindal/{slug}_refractivity.nc").to_dataset(inherit=False)
    return float(root["latitude_planetocentric_deg"])


def make_run(name, anchor_slug, directory, wind, target_deg, note, reading=None):
    """`reading`, where given, is the run's `[wind] vertical_reading` (SPEC_22 Step 2c); absent, the namelist says
    nothing and the run reads by decision L."""
    run_directory = Path("forward") / name
    if run_directory.exists():
        shutil.rmtree(run_directory)
    new_run.new_run(name, BASE)
    namelist = run_directory / f"{name}.toml"
    text = namelist.read_bytes().decode("utf-8")
    text = re.sub(r'(?m)^slug\s*=.*$', f'slug   = "{anchor_slug}"', text)
    text = re.sub(r'(?m)^path\s*=.*$', f'path   = "../../{directory}/{anchor_slug}_refractivity.nc"', text)
    # The run's composition on the anchor's levels (forward.transfer.place produces the anchor on them): the derived
    # reference's own kind C, the same mixture.
    text = re.sub(r'(?m)^composition\s*=.*$', f'composition = "../../{directory}/{anchor_slug}_composition.nc"', text)
    text = re.sub(r'(?m)^latitude_planetocentric_deg\s*=.*$', f"latitude_planetocentric_deg = {target_deg!r}", text)
    text = text.replace("# CASSPIAN run namelist, transfer mode",
                        f"# SPEC_22: {note}, made from lindal_voyager_fit_2 by casspian-new-run\n"
                        "# with only the anchor, its composition, the target and the wind's source changed.\n"
                        "# CASSPIAN run namelist, transfer mode", 1)
    text = text.replace("figures = true", "figures = false")
    if reading is not None:
        block = ("[wind]\n# SPEC_22 section 3b, Step 2c: how the run reads the wind between its pressure nodes.\n"
                 f'vertical_reading = "{reading}"\n\n[target]')
        count = text.count("\n[target]\n")
        text = text.replace("\n[target]\n", "\n" + block + "\n")
        if count != 1:
            raise RuntimeError(f"{namelist}: [target] was not found once")
    namelist.write_bytes(text.encode("utf-8"))
    build = run_directory / f"{name}_build.toml"
    text = build.read_bytes().decode("utf-8")
    text, count = re.subn(r'(?m)^source = "\.\./\.\./fits/[^"]+_wind\.nc"$', f'source = "../../{wind}"', text)
    if count != 1:
        raise RuntimeError(f"{build}: the [shear] source was not found once")
    build.write_bytes(text.encode("utf-8"))
    for command in (["casspian-run-inputs", str(build)], ["casspian-forward", str(namelist)]):
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f"{name}: {' '.join(command)}: {done.stderr[-3000:]}")
    return name


def write_section(name, slug, where, base_run, what):
    section_directory = Path("sections") / name
    section_directory.mkdir(parents=True, exist_ok=True)
    control = section_directory / f"{name}.toml"
    control.write_bytes((
        f"# CASSPIAN section (SPEC_22 section 3 deliverable 4): {what},\n"
        "# transferred to every latitude under the fit's wind.\n"
        "# Read by casspian-section. The base run supplies the namelist and the inputs; only the anchor and the target change.\n\n"
        "[section]\n"
        f'name              = "{name}"\n'
        'repository_root   = "../.."\n'
        f'base_run          = "{base_run}"\n'
        f'anchor_slug       = "{slug}"\n'
        f'anchor            = "{where}/{slug}_refractivity.nc"\n'
        f'composition       = "{where}/{slug}_composition.nc"\n'
        "latitude_step_deg  = 2.5\n"
        "latitude_limit_deg = 87.5\n"
        f'output            = "{name}_section.nc"\n').encode("utf-8"))
    done = subprocess.run(["casspian-section", str(control)], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"{control}: {done.stderr[-3000:]}")
    return section_directory / f"{name}_section.nc"


def build(fit, level_directory=None, prefix=None):
    directory, manifest, product = FITS[fit]
    level_directory = Path(level_directory or directory)
    product = prefix or product
    level = level_directory / f"{fit}_level.nc"
    made = reference.build(level, manifest)
    smoothed = reference.build(level, manifest, offset=False, suffix="smoothed")
    slug = made["slug"]
    wind = f"{directory}/{fit}_wind.nc"
    where = level_directory.as_posix()
    jobs = [(f"{product}_{tag}", slug, where, wind, latitude(anchor),
             f"the product of {fit}, its derived reference transferred to the {anchor} latitude")
            for tag, anchor in TARGETS.items()]
    # The same runs from the reference smoothed without the level offset, which separate what the offset does
    # from what the smoothing and the derived reference's levels do (acceptance 2 and 5).
    jobs += [(f"{product}_smoothed_{tag}", smoothed["slug"], where, wind, latitude(anchor),
              f"the reference of {fit} smoothed to the wind grid, without the level offset, transferred to the {anchor} latitude")
             for tag, anchor in TARGETS.items()]
    with ThreadPoolExecutor(max_workers=4) as pool:
        runs = list(pool.map(lambda job: make_run(*job), jobs))
    section = write_section(product, slug, where, f"{product}_31s",
                            f"the product of {fit}, its derived reference (the fit's reference smoothed to the wind grid, with the "
                            "level offset)")
    write_section(f"{product}_smoothed", smoothed["slug"], where, f"{product}_31s",
                  f"the reference of {fit} smoothed to the wind grid, without the level offset")
    return {"reference": made, "smoothed": smoothed, "runs": runs, "section": section}


if __name__ == "__main__":
    fit = sys.argv[1]
    out = build(fit, *(sys.argv[2:4]))
    print("reference:", {k: str(v) for k, v in out["reference"]["paths"].items()})
    margin = out["reference"]["stability"]["margin"]
    print(f"stability of the derived reference: smallest margin {margin.min():.4f}; superadiabatic layers {int((margin < 0).sum())}")
    print("runs:", out["runs"])
    print("section:", out["section"])
