"""SPEC_24 Step 3, acceptance 6, 7 and 8: the section of each fit compared with `cassini_fit_1`, so that the
delivered temperature is compared at every latitude and not only at the three profiles.

Run from the repository root after the variants' fits: `python tests/step24_3/build_variant_sections.py [name ...]`,
every variant of `build_variants.py` that has been fitted where none is named. For each: its derived reference
beside its level file under `reports/step24_3/<name>/` (ignored by git), under its own reference's reduction as the
fit left it; one run `forward/step24_3_<name>_run` at its first target, which gives the section its namelist and
inputs; and the section `sections/step24_3_<name>`. As `build_step24_3.py` builds the product, without the runs
at the other profiles.
"""

import sys
import time
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_1"))
import build_product as bp  # noqa: E402
import build_step24_3 as product  # noqa: E402
from casspian.tools.estimation import reference  # noqa: E402

HERE = Path("reports/step24_3")
VARIANTS = ("cassini_start_voyager", "cassini_ref_125i", "cassini_ref_125e", "cassini_window")


def build(name) -> str:
    began = time.time()
    where = HERE / name
    with open(where / f"{name}.toml", "rb") as handle:
        control = tomllib.load(handle)
    radio = control["radio"]
    manifest = radio["reference"]["manifest"]
    slug = Path(manifest).name.replace("_reduction.toml", "")
    under = str(where / "reduced" / f"{slug}_reduced" / f"{slug}_reduced.toml")
    made = reference.build(where / f"{name}_level.nc", manifest, under=under)
    target = radio["target"][0]
    run = product.make_run(f"step24_3_{name}_run", Path("forward") / control["base"]["run"], made["slug"], where.as_posix(),
                           f"{where.as_posix()}/{name}_wind.nc", float(target["latitude_planetocentric_deg"]),
                           f"SPEC_24 Step 3, the product of {name} transferred to the latitude of {target['name']}", product.READING)
    section = bp.write_section(f"step24_3_{name}", made["slug"], where.as_posix(), run,
                               f"SPEC_24 Step 3, the product of {name}, the wind read as a spline in ln p")
    return f"{name}: {section} ({time.time() - began:.0f} s)"


if __name__ == "__main__":
    names = sys.argv[1:] or [n for n in VARIANTS if (HERE / n / f"{n}_level.nc").exists()]
    for name in names:
        print(build(name), flush=True)
