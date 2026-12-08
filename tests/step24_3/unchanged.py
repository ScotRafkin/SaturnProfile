"""SPEC_24 section 11n check: Lindal's, Kliore's and the Voyager profiles' files rebuilt by the changed tools, in a
copy, equal in every value to the registered ones. Step 2's comparison (`tests/step24_2/unchanged.py`) with kind N
added, since the tilt of the local vertical in `refrac.reduce` now takes the wind at each level. The Cassini radio
profiles' kinds T and N (Schinder's) are rebuilt the same way, as a further check.

Run from the repository root; writes `reports/step24_3/unchanged.log` and removes its copy.
"""

import importlib.util
import shutil
import warnings
from pathlib import Path

from casspian.refrac.product import build_product
from casspian.tools.composition import build_composition
from casspian.tools.gravity import build_gravity, build_rotation
from casspian.tools.kliore import build_inputs as kliore_inputs
from casspian.tools.kliore import build_raw as kliore_raw
from casspian.tools.lindal import build_inputs as lindal_inputs
from casspian.tools.lindal import build_profile_raw as voyager
from casspian.tools.lindal import build_raw as lindal_raw
from casspian.tools.schinder2011 import build_raw as schinder
from casspian.tools.voyager_clouds import build_wind

warnings.filterwarnings("ignore")
spec = importlib.util.spec_from_file_location("unchanged_step24_2", "tests/step24_2/unchanged.py")
step2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(step2)

HERE = Path("reports/step24_3")
VOYAGER = step2.VOYAGER
CASSINI = ("rev123e", "rev125i", "rev125e")


def run():
    work = HERE / "copy"
    if work.exists():
        shutil.rmtree(work)
    (work / "occul_data").mkdir(parents=True)
    for source in ("lindal", "kliore1980", "schinder2011"):
        shutil.copytree(Path("occul_data") / source, work / "occul_data" / source,
                        ignore=shutil.ignore_patterns("figures"))
    shutil.copytree("data_static", work / "data_static", ignore=shutil.ignore_patterns("__pycache__", "*.png"))
    L, K, S = (work / "occul_data" / name for name in ("lindal", "kliore1980", "schinder2011"))
    made = []

    def fresh(directory, names):
        for name in names:
            (directory / name).unlink()
            made.append((directory.name, name))

    fresh(L, ["lindal_thermo.nc", "lindal_geodesy.nc", "lindal_reduction.toml", "lindal_refractivity.nc"])
    lindal_inputs.build(L / "lindal_build.toml")
    build_product(L / "lindal_reduction.toml")
    fresh(K, ["kliore1980_thermo.nc", "kliore1980_geodesy.nc", "kliore1980_reduction.toml", "kliore1980_refractivity.nc"])
    kliore_inputs.build(K / "kliore1980_build.toml")
    build_product(K / "kliore1980_reduction.toml")
    for slug in VOYAGER:
        fresh(L, [f"{slug}_thermo.nc", f"{slug}_geodesy.nc", f"{slug}_reduction.toml", f"{slug}_refractivity.nc"])
        voyager.build_inputs(L / f"{slug}_build.toml")
        build_product(L / f"{slug}_reduction.toml")
    for slug in CASSINI:
        fresh(S, [f"{slug}_thermo.nc", f"{slug}_geodesy.nc", f"{slug}_reduction.toml", f"{slug}_refractivity.nc"])
        schinder.build_inputs(S / f"{slug}_build.toml")
        build_product(S / f"{slug}_reduction.toml")

    lines, bad, variables, files, worded = [], 0, 0, 0, 0
    for directory, name in made:
        registered = Path("occul_data") / directory / name
        rebuilt = work / "occul_data" / directory / name
        files += 1
        if name.endswith(".toml"):
            equal = registered.read_bytes() == rebuilt.read_bytes()
            bad += not equal
            if not equal:
                lines.append(f"{registered.as_posix()}: the manifest differs")
            continue
        count, differences, attributes = step2.compare(registered, rebuilt)
        variables += count
        bad += len(differences)
        worded += len(attributes)
        if differences or attributes:
            lines.append(f"{registered.as_posix()}: {differences + attributes}")
    lines.insert(0, f"{files} files rebuilt in a copy (kinds T, D and N and the manifests of Lindal, Kliore, the three "
                    f"Voyager profiles and the three Cassini radio profiles): {variables} variables, {bad} differences in "
                    f"value, {worded} in an attribute written")
    shutil.rmtree(work)
    return bad == 0, lines


if __name__ == "__main__":
    HERE.mkdir(parents=True, exist_ok=True)
    passed, out = run()
    text = "\n".join(["PASS" if passed else "FAIL", *out]) + "\n"
    (HERE / "unchanged.log").write_bytes(text.encode("utf-8"))
    print(text)
