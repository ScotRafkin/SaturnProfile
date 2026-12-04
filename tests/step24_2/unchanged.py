"""SPEC_24 Step 2 acceptance 1: Lindal's, Kliore's and the Voyager profiles' files rebuilt by the changed shared
tools, in a copy, and compared with the registered ones (SPEC_18 acceptance 1's comparison).

Pass: every variable array-equal and no registered file changed. Attributes the rebuild writes are compared and
any difference is listed; what the writer fills and the lineage (hashes of inputs, `master_table_hash` among them,
which follows `species_master.toml`'s new set) are not compared. Run from the repository root; writes under `reports/step24_2/` and removes its copy.
"""

import shutil
import subprocess
import warnings
from pathlib import Path

import numpy as np
import xarray as xr

from casspian.lib.schema import WRITER_FILLED_GLOBALS
from casspian.tools.composition import build_composition
from casspian.tools.gravity import build_gravity, build_rotation
from casspian.tools.kliore import build_inputs as kliore_inputs
from casspian.tools.kliore import build_raw as kliore_raw
from casspian.tools.lindal import build_inputs as lindal_inputs
from casspian.tools.lindal import build_profile_raw as voyager
from casspian.tools.lindal import build_raw as lindal_raw
from casspian.tools.voyager_clouds import build_wind

warnings.filterwarnings("ignore", message=".*input_hashes.*")

HERE = Path("reports/step24_2")
NOT_VALUE = set(WRITER_FILLED_GLOBALS) | {"history", "control_file", "input_hashes", "raw_bundle",
                                          "latitude_conversion_inputs", "master_table_hash"}
VOYAGER = ("voyager2_egress", "voyager1_ingress", "voyager1_egress")


def nodes(path):
    tree = xr.open_datatree(path, engine="netcdf4").load()
    tree.close()
    return {n.path: n.to_dataset(inherit=False) for n in tree.subtree}


def same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        return False
    return np.array_equal(a, b, equal_nan=True) if a.dtype.kind == "f" else np.array_equal(a, b)


def compare(registered, rebuilt):
    old, new = nodes(registered), nodes(rebuilt)
    count, differences, attributes = 0, [], []
    if set(old) != set(new):
        differences.append(f"groups {set(old) ^ set(new)}")
    for group in set(old) & set(new):
        o, n = old[group], new[group]
        for name in set(o.variables) | set(n.variables):
            count += 1
            if name not in o.variables or name not in n.variables:
                differences.append(f"{group} {name}: in one only")
            elif not same(o[name].values, n[name].values):
                differences.append(f"{group} {name}: values")
            elif {k: str(v) for k, v in o[name].attrs.items()} != {k: str(v) for k, v in n[name].attrs.items()}:
                attributes.append(f"{group} {name}: attributes")
        for key in set(n.attrs) - NOT_VALUE:
            if str(o.attrs.get(key)) != str(n.attrs[key]):
                attributes.append(f"{group} global {key}")
    return count, differences, attributes


def run():
    """Returns `(passed, lines)`."""
    paths = ["occul_data/lindal", "occul_data/kliore1980", "forward/lindal_*", "forward/kliore1980_*",
             "forward/voyager*", "fits/voyager_fit_4/voyager_fit_4.toml", "fits/voyager_fit_4/voyager_fit_4_wind.nc",
             "fits/voyager_fit_4/voyager_fit_4_level.nc"]
    status = subprocess.run(["git", "status", "--porcelain", "--", *paths], capture_output=True, text=True,
                            check=True).stdout
    changed = [line for line in status.splitlines() if not line.startswith("??")]
    work = HERE / "copy"
    if work.exists():
        shutil.rmtree(work)
    (work / "occul_data").mkdir(parents=True)
    for source in ("lindal", "kliore1980"):
        shutil.copytree(Path("occul_data") / source, work / "occul_data" / source,
                        ignore=shutil.ignore_patterns("figures"))
    shutil.copytree("data_static", work / "data_static", ignore=shutil.ignore_patterns("__pycache__", "*.png"))
    L, K = work / "occul_data/lindal", work / "occul_data/kliore1980"
    made = []

    def fresh(directory, names):
        for name in names:
            (directory / name).unlink()
            made.append((directory.name, name))

    # Lindal: every file his tools write, in the order the build file states.
    fresh(L, ["raw/lindal_raw.nc", "lindal_gravity.nc", "lindal_rotation.nc", "lindal_wind.nc",
              "lindal_composition.nc", "lindal_thermo.nc", "lindal_geodesy.nc", "lindal_reduction.toml"])
    lindal_raw.build(L / "raw", L / "raw/lindal_raw.nc")
    build_gravity.build(L / "lindal_build.toml")
    build_rotation.build(L / "lindal_build.toml")
    build_wind.build(L / "lindal_build.toml")
    build_composition.build(L / "lindal_build.toml")
    lindal_inputs.build(L / "lindal_build.toml")
    # Kliore.
    fresh(K, ["raw/kliore1980_raw.nc", "kliore1980_gravity.nc", "kliore1980_rotation.nc", "kliore1980_wind.nc",
              "kliore1980_composition.nc", "kliore1980_thermo.nc", "kliore1980_geodesy.nc",
              "kliore1980_reduction.toml"])
    kliore_raw.build(K / "raw", K / "raw/kliore1980_raw.nc")
    build_gravity.build(K / "kliore1980_build.toml")
    build_rotation.build(K / "kliore1980_build.toml")
    build_wind.build(K / "kliore1980_build.toml")
    build_composition.build(K / "kliore1980_build.toml")
    kliore_inputs.build(K / "kliore1980_build.toml")
    # The three Voyager profiles, through the moved stage two.
    for slug in VOYAGER:
        fresh(L, [f"raw/{slug}_raw.nc", f"{slug}_composition.nc", f"{slug}_thermo.nc", f"{slug}_geodesy.nc",
                  f"{slug}_reduction.toml"])
        voyager.build_raw(L / f"raw/{slug}_scalars.toml")
        build_composition.build(L / f"{slug}_build.toml")
        voyager.build_inputs(L / f"{slug}_build.toml")

    lines, bad, variables, files, worded = [], 0, 0, 0, 0
    for directory, name in made:
        registered = Path("occul_data") / directory / name
        rebuilt = work / "occul_data" / directory / name
        if name.endswith(".toml"):
            equal = registered.read_bytes() == rebuilt.read_bytes()
            bad += not equal
            files += 1
            if not equal:
                lines.append(f"{registered}: the manifest differs")
            continue
        count, differences, attributes = compare(registered, rebuilt)
        files += 1
        variables += count
        bad += len(differences)
        worded += len(attributes)
        if differences or attributes:
            lines.append(f"{registered.as_posix()}: {differences + attributes}")
    lines.insert(0, f"{files} files rebuilt in a copy (raw bundles, kinds G, R, W, C, T, D and manifests of Lindal, "
                    f"Kliore and the three Voyager profiles): {variables} variables, {bad} differences in value, "
                    f"{worded} in an attribute written")
    lines.append("git status of the registered files (occul_data/lindal, occul_data/kliore1980, their forward runs, "
                 f"voyager_fit_4's control, wind and level files): {'clean' if not changed else changed}")
    shutil.rmtree(work)
    return bad == 0 and not changed, lines


if __name__ == "__main__":
    HERE.mkdir(parents=True, exist_ok=True)
    passed, out = run()
    print("PASS" if passed else "FAIL")
    print("\n".join(out))
