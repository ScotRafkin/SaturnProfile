"""SPEC_24 Step 2, the acceptance added by section 11b item 1: every existing transfer run made again under the
changed `transfer.place`, equal in every value.

The existing products were made by the code of their own steps and lack variables added since, so the comparison is
of two fresh makes by today's code, one with `forward/transfer.py` as committed before the change (`before`) and one
with the change (`after`). For each, every run under `forward/` whose namelist is in transfer mode and whose product
exists is copied beside itself (namelist and built inputs), run there by `casspian-forward`, its product kept under
`reports/step24_2/transfers_<pass>/` and the copy removed. `compare` then holds every variable of every group
array-equal, NaN equal to NaN. The runs this step itself made are left out by name.

Run from the repository root:
    git stash push src/casspian/forward/transfer.py
    python tests/step24_2/transfers_unchanged.py before [workers]
    git stash pop
    python tests/step24_2/transfers_unchanged.py after [workers]
    python tests/step24_2/transfers_unchanged.py compare
A run whose product of that pass exists is left alone. Writes `reports/step24_2/transfers_unchanged.json` and `.log`.
"""

import json
import shutil
import subprocess
import sys
import time
import tomllib
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path("reports/step24_2")
FORWARD = Path("forward")
COPY = "zz24_"
#: This step's own runs, made after the change or remade by `build_runs.py`.
OWN = ("rev123e_", "rev125i_", "rev125e_", "cassini_")


def runs():
    out = []
    for directory in sorted(FORWARD.iterdir()):
        name = directory.name
        namelist = directory / f"{name}.toml"
        if name.startswith(COPY) or name.startswith(OWN) or not namelist.exists():
            continue
        with open(namelist, "rb") as handle:
            mode = tomllib.load(handle).get("run", {}).get("mode")
        if mode == "transfer" and (directory / "output" / f"{name}_profile.nc").exists():
            out.append(name)
    return out


def nodes(path):
    tree = xr.open_datatree(path, engine="netcdf4").load()
    tree.close()
    return {n.path: n.to_dataset(inherit=False) for n in tree.subtree}


def make(item):
    which, name = item
    kept = HERE / f"transfers_{which}" / f"{name}_profile.nc"
    if kept.exists():
        return name, "kept", 0.0
    source, copy = FORWARD / name, FORWARD / (COPY + which + "_" + name)
    if copy.exists():
        shutil.rmtree(copy)
    copy.mkdir()
    shutil.copy2(source / f"{name}.toml", copy / f"{name}.toml")
    if (source / "inputs").exists():
        shutil.copytree(source / "inputs", copy / "inputs")
    started = time.time()
    done = subprocess.run(["casspian-forward", str(copy / f"{name}.toml")], capture_output=True, text=True)
    took = time.time() - started
    if done.returncode:
        shutil.rmtree(copy)
        return name, "FAILED: " + done.stderr[-600:], took
    shutil.copy2(copy / "output" / f"{name}_profile.nc", kept)
    shutil.rmtree(copy)
    return name, "ran", took


def compare(name):
    warnings.filterwarnings("ignore")
    old, new = (nodes(HERE / f"transfers_{which}" / f"{name}_profile.nc") for which in ("before", "after"))
    variables, differences = 0, []
    if set(old) != set(new):
        differences.append(f"groups differ: {sorted(set(old) ^ set(new))}")
    for group in sorted(set(old) & set(new)):
        a, b = old[group], new[group]
        if set(a.variables) != set(b.variables):
            differences.append(f"{group}: variables differ: {sorted(set(a.variables) ^ set(b.variables))}")
        for variable in sorted(set(a.variables) & set(b.variables)):
            variables += 1
            x, y = a[variable].values, b[variable].values
            same = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y))
            if not same:
                size = (float(np.nanmax(np.abs(x - y))) if x.shape == y.shape and x.dtype.kind == "f" else float("nan"))
                differences.append(f"{group} {variable}: largest difference {size:.3e}")
    return name, variables, differences


def main():
    which = sys.argv[1]
    only = [a for a in sys.argv[2:] if not a.isdigit()]
    workers = next((int(a) for a in sys.argv[2:] if a.isdigit()), 4)
    names = [n for n in runs() if not only or n in only]
    started = time.time()
    if which in ("before", "after"):
        (HERE / f"transfers_{which}").mkdir(parents=True, exist_ok=True)
        seconds = {}
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for name, outcome, took in pool.map(make, [(which, n) for n in names]):
                seconds[name] = took
                print(name, outcome, f"{took:.0f} s", flush=True)
        print(f"{len(names)} runs, {workers} at a time, {time.time() - started:.0f} s")
        (HERE / f"transfers_{which}_seconds.json").write_bytes(json.dumps(seconds, indent=1).encode("utf-8"))
        return 0
    results = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for name, variables, differences in pool.map(compare, names):
            results[name] = {"variables": variables, "differences": differences}
    bad = {n: r for n, r in results.items() if r["differences"]}
    lines = [f"{len(results)} transfer runs made before and after the change of transfer.place: "
             f"{sum(r['variables'] for r in results.values())} variables compared, {len(bad)} runs with a difference"]
    for name, result in bad.items():
        lines.append(f"  {name}: " + "; ".join(result["differences"][:6]))
    if not only:
        (HERE / "transfers_unchanged.json").write_bytes(json.dumps({"passed": not bad, "lines": lines, "runs": results}, indent=1).encode("utf-8"))
        (HERE / "transfers_unchanged.log").write_bytes("\n".join(lines).encode("utf-8"))
    print("\n".join(lines))
    return 0 if not bad else 1


if __name__ == "__main__":
    raise SystemExit(main())
