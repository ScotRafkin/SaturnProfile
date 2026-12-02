"""SPEC_22 Step 1 deliverable 1: the twelve hypothesis 4 runs under `forward/` rebuilt at the committed wind.

They dated from before the layer averaging (REPORT_22_preexecution section 1.2). Each run's tracked build file and
namelist are used as they are: `casspian-run-inputs`, then `casspian-forward`. Run from the repository root.
Afterwards each run's input wind is compared with `fits/voyager_fit_2/voyager_fit_2_wind.nc`.
"""

import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

FIT_WIND = Path("fits/voyager_fit_2/voyager_fit_2_wind.nc")
RUNS = ["lindal_voyager_fit_2", "lindal_voyager_fit_2_74s", "lindal_voyager_fit_2_03s"] + [
    f"{anchor}_to_{target}_h4" for anchor, targets in (("voyager2_egress", ("36n", "74s", "03s")),
                                                      ("voyager1_ingress", ("36n", "31s", "03s")),
                                                      ("voyager1_egress", ("36n", "31s", "74s"))) for target in targets]


def rebuild(run):
    directory = Path("forward") / run
    for command in (["casspian-run-inputs", str(directory / f"{run}_build.toml")],
                    ["casspian-forward", str(directory / f"{run}.toml")]):
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f"{run}: {' '.join(command)}: {done.stderr[-2000:]}")
    return run


def check(run):
    with xr.open_dataset(FIT_WIND) as fit, xr.open_dataset(Path("forward") / run / "inputs" / f"{run}_wind.nc") as wind:
        pf, pw = fit["pressure_Pa"].values, wind["pressure_Pa"].values
        index = [int(np.argmin(np.abs(pf - p))) for p in pw]
        same = bool(np.allclose(pf[index], pw, rtol=1e-12))
        worst = float(np.max(np.abs(fit["u_total_ms"].values[:, index] - wind["u_total_ms"].values)))
        made = wind.attrs.get("created_at")
    with xr.open_dataset(Path("forward") / run / "output" / f"{run}_profile.nc") as product:
        return f"{run}: wind made {made}, levels on the fit's {same}, largest |u - the fit's| {worst:.3e} m/s; product made {product.attrs.get('created_at')}"


if __name__ == "__main__":
    if "--check" not in sys.argv:
        with ThreadPoolExecutor(max_workers=4) as pool:
            for run in pool.map(rebuild, RUNS):
                print("ran", run, flush=True)
    for run in RUNS:
        print(check(run), flush=True)
