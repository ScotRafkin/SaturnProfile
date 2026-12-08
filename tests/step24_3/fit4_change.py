"""SPEC_24 section 11n, acceptance 1: what the heights under the fitted wind at each pressure change in
`voyager_fit_4`. One linearization at its final state and its solve, the code now (`fit4_linearization.py now`,
`reports/step24_3/fit4_now.npz`) against the code before Step 3 (`fit4_before.npz`): the radio rows' model values, the
one-sided rows, and the wind and delivered temperature the one solve leads to. The prior's mean is as the control
file and the code now give it; acceptance 1 with the mean set to zero stays for the commit (section 11l).

Run from the repository root after `fit4_linearization.py now`. Writes `reports/step24_3/fit4_change.log`.
"""

import importlib.util
import warnings
from pathlib import Path

import numpy as np
import xarray as xr

warnings.filterwarnings("ignore")
HERE = Path("reports/step24_3")
NEWLINE = chr(10)


def main():
    spec = importlib.util.spec_from_file_location("fit4_linearization", "tests/step24_3/fit4_linearization.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    driver, problem, _, _ = module.problem_at_final()
    before, now = np.load(HERE / "fit4_before.npz"), np.load(HERE / "fit4_now.npz")
    lines = ["voyager_fit_4, one linearization at its final state and its solve: the code now against the code before Step 3",
             f"  before: {before['code']}", f"  now:    {now['code']}", ""]
    for key in before.files:
        if key in ("code", "seconds"):
            continue
        x, y = before[key], now[key]
        if x.shape != y.shape:
            lines.append(f"  {key:16s} shape {x.shape} -> {y.shape}")
        elif x.dtype.kind == "f" and not np.array_equal(x, y, equal_nan=True):
            lines.append(f"  {key:16s} {str(x.shape):14s} differs, largest |difference| {np.nanmax(np.abs(x - y)):.3e}")
        else:
            lines.append(f"  {key:16s} {str(x.shape):14s} equal in every value")
    n = int(before["radio_rows"])
    T = np.exp(before["y"][:n])
    d_model = (now["h"][:n] - before["h"][:n]) * T
    d_obs = (now["y"][:n] - before["y"][:n]) * T
    lines += ["", f"the {n} radio rows, in kelvin (the rows are in ln T): the observed side changes by at most "
                  f"{np.max(np.abs(d_obs)):.4f} K; the model side by at most {np.max(np.abs(d_model)):.4f} K, RMS "
                  f"{np.sqrt(np.mean(d_model ** 2)):.4f} K, mean {np.mean(d_model):+.4f} K"]
    # What the one solve leads to on each side: the rows' prediction at the solved state, and the wind.
    lead = lambda a: (a["h"][:n] + a["H"][:n] @ (a["state"] - a["start"])) * T
    d_lead = lead(now) - lead(before)
    lines.append(f"the delivered temperature the solve leads to, by the rows: changes by at most {np.max(np.abs(d_lead)):.4f} K, "
                 f"RMS {np.sqrt(np.mean(d_lead ** 2)):.4f} K")
    w_now, w_before = driver.wind_dataset(problem, now["state"]), driver.wind_dataset(problem, before["state"])
    d = w_now["u_total_ms"].values - w_before["u_total_ms"].values
    u = w_before["u_total_ms"].values
    lat = w_now["latitude_planetographic_deg"].values
    p = w_now["pressure_Pa"].values
    with xr.open_dataset("fits/voyager_fit_4/voyager_fit_4_wind.nc") as written:
        sd = written["u_total_uncertainty_ms"].values
    lines += ["", "the wind the solve leads to, now minus before, m/s",
              "mbar; largest |change| and its latitude (planetographic), the wind there; RMS; largest |change| over the posterior sd"]
    for mbar in (1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 1.0):
        k = int(np.argmin(np.abs(np.log(p / (mbar * 100.0)))))
        i = int(np.argmax(np.abs(d[:, k])))
        lines.append(f"  {p[k] / 100:7.1f}  {d[i, k]:+8.3f} at {lat[i]:+6.1f} (wind {u[i, k]:+7.1f})  RMS {np.sqrt(np.mean(d[:, k] ** 2)):6.3f}  "
                     f"over sd {np.nanmax(np.abs(d[:, k]) / sd[:, k]):.4f}")
    lines.append(f"over the whole grid: largest |change| {np.max(np.abs(d)):.3f} m/s; materiality is about 1 K or 5 percent of the wind")
    z = now["z"] - before["z"] if now["z"].shape == before["z"].shape else None
    if z is not None:
        lines.append(f"the one-sided rows' values: largest |change| {np.max(np.abs(z)):.3e}; the reference's own margins "
                     f"{np.nanmax(np.abs(now['reference_margin'] - before['reference_margin'])):.3e}")
    (HERE / "fit4_change.log").write_bytes((NEWLINE.join(lines) + NEWLINE).encode("utf-8"))
    print(NEWLINE.join(lines))


if __name__ == "__main__":
    main()
