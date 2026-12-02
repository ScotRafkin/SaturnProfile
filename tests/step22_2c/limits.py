"""SPEC_22 Step 2c, for the report of the stop: the eight 3.0 S runs of `first_run.py` read again, nothing run.

Run from the repository root: `python tests/step22_2c/limits.py`. On layer means of the wind grid:

* each reading's runs against its own extrapolated limit (the linear reading converges at first order, so its limit
  is taken as `2 M8 - M4`; the spline at second order, `M8 + (M8 - M4) / 3`), with the same limit from the coarser
  pair as a check on the extrapolation;
* the spline run at 8 points per layer against the linear reading's limit, which is the comparison of item 3 with
  the linear product's own truncation taken out.
Writes `reports/step22_2c/limits.log`.
"""

from pathlib import Path

import numpy as np
import xarray as xr

from casspian.tools.wind.estimation.radio import layer_mean

HERE = Path("reports/step22_2c")


def means(name, edges):
    with xr.open_dataset(f"forward/{name}/output/{name}_profile.nc") as run:
        p = np.asarray(run["pressure_Pa"].values, dtype="float64")
        T = np.asarray(run["temperature_K"].values, dtype="float64")
    order = np.argsort(p)
    W, covered = layer_mean(np.log(p[order]), edges)
    out = W @ T[order]
    out[~covered] = np.nan
    return out


def main() -> int:
    out = []

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    with xr.open_dataset("fits/voyager_fit_3/voyager_fit_3_wind.nc") as wind:
        nodes = np.sort(np.asarray(wind["pressure_Pa"].values, dtype="float64"))
    edges, mid = np.log(nodes), np.sqrt(nodes[:-1] * nodes[1:]) / 100.0
    M = {(kind, n): means(f"step22_2c_{kind}_p{n}_03s", edges) for kind in ("spline", "linear") for n in (1, 2, 4, 8)}
    good = np.all([np.isfinite(v) for v in M.values()], axis=0) & (mid >= 1.0)

    def largest(d):
        k = int(np.nanargmax(np.where(good, np.abs(d), np.nan)))
        return f"{abs(d[k]):.4f} K at {mid[k]:.1f} mbar (RMS {np.sqrt(np.mean(d[good] ** 2)):.4f})"

    limit = {"linear": 2.0 * M[("linear", 8)] - M[("linear", 4)], "spline": M[("spline", 8)] + (M[("spline", 8)] - M[("spline", 4)]) / 3.0}
    coarse = {"linear": 2.0 * M[("linear", 4)] - M[("linear", 2)], "spline": M[("spline", 4)] + (M[("spline", 4)] - M[("spline", 2)]) / 3.0}
    say(f"3.0 S, layer means on {int(good.sum())} layers of the wind grid to 1 mbar that every run covers")
    for kind in ("linear", "spline"):
        say(f"    {kind}: its extrapolated limit from 8 and 4 against the same from 4 and 2: {largest(limit[kind] - coarse[kind])}")
        for n in (1, 2, 4, 8):
            say(f"        {n} per layer against its own limit: {largest(M[(kind, n)] - limit[kind])}")
    say(f"    the two limits, spline minus linear: {largest(limit['spline'] - limit['linear'])}")
    say(f"    the spline run at 8 per layer against the linear run at 8 (item 3's comparison): {largest(M[('spline', 8)] - M[('linear', 8)])}")
    say(f"    the spline run at 8 per layer against the linear reading's limit: {largest(M[('spline', 8)] - limit['linear'])}")
    say(f"    the spline run at 2 per layer against the spline's limit: {largest(M[('spline', 2)] - limit['spline'])}")
    d = M[("spline", 8)] - M[("linear", 8)]
    e = M[("linear", 8)] - limit["linear"]
    say(f"    correlation over the layers of (spline 8 minus linear 8) with minus (linear 8 minus its limit): "
        f"{np.corrcoef(d[good], -e[good])[0, 1]:.3f}")
    (HERE / "limits.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
