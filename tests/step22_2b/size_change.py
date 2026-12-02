"""SPEC_22 Step 2b item 2, where the second interpolant is not in the code: the size of the smallest change that
reads the shear as linear between layer midpoints, from the files alone. Nothing is run and no module is changed.

Run from the repository root after `locate_steps.py`: `python tests/step22_2b/size_change.py`.

The reading: with `x = ln p` and the file's nodes `x_k` (uniform, `h`), the shear at each layer's midpoint is the
file's secant `s_k = (u_(k+1) - u_k) / h`, linear in `x` between midpoints, constant in the half layers at the two
ends, and the wind is its integral from the file's reference level, where the file's value is kept. The wind is then
continuous with a continuous shear. Over layer `k` its increment is `h s_k + h (s_(k-1) - 2 s_k + s_(k+1)) / 8`, so

* the wind at a node departs from the file's by `(h / 8) [(s_K - s_(K-1)) - (s_r - s_(r-1))]`, `r` the reference
  level's node: an eighth of the local jump in shear times the spacing, not accumulating;
* a layer's mean shear, and with it the layer mean of the transferred temperature change `D`, departs by an eighth
  of the second difference of the layer values.

Both are sized here: the first on the wind file, the second as a prediction from the staircase `D` of the present
product's runs (`reports/step22_2b/steps.npz`), a layer's value being the median of `D` at its interior levels.
Writes `reports/step22_2b/size_change.log`.
"""

from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path("reports/step22_2b")
RUNS = {"3.0 S": "03s", "31.2 S": "31s", "74.2 S": "74s", "36.3 N": "36n"}


def main() -> int:
    out = []

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    with xr.open_dataset("fits/voyager_fit_3/voyager_fit_3_wind.nc") as wind:
        p = np.asarray(wind["pressure_Pa"].values, dtype="float64")
        lat = np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")
        u = np.asarray(wind["u_total_ms"].values, dtype="float64")
        reference = float(wind["reference_level_pressure_Pa"])
    order = np.argsort(p)
    p, u = p[order], u[:, order]
    x = np.log(p)
    h = float(np.mean(np.diff(x)))
    s = np.diff(u, axis=1) / np.diff(x)[None, :]          # (latitude, layer)
    jump = np.zeros_like(u)                               # s_K - s_(K-1) at node K; zero at the two end nodes
    jump[:, 1:-1] = s[:, 1:] - s[:, :-1]
    r = int(np.argmin(np.abs(x - np.log(reference))))
    say(f"the wind file: reference level {reference:.6g} Pa, node {r} ({p[r]:.6g} Pa); h = {h:.5f}")
    departure = (h / 8.0) * (jump - jump[:, r:r + 1])
    for lo, hi in ((0.2, 1.0), (1.0, 10.0), (10.0, 100.0), (100.0, 1300.0)):
        band = (p / 100.0 >= lo) & (p / 100.0 <= hi)
        d = np.abs(departure[:, band])
        i, k = np.unravel_index(np.argmax(d), d.shape)
        say(f"    the wind at the nodes, {lo:g} to {hi:g} mbar: largest departure from the file's {d.max():.3f} m/s at "
            f"{lat[i]:+.1f} deg, {p[band][k] / 100:.2f} mbar; RMS {np.sqrt(np.mean(d ** 2)):.3f} m/s; the largest jump in "
            f"shear there {np.abs(jump[:, band]).max():.1f} m/s per unit ln p")

    kept = np.load(HERE / "steps.npz")
    nodes = kept["nodes"]
    say()
    say("the layer mean of the transferred change, predicted departure (an eighth of the second difference of the "
        "layers' values), K:")
    for name, tag in RUNS.items():
        pr, D = kept[f"{tag}_p"], kept[f"{tag}_D"]
        k = np.searchsorted(nodes, pr, side="right") - 1
        near = np.min(np.abs(np.log(pr)[:, None] - np.log(nodes)[None, :]), axis=1) < 1.0e-3
        layers = np.unique(k[~near])
        value = np.array([np.median(D[(k == j) & ~near]) for j in layers])
        spread = max(float(np.ptp(D[(k == j) & ~near])) for j in layers)
        top = np.array([nodes[j] for j in layers]) / 100.0
        second = np.zeros_like(value)
        second[1:-1] = value[:-2] - 2.0 * value[1:-1] + value[2:]
        predicted = second / 8.0
        line = []
        for lo, hi in ((1.0, 3.0), (3.0, 30.0), (30.0, 300.0), (300.0, 1300.0)):
            band = (top >= lo) & (top < hi)
            j = np.argmax(np.abs(predicted[band]))
            line.append(f"{lo:g} to {hi:g} mbar {np.abs(predicted[band]).max():.3f} (at {top[band][j]:.1f})")
        whole = (top >= 1.0) & (top < 1300.0)
        say(f"    {name}: {layers.size} layers, D within a layer constant to {spread:.4f} K; largest step between layers "
            f"{np.abs(np.diff(value[whole])).max():.3f} K; predicted departure of the layer mean: " + "; ".join(line)
            + f"; layers over 0.1 K: {int((np.abs(predicted[whole]) > 0.1).sum())} of {int(whole.sum())}")
    (HERE / "size_change.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
