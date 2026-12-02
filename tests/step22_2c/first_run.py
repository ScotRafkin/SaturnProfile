"""SPEC_22 Step 2c items 1, 3 and 4: the spline reading checked on the wind file, the 3.0 S product run with it, and
the tabulation test at 3.0 S under both readings.

Run from the repository root: `python tests/step22_2c/first_run.py`. Writes `reports/step22_2c/first_run.log` and
`first_run.npz`. Nothing of the product is replaced: the runs are `forward/step22_2c_<reading>_p<n>_03s`.

* The reading (`lib.windfield.WindField(..., vertical="spline")`) on `voyager_fit_3`'s wind: the value at every node
  against the file's; its own derivative in `ln p` against a centered difference; the jump of that derivative across
  the nodes; and how far the wind between two pressure nodes leaves the range of their two values, to 0.2 mbar.
* The present product's four profiles are copied to `reports/step22_2c/linear/` before anything is made again.
* The derived reference at 1, 2 and 4 points per layer, from a copy of the level file under `reports/step22_2c/`
  (8 is the fit's own), and the 3.0 S run from each under each reading.
* The three stop-and-report checks of item 3 on the spline run at 8 points per layer, and the tabulation test of
  item 4.
"""

import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_1"))
import build_product as bp  # noqa: E402
from casspian.lib.windfield import WindField  # noqa: E402
from casspian.tools.wind.estimation import reference  # noqa: E402
from casspian.tools.wind.estimation.radio import layer_mean  # noqa: E402

HERE = Path("reports/step22_2c")
FIT = Path("fits/voyager_fit_3")
WIND = FIT / "voyager_fit_3_wind.nc"
LINDAL = "occul_data/lindal/lindal_reduction.toml"
POINTS = (1, 2, 4, 8)
TOP_Pa = 20.0          # 0.2 mbar
OUT = []


def say(text=""):
    print(text, flush=True)
    OUT.append(text)


def check_reading() -> dict:
    with xr.open_dataset(WIND) as wind:
        wind = wind.load()
    linear, spline = WindField(wind), WindField(wind, vertical="spline")
    lat, p, u = spline.latitude_rad, spline.pressure_Pa, spline.u_total_ms
    LAT, P = np.meshgrid(lat, p, indexing="ij")
    at_nodes = spline.wind_at(LAT, P)
    say(f"the reading on {WIND.name}: {lat.size} latitudes, {p.size} pressure nodes, {p[0]:g} to {p[-1]:g} Pa; end "
        "condition not-a-knot")
    say(f"    the wind at every node against the file's: largest |difference| {np.max(np.abs(at_nodes - u)):.3e} m/s "
        f"({int((at_nodes != u).sum())} of {u.size} nodes not equal bit for bit); the linear reading "
        f"{np.max(np.abs(linear.wind_at(LAT, P) - u)):.3e} m/s")
    # Between the nodes, 40 points to an interval, at the file's latitudes.
    x = spline.ln_pressure
    t = (np.arange(40) + 0.5) / 40.0
    xs = (x[:-1, None] + t[None, :] * np.diff(x)[:, None])            # (intervals, 40)
    inside = np.exp(xs)
    value = spline.wind_at(lat[:, None, None], inside[None, :, :])     # (lat, intervals, 40)
    low = np.minimum(u[:, :-1], u[:, 1:])[:, :, None]
    high = np.maximum(u[:, :-1], u[:, 1:])[:, :, None]
    leaves = np.maximum(np.maximum(low - value, value - high), 0.0).max(axis=2)   # (lat, intervals)
    to_top = p[:-1] >= TOP_Pa
    for label, band in (("0.2 mbar to the bottom of the file", to_top), ("0.2 mbar to 1.3 bar", to_top & (p[1:] <= 1.3e5)),
                        ("above 0.2 mbar", ~to_top)):
        part = leaves[:, band]
        i, k = np.unravel_index(np.argmax(part), part.shape)
        say(f"    the wind between two nodes outside the range of their values, {label}: largest {part.max():.3f} m/s at "
            f"{np.degrees(lat[i]):+.1f} deg, {p[:-1][band][k] / 100:.3f} to {p[1:][band][k] / 100:.3f} mbar; cells over "
            f"1 m/s: {int((part > 1.0).sum())} of {part.size}; over 0.1 m/s: {int((part > 0.1).sum())}")
    difference = np.abs(value - linear.wind_at(lat[:, None, None], inside[None, :, :]))
    part = difference[:, to_top, :]
    say(f"    spline minus linear between the nodes, 0.2 mbar down: largest {part.max():.3f} m/s, RMS "
        f"{np.sqrt(np.mean(part ** 2)):.3f} m/s")
    # The derivative: its own against a centered difference, and its jump across the nodes.
    eps = 1.0e-5
    _, own = spline.wind_derivatives(lat[:, None, None], inside[None, :, :])
    numeric = (spline.wind_at(lat[:, None, None], np.exp(xs + eps)[None]) - spline.wind_at(lat[:, None, None], np.exp(xs - eps)[None])) / (2 * eps)
    say(f"    its own d u / d ln p against a centered difference: largest |difference| {np.max(np.abs(own - numeric)):.2e} "
        f"m/s per unit ln p, where the shear is up to {np.max(np.abs(own)):.0f}")
    interior = p[1:-1]
    _, above = spline.wind_derivatives(lat[:, None], (interior * (1 - 1e-9))[None, :])
    _, below = spline.wind_derivatives(lat[:, None], (interior * (1 + 1e-9))[None, :])
    _, l_above = linear.wind_derivatives(lat[:, None], (interior * (1 - 1e-9))[None, :])
    _, l_below = linear.wind_derivatives(lat[:, None], (interior * (1 + 1e-9))[None, :])
    band = interior >= TOP_Pa
    say(f"    the jump of d u / d ln p across the nodes, 0.2 mbar down: spline {np.max(np.abs(above - below)[:, band]):.2e}, "
        f"linear {np.max(np.abs(l_above - l_below)[:, band]):.2f} m/s per unit ln p")
    return {"node_difference": float(np.max(np.abs(at_nodes - u))), "leaves": float(leaves[:, to_top].max())}


def build_reference(points):
    made = reference.build(str(HERE / "voyager_fit_3_level.nc"), LINDAL, points=points, suffix=f"reference_p{points}")
    return made["slug"], int(made["pressure_Pa"].size)


def profile(name) -> dict:
    with xr.open_dataset(f"forward/{name}/output/{name}_profile.nc") as run:
        label = np.asarray(run["pressure_label_Pa"].values, dtype="float64")
        p = np.asarray(run["pressure_Pa"].values, dtype="float64")
        T = np.asarray(run["temperature_K"].values, dtype="float64")
        margins = {k: float(run.attrs[k]) for k in run.attrs if k.startswith("stability") or k.startswith("superadiabatic")}
    order = np.argsort(p)
    return {"label": label[order], "p": p[order], "T": T[order], "margins": margins}


def means(run, edges):
    W, covered = layer_mean(np.log(run["p"]), edges)
    out = W @ run["T"]
    out[~covered] = np.nan
    return out


if __name__ == "__main__":
    began = time.time()
    HERE.mkdir(parents=True, exist_ok=True)
    reading = check_reading()

    (HERE / "linear").mkdir(exist_ok=True)
    for tag in bp.TARGETS:
        source = Path(f"forward/voyager_fit_3_product_{tag}/output/voyager_fit_3_product_{tag}_profile.nc")
        kept = HERE / "linear" / source.name
        if not kept.exists():
            shutil.copyfile(source, kept)
    shutil.copyfile(FIT / "voyager_fit_3_level.nc", HERE / "voyager_fit_3_level.nc")
    with ProcessPoolExecutor(max_workers=3) as pool:
        for slug, levels in pool.map(build_reference, POINTS[:-1]):
            say(f"{slug}: {levels} levels")
    target = bp.latitude(bp.TARGETS["03s"])
    jobs = []
    for kind in ("spline", "linear"):
        for n in POINTS:
            slug, where = (("voyager_fit_3_reference", FIT.as_posix()) if n == 8 else (f"voyager_fit_3_reference_p{n}", HERE.as_posix()))
            jobs.append((f"step22_2c_{kind}_p{n}_03s", slug, where, WIND.as_posix(), target,
                         f"Step 2c, the product of voyager_fit_3 at {n} points per layer transferred to 3.0 S, the wind read {kind}",
                         kind))
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name in pool.map(lambda job: bp.make_run(*job), jobs):
            say(f"ran {name} ({time.time() - began:.0f} s)")

    with xr.open_dataset(WIND) as wind:
        nodes = np.sort(np.asarray(wind["pressure_Pa"].values, dtype="float64"))
    edges = np.log(nodes)
    mid = np.sqrt(nodes[:-1] * nodes[1:]) / 100.0
    runs = {(kind, n): profile(f"step22_2c_{kind}_p{n}_03s") for kind in ("spline", "linear") for n in POINTS}
    with xr.open_dataset(HERE / "linear" / "voyager_fit_3_product_03s_profile.nc") as run:
        present = {"p": np.sort(np.asarray(run["pressure_Pa"].values, dtype="float64")),
                   "T": np.asarray(run["temperature_K"].values, dtype="float64")[np.argsort(run["pressure_Pa"].values)]}
    say()
    say(f"the linear run made again at 8 points per layer against the present product's 3.0 S profile: largest |dT| "
        f"{np.max(np.abs(runs[('linear', 8)]['T'] - present['T'])):.2e} K")

    # Item 3: the three stop-and-report checks, on the spline run at 8 points per layer.
    say()
    say("item 3, the 3.0 S product with the spline reading, 8 points per layer:")
    ok_nodes = reading["node_difference"] == 0.0
    say(f"    [{'PASS' if ok_nodes else 'FAIL'}] the wind at every node equal to the file's: largest difference "
        f"{reading['node_difference']:.3e} m/s")
    new, old = means(runs[("spline", 8)], edges), means(present, edges)
    d = new - old
    to_1 = (mid >= 1.0) & np.isfinite(d)
    full = np.isfinite(d)
    k1, k2 = np.nanargmax(np.where(to_1, np.abs(d), np.nan)), np.nanargmax(np.abs(d))
    ok_means = float(np.nanmax(np.abs(d[to_1]))) <= 0.1
    say(f"    [{'PASS' if ok_means else 'FAIL'}] layer means of delivered T against the present product, bound 0.1 K: largest "
        f"{abs(d[k1]):.4f} K at {mid[k1]:.1f} mbar to 1 mbar ({int(to_1.sum())} layers), RMS {np.sqrt(np.mean(d[to_1] ** 2)):.4f} K; "
        f"over the whole profile {abs(d[k2]):.4f} K at {mid[k2]:.2f} mbar ({int(full.sum())} layers)")
    with xr.open_dataset(FIT / "voyager_fit_3_reference_thermo.nc") as ref:
        order = np.argsort(ref["pressure_Pa"].values)
        p_ref = np.asarray(ref["pressure_Pa"].values, dtype="float64")[order]
        T_ref = np.asarray(ref["temperature_K"].values, dtype="float64")[order]
    second = {}
    for kind in ("spline", "linear"):
        run = runs[(kind, 8)]
        D = run["T"] - np.interp(np.log(run["label"]), np.log(p_ref), T_ref)
        step = np.diff(D)
        s2 = np.diff(D, 2)
        at = run["p"][1:-1] / 100.0
        band = (at >= 1.0) & (at <= 1300.0)
        every = at >= 0.2
        i = np.argmax(np.where(band, np.abs(s2), 0.0))
        second[kind] = (float(np.max(np.abs(s2[band]))), float(np.max(np.abs(s2[every]))), float(np.max(np.abs(step))), D)
        say(f"    {kind}: delivered minus reference between adjacent levels: the largest second difference "
            f"{np.max(np.abs(s2[band])):.4f} K at {at[i]:.2f} mbar (1 mbar to 1.3 bar), {np.max(np.abs(s2[every])):.4f} K from "
            f"0.2 mbar down, {np.max(np.abs(s2)):.4f} K over the whole profile; the largest first difference "
            f"{np.max(np.abs(step[(np.sqrt(run['p'][1:] * run['p'][:-1]) >= 100.0)])):.4f} K to 1 mbar")
    ok_second = second["spline"][1] < 0.05
    say(f"    [{'PASS' if ok_second else 'FAIL'}] the second difference under 0.05 K (from 0.2 mbar down): "
        f"{second['spline'][1]:.4f} K, where the linear reading gives {second['linear'][1]:.4f} K")
    for kind in ("spline", "linear"):
        m = runs[(kind, 8)]["margins"]
        say(f"    {kind}, the run's own margins: " + ", ".join(f"{k} {v:.5g}" for k, v in m.items()))

    # Item 4: the tabulation test at 3.0 S.
    say()
    say("item 4, the tabulation test at 3.0 S, largest difference in layer mean T between n and n / 2 points per layer, K "
        "(to 1 mbar; over all layers both cover):")
    table = {}
    for kind in ("spline", "linear"):
        row = []
        for n in POINTS[1:]:
            d = means(runs[(kind, n)], edges) - means(runs[(kind, n // 2)], edges)
            good = np.isfinite(d)
            row.append((float(np.max(np.abs(d[good & (mid >= 1.0)]))), float(np.max(np.abs(d[good])))))
        table[kind] = row
        ratios = [row[i][0] / row[i + 1][0] for i in range(len(row) - 1)]
        say(f"    {kind}: " + "; ".join(f"{n} against {n // 2}: {a:.4f}; {b:.4f}" for n, (a, b) in zip(POINTS[1:], row))
            + "; ratios of successive differences " + ", ".join(f"{r:.2f}" for r in ratios)
            + " (2 is first order, 4 second)")
        chosen = next((n for n, (a, b) in zip(POINTS[1:], row) if a <= 0.2), None)
        say(f"        the count the rule would choose at 3.0 S alone, tolerance 0.2 K: {chosen}")
    np.savez(HERE / "first_run.npz", mid=mid, layer_change=new - old, D_spline=second["spline"][3], D_linear=second["linear"][3],
             p_spline=runs[("spline", 8)]["p"], p_linear=runs[("linear", 8)]["p"],
             tabulation_spline=np.array(table["spline"]), tabulation_linear=np.array(table["linear"]))
    say()
    say(f"item 3: {'all three checks pass' if ok_nodes and ok_means and ok_second else 'A CHECK FAILS: stop and report'}")
    say(f"done in {time.time() - began:.0f} s")
    (HERE / "first_run.log").write_bytes(("\n".join(OUT) + "\n").encode("utf-8"))
