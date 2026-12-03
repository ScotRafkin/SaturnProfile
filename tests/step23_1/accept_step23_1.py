"""SPEC_23 Step 1 acceptance (v0.5 section 4): the fit `voyager_fit_4` and its product. Run from the repository root
after `tests/step23_1/fit3_unchanged.py`, `synthetic.py`, `fit_step23_1.py` and `build_step23_1.py`:

    python tests/step23_1/accept_step23_1.py

It builds nothing. It reads the fit's kept memory (`reports/step23_1/fit.pkl`), the wind and level files, the
product's runs and section, `voyager_fit_3`'s product as it is on disk (the spline product of SPEC_22 Step 2c), and
the logs of the two tests made before the fit, and writes `reports/step23_1/acceptance.log`, `summary.json` and the
figures `reports/figures/step23_1_*.png`. The Smith et al. (1982) points and the Ingersoll and Pollard (1982) curve
are drawn for comparison only.
"""

from __future__ import annotations

import json
import pickle
import subprocess
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_2"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step23_0"))
import accept_step22_2 as base  # noqa: E402
import radii  # noqa: E402

from casspian.lib import heat_capacity as hc  # noqa: E402
from casspian.lib import io as cio  # noqa: E402
from casspian.tools.wind.estimation.radio import Profile, Representativeness, read_profile  # noqa: E402

HERE = Path("reports/step23_1")
FIG = Path("reports/figures")
FIT, OLD = Path("fits/voyager_fit_4"), Path("fits/voyager_fit_3")
CONTROL = FIT / "voyager_fit_4.toml"
CLOSURE_K = 0.1
SMITH = Path("data_static/winds/smith1982_fig4_points.csv")
INGERSOLL = Path("data_static/winds/ingersoll_pollard1982_fig5_curve.csv")
say, record, row, at_standard, run_profile, means_on, on_isobars = (base.say, base.record, base.row, base.at_standard,
                                                                    base.run_profile, base.means_on, base.on_isobars)
PROFILES, summary = base.PROFILES, base.summary


def main() -> int:
    kept = pickle.load(open(HERE / "fit.pkl", "rb"))
    with open(CONTROL, "rb") as handle:
        control = tomllib.load(handle)
    r, rep_t = control["radio"], control["representativeness"]
    rep = Representativeness(float(rep_t["sigma_K"]), float(rep_t["sigma_reference_Pa"]), float(rep_t["sigma_exponent"]),
                             float(rep_t["sigma_cap_K"]), float(rep_t["correlation_ln_p"]), rep_t["correlation_form"])
    entries = {r["reference"]["name"]: r["reference"], **{t["name"]: t for t in r["target"]}}
    observed = {name: read_profile(Profile(name, e["latitude_planetocentric_deg"], e["thermo"], e.get("uncertainty", "")))
                for name, e in entries.items()}
    latitude = {name: float(e["latitude_planetocentric_deg"]) for name, e in entries.items()}
    names = list(entries)
    targets = [n for n in names if n != r["reference"]["name"]]
    run = control["base"]["run"]
    composition = cio.read(Path("forward") / run / "inputs" / f"{run}_composition.nc", "composition").load()
    tolerance = float(control["stability"]["tolerance"])
    nodes = np.sort(np.asarray(kept["nodes_Pa"], dtype="float64"))
    edges, centers = np.log(nodes), np.sqrt(nodes[:-1] * nodes[1:])
    with xr.open_dataset(FIT / "voyager_fit_4_level.nc") as handle:
        level = handle.load()
    with xr.open_dataset(OLD / "voyager_fit_3_level.nc") as handle:
        level3 = handle.load()
    offset = np.full(centers.size, np.nan)
    offset[np.searchsorted(nodes, level["pressure_top_Pa"].values * (1 - 1e-9))] = level["level_offset_K"].values
    offset3 = np.full(centers.size, np.nan)
    offset3[np.searchsorted(nodes, level3["pressure_top_Pa"].values * (1 - 1e-9))] = level3["level_offset_K"].values
    points = int(level.attrs["points_per_layer"])
    wind4 = xr.open_dataset(FIT / "voyager_fit_4_wind.nc").load()
    wind3 = xr.open_dataset(OLD / "voyager_fit_3_wind.nc").load()
    lat_c, lat_g = kept["latitude_planetocentric_deg"], kept["latitude_planetographic_deg"]
    graphic = lambda c: np.interp(c, lat_c, lat_g)
    centric = lambda g: np.interp(g, lat_g, lat_c)
    both = lambda c: f"{graphic(c):+.1f} ({c:+.1f})"
    (cloud_name, cloud), = kept["winds"].items()
    rows_c = cloud["latitude_planetocentric_deg"]
    near = np.min(np.abs(lat_c[:, None] - rows_c[None, :]), axis=1)
    at_data, in_gap = near <= 0.5, (near > 0.5) & (np.abs(lat_c) < 90.0)

    say("SPEC_23 Step 1 acceptance: the fit voyager_fit_4 and its product")
    say(f"the fit: passes, first fit {kept['passes'][0]}, second fit {kept['passes'][1]}, {kept['seconds'] / 3600:.1f} h; the wind made "
        f"{wind4.attrs['created_at']}; IRIS systematic parts {wind4.attrs['iris_systematic_per_rad']}; {points} points per layer; the "
        f"reading {kept['reading']}; the state {kept['n_shear']} shear coefficients and {kept['n_ref']} of the reference wind; "
        f"{rows_c.size} wind rows ({cloud_name}) at {cloud['nominal_Pa'] / 100:.1f} mbar, range {cloud['range_Pa'][0] / 100:.0f} to "
        f"{cloud['range_Pa'][1] / 100:.0f} mbar")
    say()
    say("the tabulation's tests, largest difference in layer mean T between n and n / 2 points per layer, K:")
    for test in kept["tabulation"]["tests"]:
        say(f"    {test['where']}: {test['points']} against {test['points'] // 2}: "
            + ", ".join(f"{k} {v:.3f}" for k, v in test["estimate_K"].items()))
    say("the stability outcome at every linearization of the passes:")
    for n, o in enumerate(kept["outcomes"]):
        say(f"    {n:2d}: over {o['over']:4d} at {o['latitudes_over']:2d} latitudes; least stable {o['largest_excess']:+.5f} at "
            f"{o['at_latitude_deg']:.1f} deg, {o['at_pressure_Pa'][0] / 100:.0f} to {o['at_pressure_Pa'][1] / 100:.0f} mbar; followed "
            f"{o['watched']:4d}, farthest past {o['overshoot']:.5f}; outcome {'holds' if o['ok'] else 'does not hold'}")
    say("the largest change in delivered T at each pass, K: first fit " + "; ".join(
        f"{max(c.values()):.3f}" for c in kept["first_changes_K"]) + "; second fit " + "; ".join(
        f"{max(c.values()):.3f}" for c in kept["changes_K"]))
    say()

    # ---- 1. Lindal's answer, and voyager_fit_3, unchanged -----------------------------------------------------
    before = dict(line.split()[::-1] for line in Path("reports/step22_1/lindal_md5_before.txt").read_text().splitlines())
    now = subprocess.run("md5sum occul_data/lindal/lindal_*.nc occul_data/lindal/lindal_*.toml occul_data/lindal/lindal_temperature_uncertainty.csv",
                         shell=True, capture_output=True, text=True).stdout
    after = dict(line.split()[::-1] for line in now.splitlines())
    changed = [k for k in before if after.get(k) != before[k]]
    status = subprocess.run(["git", "status", "--short", "occul_data"], capture_output=True, text=True).stdout.strip()
    again, was = run_profile("step23_1_lindal_check"), run_profile("lindal_voyager_fit_2")
    same = again["p"].size == was["p"].size and float(np.max(np.abs(again["T"] - was["T"]))) == 0.0 and \
        float(np.max(np.abs(again["p"] - was["p"]))) == 0.0
    unchanged = (HERE / "fit3_unchanged.log").read_text().strip().splitlines()
    record(1, "Lindal's registered files and answer unchanged; voyager_fit_3's linearization equal in every value under the new code",
           not changed and not status and same and unchanged[-1] == "every array equal: yes",
           f"{len(before)} registered Lindal files by md5, before SPEC_22 and now: {len(changed)} changed; git status of occul_data/: "
           f"{status or 'clean'}\nhis full-resolution single-anchor run of hypothesis 4 (lindal_voyager_fit_2) made again by the forward "
           f"model as it now is ({again['made']}): T and p equal, largest |dT| {np.max(np.abs(again['T'] - was['T'])):.1e} K\n"
           f"voyager_fit_3's control file under the code before and after (tests/step23_1/fit3_unchanged.py), one linearization at its "
           f"final state and its solve, {len(unchanged) - 4} arrays (the prior, the wind, y, h, H, R, the one-sided rows, the section's "
           f"excess, the solve's state and weights): {unchanged[-1]}")

    # ---- 2. the synthetic test --------------------------------------------------------------------------------
    syn = json.loads((HERE / "synthetic.json").read_text())
    record(2, "synthetic, before real data: the recovered reference wind within its posterior sd at the bins, and across the gaps "
              "the RMS of the normalized error no more than 1 with no more than 5 percent beyond two sd, over the gaps and in "
              "each named gap (REVIEW_23_step1)", syn["passed_bins"] and syn["passed_gaps"],
           "\n".join(line.strip() for line in (HERE / "synthetic.log").read_text(encoding="utf-8").splitlines()[1:]))
    summary["synthetic"] = syn

    # ---- 3. convergence and the tabulation --------------------------------------------------------------------
    last = kept["tabulation"]["tests"][-1]
    ok = last["points"] == points == kept["tabulation"]["points"] and max(last["estimate_K"].values()) <= kept["tabulation"]["tolerance_K"]
    record(3, "the fit converges under the existing stopping rule, with n found by the tabulation rule", ok,
           f"converged: first fit {kept['passes'][0]} passes, second fit {kept['passes'][1]}; the last change in delivered T "
           f"{max(kept['changes_K'][-1].values()):.3f} K against {control['solve']['tolerance_K']} K\nfound {points} points per layer, the "
           "level file's own; the fit's anchors made: "
           + ", ".join(f"{n} per layer {v} levels" for n, v in sorted(kept["tabulation"]["anchor_levels"].items()))
           + f"\nthe last test, {last['where']}, {last['points']} against {last['points'] // 2}: "
           + ", ".join(f"{k} {v:.3f} K" for k, v in last["estimate_K"].items()) + f"; tolerance {kept['tabulation']['tolerance_K']} K")
    summary["tabulation"] = {"points": points, "tests": kept["tabulation"]["tests"], "passes": kept["passes"]}

    # ---- 4. stability -----------------------------------------------------------------------------------------
    product = {name: run_profile(f"voyager_fit_4_product_{PROFILES[name][0]}") for name in names}
    product3 = {name: run_profile(f"voyager_fit_3_product_{PROFILES[name][0]}") for name in names}
    with xr.open_dataset("sections/voyager_fit_4_product/voyager_fit_4_product_section.nc") as handle:
        section = handle.load()
    with xr.open_dataset("sections/voyager_fit_3_product/voyager_fit_3_product_section.nc") as handle:
        section3 = handle.load()
    lat_s = section["latitude_planetocentric_deg"].values
    layer_margin, level_margin = section["stability_margin_wind_layer"].values, section["stability_margin"].values
    over_layers = int(section.attrs["superadiabatic_wind_layers"])
    least = min(float(section.attrs["stability_margin_wind_layer_minimum"]),
                *(product[n]["stability_margin_wind_layer_minimum"] for n in names))
    runs_over = {n: int(product[n]["superadiabatic_wind_layers"]) for n in names}
    negative = np.isfinite(level_margin) & (level_margin < 0.0)
    lines = [f"the product's section, {lat_s.size} latitudes, on the layers of the wind grid: {over_layers} of "
             f"{int(np.isfinite(layer_margin).sum())} superadiabatic; the least stable margin "
             f"{section.attrs['stability_margin_wind_layer_minimum']:+.5f} at "
             f"{section.attrs['stability_margin_wind_layer_minimum_latitude_planetocentric_deg']:.1f} deg, "
             f"{section.attrs['stability_margin_wind_layer_minimum_pressure_label_Pa'] / 100:.0f} mbar",
             "the product's four runs, on the layers of the wind grid: " + "; ".join(
                 f"{n} {runs_over[n]} superadiabatic, smallest margin {product[n]['stability_margin_wind_layer_minimum']:+.5f} at "
                 f"{product[n]['stability_margin_wind_layer_minimum_pressure_Pa'] / 100:.0f} mbar" for n in names),
             f"the least stable layer of the delivered field: margin {least:+.5f}; tolerance {tolerance}",
             f"the fit's own test of the product: over {kept['product']['over']}, least stable excess "
             f"{kept['product']['largest_excess']:+.5f}",
             f"for comparison, voyager_fit_3's product (the spline reading): {int(section3.attrs['superadiabatic_wind_layers'])} "
             f"superadiabatic layers of the wind grid, the least stable margin {np.nanmin(section3['stability_margin_wind_layer'].values):+.5f}"]
    record(4, f"no layer of the wind grid over the normal adiabat in the product's section or runs, read with the spline, and the least "
              f"stable within {tolerance} of it", over_layers == 0 and not any(runs_over.values()) and 0.0 <= least <= tolerance,
           "\n".join(lines))
    summary["stability"] = {"section_superadiabatic_wind_layers": over_layers, "least_stable_margin": least,
                            "runs_over": runs_over, "between_levels_over": int(negative.sum()),
                            "between_levels_largest_excess": float(-np.nanmin(level_margin))}

    # ---- 5. closure -------------------------------------------------------------------------------------------
    lines, worst = [], 0.0
    summary["closure"] = {}
    for name in targets:
        d = means_on(product[name]["p"], product[name]["T"], edges) - (kept["final_layer_means"][name] + offset)
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        worst = max(worst, float(np.max(np.abs(d[band]))))
        summary["closure"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "largest_K": float(np.max(np.abs(d[good])))}
        lines.append(f"{PROFILES[name][1]}: {int(good.sum())} layers; the product's run minus the fit's prediction (its final run's layer "
                     f"mean plus the offset), largest {np.max(np.abs(d[band])):.3f} K to 1 mbar, {np.max(np.abs(d[good])):.3f} K over all; at "
                     "730, 290, 110, 30, 10, 1, 0.3 mbar " + row(at_standard(centers[good], d[good]), "{:+8.3f}"))
    record(5, f"closure at the three targets, on layer means to 1 mbar, the fit and the product on one reading, bound {CLOSURE_K} K",
           worst < CLOSURE_K, "\n".join(lines))

    # ---- 6. reported ------------------------------------------------------------------------------------------
    ratios = kept["consistency_final"]
    lines = ["each group's misfit over expected at the final state: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in ratios.items()),
             "    misfit and expected value by group: " + ", ".join(f"{k} {v['misfit']:.2f} of {v['expected']:.2f} ({v['count']} rows)"
                                                                   for k, v in ratios.items()),
             "    voyager_fit_3 (reports/step22_2/fit.pkl): " + ", ".join(
                 f"{k} {v['ratio']:.2f}" for k, v in pickle.load(open("reports/step22_2/fit.pkl", "rb"))["consistency_final"].items())]
    resid = kept["observed_y"][kept["observed_groups"] == cloud_name] - kept["observed_h"][kept["observed_groups"] == cloud_name]
    lines.append(f"    the cloud rows at the final state: observed minus the model's wind, RMS {np.sqrt(np.mean(resid ** 2)):.2f} m/s, largest "
                 f"{np.max(np.abs(resid)):.1f} m/s at {both(rows_c[np.argmax(np.abs(resid))])}; over u_rms RMS "
                 f"{np.sqrt(np.mean((resid / cloud['sigma_ms']) ** 2)):.2f}, largest {np.max(np.abs(resid / cloud['sigma_ms'])):.2f}; the level "
                 f"error |d| / sqrt(12) at the final state: median {np.median(np.abs(cloud['level_error_d_ms'])) / np.sqrt(12):.2f} m/s, largest "
                 f"{np.max(np.abs(cloud['level_error_d_ms'])) / np.sqrt(12):.2f}")
    down = kept["weights"] < 1.0
    lines.append(f"    Huber's rule on the last linearization: {int(down.sum())} of {down.size} rows downweighted, the smallest weight "
                 f"{kept['weights'].min():.3f}")
    summary["misfit"] = {k: v["ratio"] for k, v in ratios.items()}

    # The change from voyager_fit_3: the wind.
    p_w = wind4["pressure_Pa"].values
    own = (p_w >= 20.0) & (p_w <= 1.3e5)
    du = (wind4["u_total_ms"].values - wind3["u_total_ms"].values)[:, own]
    dref = wind4["u_reference_ms"].values - wind3["u_reference_ms"].values
    lines.append("the wind, voyager_fit_4 minus voyager_fit_3, 0.2 mbar to 1.3 bar, m/s (expected from Step 0: 13 at most within 10 deg "
                 "of the equator and a few elsewhere, apart from the gaps):")
    summary["wind_change"] = {}
    for label, band in (("at data, within 10 deg of the equator", at_data & (np.abs(lat_c) <= 10)),
                        ("at data, 10 to 30 deg", at_data & (np.abs(lat_c) > 10) & (np.abs(lat_c) <= 30)),
                        ("at data, poleward of 30 deg", at_data & (np.abs(lat_c) > 30)),
                        ("the ring shadow", in_gap & (lat_c > -9.0) & (lat_c < -1.5)),
                        ("the small gaps", in_gap & (np.abs(lat_c) < 60) & ~((lat_c > -9.0) & (lat_c < -1.5))),
                        ("poleward of the last rows", in_gap & (np.abs(lat_c) >= 60))):
        part = du[band]
        i, j = np.unravel_index(int(np.argmax(np.abs(part))), part.shape)
        summary["wind_change"][label] = {"largest": float(np.abs(part).max()), "rms": float(np.sqrt(np.mean(part ** 2))),
                                         "reference_largest": float(np.max(np.abs(dref[band])))}
        lines.append(f"    {label} ({int(band.sum())} latitudes): largest {part[i, j]:+.1f} at {both(lat_c[band][i])}, "
                     f"{p_w[own][j] / 100:.1f} mbar; RMS {np.sqrt(np.mean(part ** 2)):.1f}; the reference wind alone largest "
                     f"{np.max(np.abs(dref[band])):.1f}, RMS {np.sqrt(np.mean(dref[band] ** 2)):.1f}")
    lines.append("delivered temperature, the product of voyager_fit_4 minus the product of voyager_fit_3 (the spline product, 8 points per "
                 "layer), layer means, K (expected under 0.5 K to 1 mbar):")
    summary["temperature_change"] = {}
    for name in names:
        d = means_on(product[name]["p"], product[name]["T"], edges) - means_on(product3[name]["p"], product3[name]["T"], edges)
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        k = int(np.nanargmax(np.where(band, np.abs(d), np.nan)))
        summary["temperature_change"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "at_mbar": float(centers[k] / 100)}
        lines.append(f"    {PROFILES[name][1]}: largest {np.max(np.abs(d[band])):.3f} at {centers[k] / 100:.1f} mbar to 1 mbar; RMS "
                     f"{np.sqrt(np.mean(d[band] ** 2)):.3f}; above 1 mbar largest "
                     f"{(np.max(np.abs(d[good & (centers < 100.0)])) if (good & (centers < 100.0)).any() else float('nan')):.2f}; at 730, 290, "
                     "110, 30, 10, 1, 0.3 mbar " + row(at_standard(centers[good], d[good]), "{:+8.3f}"))
    grid = np.geomspace(1.25e5, 1.0e2, 120)
    d_sec = on_isobars(section, grid) - on_isobars(section3, grid)
    i, j = np.unravel_index(int(np.nanargmax(np.abs(d_sec))), d_sec.shape)
    lines.append(f"    the two sections on isobars to 1 mbar, {lat_s.size} latitudes: largest |difference| {np.nanmax(np.abs(d_sec)):.2f} K at "
                 f"{lat_s[i]:.1f} deg, {grid[j] / 100:.0f} mbar; RMS {np.sqrt(np.nanmean(d_sec ** 2)):.2f} K")
    summary["temperature_change"]["section_largest_K"] = float(np.nanmax(np.abs(d_sec)))
    lines.append("delivered minus observed at the profiles' own levels, RMS to 1 mbar, K (voyager_fit_4's product; voyager_fit_3's):")
    for name in names:
        pp, TT, _ = observed[name]
        inside = pp >= 100.0
        a = np.interp(np.log(pp), np.log(product[name]["p"]), product[name]["T"], left=np.nan, right=np.nan) - TT
        b = np.interp(np.log(pp), np.log(product3[name]["p"]), product3[name]["T"], left=np.nan, right=np.nan) - TT
        lines.append(f"    {PROFILES[name][1]}: {np.sqrt(np.nanmean(a[inside] ** 2)):.2f}; {np.sqrt(np.nanmean(b[inside] ** 2)):.2f}")
    d = offset - offset3
    good = np.isfinite(d)
    lines.append(f"the level offset against voyager_fit_3's: largest change to 1 mbar {np.max(np.abs(d[good & (centers >= 100.0)])):.2f} K, "
                 f"over all {np.nanmax(np.abs(d)):.2f} K; Lambda at 730, 290, 110, 30, 10, 1, 0.3 mbar "
                 + row(at_standard(centers[good], offset[good])) + "; voyager_fit_3 " + row(at_standard(centers[good], offset3[good])))

    # The withheld bands.
    lines.append("a band of cloud rows withheld and predicted from everything else, on the final linearization (observed minus "
                 "predicted; the prediction's posterior sd; with the row's own error added):")
    summary["withheld"] = {}
    for name, w in kept["withheld"].items():
        z_pred, z_all = w["error_ms"] / w["sd_prediction_ms"], w["error_ms"] / w["sd_with_data_error_ms"]
        summary["withheld"][name] = {"count": int(w["count"]), "rms_error_ms": float(np.sqrt(np.mean(w["error_ms"] ** 2))),
                                     "rms_over_prediction_sd": float(np.sqrt(np.mean(z_pred ** 2))),
                                     "rms_over_total_sd": float(np.sqrt(np.mean(z_all ** 2))),
                                     "weighted_over_count": float(w["weighted"] / w["count"])}
        lines.append(f"    {name.split(': ', 1)[1]} ({w['count']} rows, planetographic {w['latitude_planetographic_deg'].min():+.1f} to "
                     f"{w['latitude_planetographic_deg'].max():+.1f}): error mean {np.mean(w['error_ms']):+.1f}, RMS "
                     f"{np.sqrt(np.mean(w['error_ms'] ** 2)):.1f}, largest {w['error_ms'][np.argmax(np.abs(w['error_ms']))]:+.1f} m/s; the "
                     f"prediction's sd median {np.median(w['sd_prediction_ms']):.1f}, largest {w['sd_prediction_ms'].max():.1f} m/s; error over "
                     f"the prediction's sd RMS {np.sqrt(np.mean(z_pred ** 2)):.2f}, largest {np.max(np.abs(z_pred)):.2f}; over the sd with the "
                     f"row's own error RMS {np.sqrt(np.mean(z_all ** 2)):.2f}; the whole band's weighted misfit over its count "
                     f"{w['weighted'] / w['count']:.2f}")

    # The posterior sd of the wind.
    sd = wind4["u_total_uncertainty_ms"].values
    lines.append("the posterior sd of the wind, m/s (median, largest) by latitude band; voyager_fit_3's, with the reference wind held, "
                 "in parentheses:")
    summary["wind_sd"] = {}
    for level_Pa in (1.0e5, 1.0e4, 1.0e3):
        k = int(np.argmin(np.abs(np.log(p_w / level_Pa))))
        parts = []
        for label, band in (("at data, within 10 deg of the equator", at_data & (np.abs(lat_c) <= 10)),
                            ("at data, 10 to 60 deg", at_data & (np.abs(lat_c) > 10) & (np.abs(lat_c) <= 60)),
                            ("at data, poleward of 60 deg", at_data & (np.abs(lat_c) > 60)),
                            ("the ring shadow", in_gap & (lat_c > -9.0) & (lat_c < -1.5)),
                            ("poleward of the last rows", in_gap & (np.abs(lat_c) >= 60))):
            parts.append(f"{label} {np.median(sd[band, k]):.1f}, {sd[band, k].max():.1f} "
                         f"({np.median(wind3['u_total_uncertainty_ms'].values[band, k]):.1f}, {wind3['u_total_uncertainty_ms'].values[band, k].max():.1f})")
            summary["wind_sd"][f"{level_Pa / 100:.0f} mbar, {label}"] = [float(np.median(sd[band, k])), float(sd[band, k].max())]
        lines.append(f"    {p_w[k] / 100:.0f} mbar: " + "; ".join(parts))

    # Between delivered levels.
    lines.append(f"the margin between delivered levels: the section, {int(negative.sum())} of {int(np.isfinite(level_margin).sum())} level "
                 f"pairs over the adiabat at {int(negative.any(axis=1).sum())} latitudes, the largest excess {-np.nanmin(level_margin):+.5f}")
    if negative.any():
        T_sec, p_sec = section["temperature_K"].values, section["pressure_Pa"].values
        i, j = np.nonzero(negative)
        size = -level_margin[i, j] * np.abs(np.log(p_sec[i, j + 1] / p_sec[i, j])) * T_sec[i, j]
        lines.append(f"    as temperature across the pair of levels: largest {size.max():.4f} K, median {np.median(size):.4f} K; between "
                     f"{section['pressure_label_Pa'].values[j].min() / 100:.0f} and {section['pressure_label_Pa'].values[j].max() / 100:.0f} mbar, "
                     f"{lat_s[i].min():.1f} to {lat_s[i].max():.1f} deg")
    lines.append("    the four runs, between delivered levels: " + "; ".join(
        f"{n} {int(product[n]['superadiabatic_layers'])} over, smallest margin {product[n]['stability_margin_minimum']:+.5f}" for n in names))
    n3 = np.isfinite(section3["stability_margin"].values) & (section3["stability_margin"].values < 0.0)
    lines.append(f"    voyager_fit_3's product: {int(n3.sum())} pairs over, the largest excess {-np.nanmin(section3['stability_margin'].values):+.5f}")

    # How far the reference wind moves after the first pass.
    first, second = kept["reference_first_fit_ms"], kept["reference_second_fit_ms"]
    final_ref, after_first = kept["reference_final_ms"], first[1]
    moved = final_ref - after_first
    lines.append("how far the reference wind moves after the first pass (the state after the first pass's solve against the final "
                 f"state): at data largest {np.max(np.abs(moved[at_data])):.2f} m/s at {both(lat_c[at_data][np.argmax(np.abs(moved[at_data]))])}, "
                 f"RMS {np.sqrt(np.mean(moved[at_data] ** 2)):.2f}; in the gaps largest {np.max(np.abs(moved[in_gap])):.2f} m/s at "
                 f"{both(lat_c[in_gap][np.argmax(np.abs(moved[in_gap]))])}; to be reported first if over 10 m/s where there are data")
    lines.append("    the first pass itself, from the start (the held wind on the basis): at data largest "
                 f"{np.max(np.abs((first[1] - first[0])[at_data])):.1f} m/s, in the gaps {np.max(np.abs((first[1] - first[0])[in_gap])):.1f} m/s; "
                 "then pass by pass, the largest change anywhere: first fit "
                 + ", ".join(f"{np.max(np.abs(b - a)):.2f}" for a, b in zip(first[1:-1], first[2:]))
                 + "; second fit " + ", ".join(f"{np.max(np.abs(b - a)):.2f}" for a, b in zip(second[:-1], second[1:])))
    summary["reference_moved_after_first_pass"] = {"at_data_largest_ms": float(np.max(np.abs(moved[at_data]))),
                                                   "gaps_largest_ms": float(np.max(np.abs(moved[in_gap])))}

    # The gaps drawn again with the 2 deg jet length.
    ref_sd = kept["reference_sd_ms"]
    lines.append(f"the gaps under the fit (jet length {control['reference_wind']['jet_latitude_correlation_deg']} deg, basis step "
                 f"{180.0 / (kept['n_ref'] + 1):.2f} deg): the fitted reference wind at {float(wind4['reference_level_pressure_Pa']) / 100:.0f} "
                 "mbar and its posterior sd, m/s; the wind held until now beside it:")
    summary["gaps"] = []
    for c in (-9.0, -8.0, -7.0, -6.0, -5.0, -4.0, -3.0, -2.0, 80.0, 82.5, 85.0, 87.5, -70.0, -72.5, -75.0, -80.0, -85.0):
        i = int(np.argmin(np.abs(lat_c - c)))
        summary["gaps"].append({"centric": c, "mean": float(final_ref[i]), "sd": float(ref_sd[i]), "held": float(wind3["u_reference_ms"].values[i])})
        lines.append(f"    {both(c):22s} {final_ref[i]:7.1f} +- {ref_sd[i]:5.1f}   held {wind3['u_reference_ms'].values[i]:7.1f}")
    lines.append(f"    the posterior sd of the reference wind at data: median {np.median(ref_sd[at_data]):.1f} m/s, largest "
                 f"{ref_sd[at_data].max():.1f}; the prior's sd {np.median(kept['reference_prior_sd_ms'][at_data]):.0f}")

    # The 100 mbar radii, beside Step 0's.
    radii.HERE = HERE
    radii.TARGETS = {k: (v[0], v[1].replace("voyager_fit_3", "voyager_fit_4")) for k, v in radii.TARGETS.items()}
    radii.main()
    step0 = {e["point"]: e["miss_km"] for e in json.loads(Path("reports/step23_0/radii.json").read_text())}
    now = json.loads((HERE / "radii.json").read_text())
    lines.append("the delivered 100 mbar radius against the measured one (a check; nothing of it enters the fit), delivered minus "
                 "measured, km: " + "; ".join(f"{e['point']} {e['miss_km']:+.1f} ({e['in_errors']:+.1f} errors of 4 km; Step 0, "
                                              f"voyager_fit_3: {step0[e['point']]:+.1f})" for e in now))
    summary["radii"] = now

    # The product's own truncation and identity.
    half = {name: run_profile(f"step23_1_half_{PROFILES[name][0]}") for name in targets}
    lines.append(f"the product's truncation, {points} against {points // 2} point(s) per layer, layer means: " + ", ".join(
        f"{n} {np.nanmax(np.abs(means_on(product[n]['p'], product[n]['T'], edges) - means_on(half[n]['p'], half[n]['T'], edges))):.4f} K"
        for n in targets))
    lines.append("the pressure identity of the product's runs, largest |p produced / p label - 1|: "
                 + ", ".join(f"{n} {product[n]['identity']:.1e}" for n in names))
    record(6, "reported, not bounded", None, "\n".join(lines))

    # ---- 7. figures, absolute first ---------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 4, figsize=(20, 13), sharey=True, gridspec_kw={"height_ratios": [3, 2]})
    for column, name in enumerate(names):
        pp, TT, ss = observed[name]
        total = np.hypot(ss, rep.sigma(pp))
        ax = axes[0, column]
        ax.fill_betweenx(pp / 100, TT - total, TT + total, color="0.88", label="with sigma_rep added")
        ax.fill_betweenx(pp / 100, TT - ss, TT + ss, color="0.70", label="measurement error")
        ax.plot(TT, pp / 100, "k-", linewidth=0.9, label="observed")
        ax.plot(product3[name]["T"], product3[name]["p"] / 100, color="C0", linewidth=1.0, label="the product of voyager_fit_3")
        ax.plot(product[name]["T"], product[name]["p"] / 100, color="C3", linewidth=1.3, label="the product of voyager_fit_4")
        deepest = int(np.argmax(pp))
        for mode, style in (("normal", "--"), ("equilibrium", ":")):
            pa, ta = hc.adiabat(float(TT[deepest]), float(pp[deepest]), 1.0e4, composition, latitude[name], mode)
            ax.plot(ta, pa / 100.0, color="0.35", linestyle=style, linewidth=1.1, label=f"dry adiabat, {mode} H2")
        ax.set_title(PROFILES[name][1], fontsize=10)
        ax.set_xlabel("temperature (K)")
        ax.set_xlim(60, 190)
        if column == 0:
            ax.legend(fontsize=7, loc="lower left")
        ax = axes[1, column]
        ax.fill_betweenx(pp / 100, -total, total, color="0.88")
        ax.fill_betweenx(pp / 100, -ss, ss, color="0.70")
        for runs, color, width in ((product3, "C0", 0.9), (product, "C3", 1.2)):
            ax.plot(np.interp(np.log(pp), np.log(runs[name]["p"]), runs[name]["T"], left=np.nan, right=np.nan) - TT, pp / 100,
                    color=color, linewidth=width)
        ax.axvline(0.0, color="k", linewidth=0.5)
        ax.set_xlim(-20, 20)
        ax.set_xlabel("delivered minus observed (K)")
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_23 Step 1: the product of voyager_fit_4 at the four Voyager latitudes (planetographic, planetocentric in "
                 "parentheses). Above, absolute; below, delivered minus observed.", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step23_1_profiles.png", dpi=110)
    plt.close(fig)

    # The fitted wind at the cloud level against latitude, with its posterior sd, the bins, and the comparison data.
    rising = np.argsort(p_w)
    at_level = lambda wind, name, p: CubicSpline(np.log(p_w[rising]), wind[name].values[:, rising], axis=1)(np.log(p))
    nominal = float(cloud["nominal_Pa"])
    u_cloud, sd_cloud = at_level(wind4, "u_total_ms", nominal), at_level(wind4, "u_total_uncertainty_ms", nominal)
    u_cloud3 = at_level(wind3, "u_total_ms", nominal)
    smith = np.genfromtxt(SMITH, delimiter=",", names=True)
    ing = np.genfromtxt(INGERSOLL, delimiter=",", names=True)
    fig, axes = plt.subplots(2, 2, figsize=(16, 11))
    for ax, (title, xlim, ylim) in zip(axes.ravel(), (("the whole curve", (-90, 90), (-80, 520)), ("the ring shadow", (-16, 4), (200, 520)),
                                                      ("the northern end", (72, 90), (-80, 160)), ("the southern end", (-90, -62), (-100, 160)))):
        ax.fill_between(lat_g, u_cloud - sd_cloud, u_cloud + sd_cloud, color="C3", alpha=0.25, linewidth=0)
        ax.plot(lat_g, u_cloud, color="C3", linewidth=1.4, label=f"voyager_fit_4 at {nominal / 100:.0f} mbar, with its posterior sd")
        ax.plot(lat_g, kept["reference_final_ms"], color="C1", linewidth=0.8, label=f"its reference wind, at {float(wind4['reference_level_pressure_Pa']) / 100:.0f} mbar")
        ax.plot(lat_g, u_cloud3, color="0.3", linewidth=0.9, linestyle="--", label=f"voyager_fit_3 at {nominal / 100:.0f} mbar (the reference wind held)")
        ax.errorbar(graphic(rows_c), cloud["u_ms"], yerr=cloud["sigma_ms"], fmt=".", color="k", markersize=3, elinewidth=0.6,
                    label=f"the cloud bins with u_rms ({rows_c.size} rows)")
        ax.plot(smith["latitude_planetographic_deg"], smith["u_ms"], "x", color="C0", markersize=4, label="Smith et al. (1982) points, comparison only")
        ax.plot(ing["latitude_planetographic_deg"], ing["u_ms"], color="C2", linewidth=0.8, alpha=0.8, label="Ingersoll and Pollard (1982) curve, comparison only")
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_title(title)
        ax.set_xlabel("planetographic latitude (deg)")
        ax.set_ylabel("zonal wind (m/s)")
        ax.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=7, loc="upper left")
    fig.suptitle("SPEC_23 Step 1: the fitted wind at the cloud level against latitude, with its posterior sd and the cloud bins", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step23_1_reference_wind.png", dpi=150)
    plt.close(fig)

    # The section: labeled temperature contours over the zonal wind shaded; then its differences from voyager_fit_3's.
    plot_grid = np.geomspace(1.25e5, 21.0, 160)
    T, u = on_isobars(section, plot_grid), on_isobars(section, plot_grid, "u_ms")
    T3, u3 = on_isobars(section3, plot_grid), on_isobars(section3, plot_grid, "u_ms")
    fig, axes = plt.subplots(1, 3, figsize=(27, 9), sharey=True)
    norm = matplotlib.colors.TwoSlopeNorm(vmin=-25, vcenter=0, vmax=550)
    cs = axes[0].contourf(lat_s, plot_grid / 100, u.T, levels=np.concatenate([np.arange(-25, 0, 5), np.arange(0, 551, 25)]),
                          cmap="RdBu_r", norm=norm, extend="both")
    ct = axes[0].contour(lat_s, plot_grid / 100, T.T, levels=np.arange(60, 181, 5), colors="k", linewidths=0.6)
    axes[0].clabel(ct, levels=np.arange(60, 181, 10), fmt="%d K", fontsize=7, inline_spacing=2)
    fig.colorbar(cs, ax=axes[0], label="zonal wind (m/s); blue and red on separate scales", shrink=0.8,
                 ticks=[-25, -20, -15, -10, -5, 0, 100, 200, 300, 400, 500])
    axes[0].set_title("the product of voyager_fit_4: temperature in contours every 5 K over the zonal wind", fontsize=10)
    for ax, D, label, title in ((axes[1], T - T3, "temperature, voyager_fit_4's product minus voyager_fit_3's (K)",
                                 "temperature: its difference from the product of voyager_fit_3"),
                                (axes[2], u - u3, "zonal wind, voyager_fit_4 minus voyager_fit_3 (m/s)",
                                 "zonal wind: its difference from voyager_fit_3")):
        limit = max(float(np.ceil(np.nanmax(np.abs(D)) * 10) / 10), 0.1)
        cd = ax.contourf(lat_s, plot_grid / 100, D.T, levels=np.linspace(-limit, limit, 25), cmap="RdBu_r")
        fig.colorbar(cd, ax=ax, label=label, shrink=0.8)
        ax.set_title(title, fontsize=10)
    for ax in axes:
        for value in latitude.values():
            ax.axvline(value, color="k", linewidth=0.7, linestyle="--")
        ax.axvline(base.PIONEER_DEG, color="k", linewidth=0.7, linestyle=":")
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1250, 0.21)
    fig.suptitle("SPEC_23 Step 1: the product's section. Vertical lines: the four Voyager profiles (dashed), Pioneer 11 (dotted). "
                 f"Planetocentric latitude; the profiles are at {', '.join(PROFILES[n][1].split(',')[0] for n in names)}.", fontsize=11)
    fig.savefig(FIG / "step23_1_section.png", dpi=110)
    plt.close(fig)

    # The wind's posterior sd as a section, beside voyager_fit_3's.
    fig, axes = plt.subplots(1, 2, figsize=(20, 8), sharey=True)
    levels = [0, 2, 5, 10, 15, 20, 30, 40, 50, 60, 80, 100, 150, 200]
    for ax, wind, title in ((axes[0], wind3, "voyager_fit_3: the shear's part alone, the reference wind held"),
                            (axes[1], wind4, "voyager_fit_4: the whole wind, the reference wind with it")):
        cm = ax.contourf(lat_g, p_w[own] / 100, wind["u_total_uncertainty_ms"].values[:, own].T, levels=levels,
                         norm=matplotlib.colors.BoundaryNorm(levels, 256), cmap="viridis", extend="max")
        ax.contour(lat_g, p_w[own] / 100, wind["u_total_uncertainty_ms"].values[:, own].T, levels=[10, 20, 50, 100], colors="w", linewidths=0.5)
        fig.colorbar(cm, ax=ax, label="posterior sd of the zonal wind (m/s)", shrink=0.85)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("planetographic latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1300, 0.2)
    fig.suptitle("SPEC_23 Step 1: the posterior standard deviation of the wind as a section", fontsize=11)
    fig.savefig(FIG / "step23_1_wind_sd.png", dpi=110)
    plt.close(fig)

    # Stability: the margin on the wind grid's layers, both products, and between delivered levels for the new one.
    labels = section["pressure_label_Pa"].values
    labels3 = section3["pressure_label_Pa"].values
    fig, axes = plt.subplots(1, 3, figsize=(24, 8), sharey=True)
    for ax, values, lab, title in ((axes[0], section3["stability_margin_wind_layer"].values, labels3, "voyager_fit_3's product, on the wind grid's layers"),
                                   (axes[1], layer_margin, labels, "voyager_fit_4's product, on the wind grid's layers"),
                                   (axes[2], level_margin, labels, "voyager_fit_4's product, between delivered levels")):
        order = np.argsort(lab)
        v = values[:, order]
        cm = ax.pcolormesh(section3["latitude_planetocentric_deg"].values if values.shape[0] != lat_s.size else lat_s, lab[order] / 100, v.T,
                           cmap="viridis", vmin=-0.02, vmax=0.12, shading="nearest")
        bad = np.isfinite(v) & (v < 0.0)
        xs, ys = np.meshgrid(lat_s, lab[order] / 100, indexing="ij")
        ax.plot(xs[bad], ys[bad], "r.", ms=3)
        fig.colorbar(cm, ax=ax, label="kappa - d ln T / d ln p, normal hydrogen", shrink=0.8)
        ax.set_title(f"{title}\n{int(bad.sum())} levels in superadiabatic layers (red), smallest margin {np.nanmin(v):+.4f}", fontsize=10)
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1300, 0.2)
    fig.suptitle("SPEC_23 Step 1: the stability margin of the product's section against the dry adiabat for normal hydrogen, the whole "
                 "column to 0.2 mbar; the color scale ends at 0.12", fontsize=11)
    fig.savefig(FIG / "step23_1_stability.png", dpi=110)
    plt.close(fig)

    # The posterior sd of the wind at three levels against latitude.
    fig, ax = plt.subplots(figsize=(13, 6))
    for level_Pa, color in ((1.0e5, "C3"), (1.0e4, "C0"), (1.0e3, "C2")):
        k = int(np.argmin(np.abs(np.log(p_w / level_Pa))))
        ax.plot(lat_g, sd[:, k], color=color, linewidth=1.3, label=f"voyager_fit_4 at {p_w[k] / 100:.0f} mbar")
        ax.plot(lat_g, wind3["u_total_uncertainty_ms"].values[:, k], color=color, linewidth=0.8, linestyle="--",
                label=f"voyager_fit_3 at {p_w[k] / 100:.0f} mbar (the reference wind held)")
    ax.plot(graphic(rows_c), np.zeros(rows_c.size), "|", color="k", markersize=6, label="the cloud bins' latitudes")
    ax.set_xlabel("planetographic latitude (deg)")
    ax.set_ylabel("posterior sd of the zonal wind (m/s)")
    ax.set_xlim(-90, 90)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=2)
    ax.set_title("SPEC_23 Step 1: the posterior sd of the wind at 1 bar, 100 mbar and 10 mbar")
    fig.tight_layout()
    fig.savefig(FIG / "step23_1_wind_sd_levels.png", dpi=130)
    plt.close(fig)
    record(7, "figures, absolute first: step23_1_profiles.png, step23_1_reference_wind.png, step23_1_section.png, step23_1_wind_sd.png, "
              "step23_1_wind_sd_levels.png, step23_1_stability.png, step23_1_synthetic.png", None, "written to reports/figures/")

    say()
    bounded = [(n, p) for n, p in base.results if p is not None]
    say(f"{sum(1 for _, p in bounded if p)} of {len(bounded)} bounded checks pass" + (
        "" if all(p for _, p in bounded) else "; failed: " + ", ".join(str(n) for n, p in bounded if not p)))
    (HERE / "acceptance.log").write_bytes(("\n".join(base.LINES) + "\n").encode("utf-8"))
    (HERE / "summary.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
