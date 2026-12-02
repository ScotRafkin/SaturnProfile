"""SPEC_22 Step 2 acceptance (v0.7 section 3b): the fit `voyager_fit_3` and its product. Run from the repository root
after `tests/step22_2/fit_step22_2.py` and `tests/step22_2/build_step22_2.py`:

    python tests/step22_2/accept_step22_2.py

It builds nothing. It reads the fit's kept memory (`reports/step22_2/fit.pkl`), the wind and level files, the
product's runs and section and the comparison runs, and writes `reports/step22_2/acceptance.log`, `summary.json`
and the figures `reports/figures/step22_2_*.png`.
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

from casspian.lib import heat_capacity as hc  # noqa: E402
from casspian.lib import io as cio  # noqa: E402
from casspian.tools.wind.estimation.radio import Profile, Representativeness, layer_mean, read_profile  # noqa: E402

HERE = Path("reports/step22_2")
FIG = Path("reports/figures")
FIT = Path("fits/voyager_fit_3")
CONTROL = FIT / "voyager_fit_3.toml"
STANDARD_MBAR = np.array([730.0, 290.0, 110.0, 30.0, 10.0, 1.0, 0.3])
#: Profile name, its tag in a run's name, and its label (planetographic, planetocentric in parentheses).
PROFILES = {"36.3 N": ("36n", "36.3 N (30.8 N), Voyager 2 ingress (Lindal)"),
            "31.2 S": ("31s", "31.2 S (26.1 S), Voyager 2 egress"),
            "74.2 S": ("74s", "74.2 S (71.1 S), Voyager 1 ingress"),
            "3.0 S": ("03s", "3.0 S (2.4 S), Voyager 1 egress")}
PIONEER_DEG = -9.5
CLOSURE_K, MATERIAL_K = 0.1, 1.0
#: What a later step that makes the product again sets before calling `main` (SPEC_22 Step 2c): the prefix of the
#: comparison runs' names, where the logs go, the figures' prefix and the step's name in their titles.
RUNS, OUT, FIGURES, LABEL = "step22_2", HERE, "step22_2", "Step 2"
#: Where set, each target's layer means of the fit's final runs at half its points per layer, for closure against
#: the fit's prediction at its limit (SPEC_22 v0.10); `None` is Step 2's closure, against the final runs as they are.
COARSE = None
#: What `main` leaves for such a step: the product's runs, its section, the wind grid's layers.
SHARED = {}
LINES, results, summary = [], [], {}


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def record(number, description, passed, detail):
    tag = "[    ]" if passed is None else ("[PASS]" if passed else "[FAIL]")
    say(f"{tag} {number}. {description}")
    for line in detail.splitlines():
        say("        " + line)
    results.append((number, passed))


def row(values, fmt="{:+8.2f}"):
    return "".join(fmt.format(v) for v in values)


def at_standard(p, values):
    order = np.argsort(p)
    return np.interp(np.log(STANDARD_MBAR * 100.0), np.log(p[order]), values[order], left=np.nan, right=np.nan)


def run_profile(run):
    """A run's delivered profile, increasing pressure, with what it reports of its stability."""
    with xr.open_datatree(Path("forward") / run / "output" / f"{run}_profile.nc") as tree:
        root = tree.to_dataset(inherit=False).load()
    p = np.asarray(root["pressure_Pa"].values, dtype="float64")
    order = np.argsort(p)
    out = {"p": p[order], "T": np.asarray(root["temperature_K"].values, dtype="float64")[order],
           "identity": float(np.nanmax(np.abs(root["pressure_identity_residual"].values))), "made": str(root.attrs.get("created_at"))}
    for key in ("stability_margin_minimum", "stability_margin_minimum_pressure_Pa", "superadiabatic_layers",
                "stability_margin_wind_layer_minimum", "stability_margin_wind_layer_minimum_pressure_Pa", "superadiabatic_wind_layers"):
        if key in root.attrs:
            out[key] = float(root.attrs[key])
    if "stability_margin" in root:
        out["margin"] = np.asarray(root["stability_margin"].values, dtype="float64")[order]
    return out


def means_on(p, T, edges):
    """Layer means of `T` in `ln p` on every layer of `edges`, NaN where a layer is not spanned."""
    W, covered = layer_mean(np.log(p), edges)
    out = W @ T
    out[~covered] = np.nan
    return out


def on_isobars(section, grid_Pa, name="temperature_K"):
    p, v = section["pressure_Pa"].values, section[name].values
    out = np.full((p.shape[0], grid_Pa.size), np.nan)
    for i in range(p.shape[0]):
        order = np.argsort(p[i])
        out[i] = np.interp(np.log(grid_Pa), np.log(p[i][order]), v[i][order], left=np.nan, right=np.nan)
    return out


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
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
    reference_name = r["reference"]["name"]
    names = list(entries)
    targets = [n for n in names if n != reference_name]
    base = control["base"]["run"]
    composition = cio.read(Path("forward") / base / "inputs" / f"{base}_composition.nc", "composition").load()
    tolerance = float(control["stability"]["tolerance"])
    nodes = np.sort(np.asarray(kept["nodes_Pa"], dtype="float64"))
    edges = np.log(nodes)
    centers = np.sqrt(nodes[:-1] * nodes[1:])

    with xr.open_dataset(FIT / "voyager_fit_3_level.nc") as handle:
        level = handle.load()
    with xr.open_dataset("fits/voyager_fit_2/voyager_fit_2_level.nc") as handle:
        level2 = handle.load()
    offset = np.full(centers.size, np.nan)
    offset[np.searchsorted(nodes, level["pressure_top_Pa"].values * (1 - 1e-9))] = level["level_offset_K"].values
    points = int(level.attrs["points_per_layer"])
    wind3 = xr.open_dataset(FIT / "voyager_fit_3_wind.nc").load()
    wind2 = xr.open_dataset("fits/voyager_fit_2/voyager_fit_2_wind.nc").load()

    say(f"SPEC_22 {LABEL} acceptance: the fit voyager_fit_3 and its product")
    say(f"the fit: passes, first fit {kept['passes'][0]}, second fit {kept['passes'][1]}; the wind made {wind3.attrs['created_at']}; "
        f"IRIS systematic parts {wind3.attrs['iris_systematic_per_rad']}; {points} points per layer")
    say()

    # ---- the passes ------------------------------------------------------------------------------------------
    say("the tabulation's tests, largest difference in layer mean T between n and n / 2 points per layer, K:")
    for test in kept["tabulation"]["tests"]:
        say(f"    {test['where']}: {test['points']} against {test['points'] // 2}: "
            + ", ".join(f"{k} {v:.3f}" for k, v in test["estimate_K"].items()))
    say("the stability outcome at every linearization of the passes (layers over the adiabat; the least stable layer's excess; "
        "of the layers that were over or would be without the rows, the farthest past the adiabat):")
    for n, o in enumerate(kept["outcomes"]):
        say(f"    {n:2d}: over {o['over']:4d} at {o['latitudes_over']:2d} latitudes; least stable {o['largest_excess']:+.5f} at "
            f"{o['at_latitude_deg']:.1f} deg, {o['at_pressure_Pa'][0] / 100:.0f} to {o['at_pressure_Pa'][1] / 100:.0f} mbar; followed "
            f"{o['watched']:4d}, farthest past {o['overshoot']:.5f}; outcome {'holds' if o['ok'] else 'does not hold'}")
    say()

    # ---- 1. Lindal's answer unchanged -----------------------------------------------------------------------
    before = dict(line.split()[::-1] for line in Path("reports/step22_1/lindal_md5_before.txt").read_text().splitlines())
    now = subprocess.run("md5sum occul_data/lindal/lindal_*.nc occul_data/lindal/lindal_*.toml occul_data/lindal/lindal_temperature_uncertainty.csv",
                         shell=True, capture_output=True, text=True).stdout
    after = dict(line.split()[::-1] for line in now.splitlines())
    changed = [k for k in before if after.get(k) != before[k]]
    status = subprocess.run(["git", "status", "--short", "occul_data"], capture_output=True, text=True).stdout.strip()
    again, was = run_profile(f"{RUNS}_lindal_check"), run_profile("lindal_voyager_fit_2")
    same = again["p"].size == was["p"].size and float(np.max(np.abs(again["T"] - was["T"]))) == 0.0 and \
        float(np.max(np.abs(again["p"] - was["p"]))) == 0.0
    unchanged = (HERE / "fit2_unchanged.log").read_text().strip().splitlines()[-1]
    record(1, "Lindal's registered files and answer unchanged", not changed and not status and same,
           f"{len(before)} registered Lindal files by md5, before SPEC_22 and now: {len(changed)} changed; git status of occul_data/: "
           f"{status or 'clean'}\nhis full-resolution single-anchor run of hypothesis 4 (lindal_voyager_fit_2, made {was['made']}) made "
           f"again by the forward model as it now is ({again['made']}): T and p equal, largest |dT| "
           f"{np.max(np.abs(again['T'] - was['T'])):.1e} K; it now reports its margin: between delivered levels "
           f"{again.get('stability_margin_minimum', float('nan')):+.4f}, on the wind grid's layers "
           f"{again.get('stability_margin_wind_layer_minimum', float('nan')):+.4f}\nvoyager_fit_2's linearization under the new code "
           f"(tests/step22_2/check_fit2_unchanged.py): {unchanged}")

    # ---- 2. the tabulation ----------------------------------------------------------------------------------
    last = kept["tabulation"]["tests"][-1]
    ok = last["points"] == points == kept["tabulation"]["points"] and max(last["estimate_K"].values()) <= kept["tabulation"]["tolerance_K"]
    record(2, f"n found by the rule, and the estimated truncation within {kept['tabulation']['tolerance_K']} K at every target at the "
              "final state", ok,
           f"found {points} points per layer, the level file's own; the fit's anchors made: "
           + ", ".join(f"{n} per layer {v} levels" for n, v in sorted(kept["tabulation"]["anchor_levels"].items()))
           + f"\nthe last test, {last['where']}, {last['points']} against {last['points'] // 2}: "
           + ", ".join(f"{k} {v:.3f} K" for k, v in last["estimate_K"].items()) + f"\nthe level file: {level.attrs['truncation_estimate_K']}")
    summary["tabulation"] = {"points": points, "tests": kept["tabulation"]["tests"]}

    # ---- 3. stability ---------------------------------------------------------------------------------------
    product = {name: run_profile(f"voyager_fit_3_product_{PROFILES[name][0]}") for name in names}
    with xr.open_dataset("sections/voyager_fit_3_product/voyager_fit_3_product_section.nc") as handle:
        section = handle.load()
    with xr.open_dataset(f"sections/{RUNS}_fit2/{RUNS}_fit2_section.nc") as handle:
        section2 = handle.load()
    lat_s = section["latitude_planetocentric_deg"].values
    layer_margin, level_margin = section["stability_margin_wind_layer"].values, section["stability_margin"].values
    over_layers = int(section.attrs["superadiabatic_wind_layers"])
    least = min(float(section.attrs["stability_margin_wind_layer_minimum"]),
                *(product[n]["stability_margin_wind_layer_minimum"] for n in names))
    runs_over = {n: int(product[n]["superadiabatic_wind_layers"]) for n in names}
    lines = [f"the product's section, {lat_s.size} latitudes, on the layers of the wind grid: {over_layers} superadiabatic; the least "
             f"stable margin {section.attrs['stability_margin_wind_layer_minimum']:+.5f} at "
             f"{section.attrs['stability_margin_wind_layer_minimum_latitude_planetocentric_deg']:.1f} deg, "
             f"{section.attrs['stability_margin_wind_layer_minimum_pressure_label_Pa'] / 100:.0f} mbar",
             "the product's four runs, on the layers of the wind grid: " + "; ".join(
                 f"{n} {runs_over[n]} superadiabatic, smallest margin {product[n]['stability_margin_wind_layer_minimum']:+.5f} at "
                 f"{product[n]['stability_margin_wind_layer_minimum_pressure_Pa'] / 100:.0f} mbar" for n in names),
             f"the least stable layer of the delivered field: margin {least:+.5f}; tolerance {tolerance}",
             f"the fit's own test of the product, the final wind with the level offset as written: over {kept['product']['over']}, least "
             f"stable excess {kept['product']['largest_excess']:+.5f}, the farthest past of the {kept['product']['watched']} layers "
             f"followed {kept['product']['overshoot']:.5f} (reported, not bounded)"]
    negative = np.isfinite(level_margin) & (level_margin < 0.0)
    lines.append(f"between delivered levels (reported, with its size): the section, {int(negative.sum())} of {int(np.isfinite(level_margin).sum())} "
                 f"level pairs over the adiabat at {int(negative.any(axis=1).sum())} latitudes, the largest excess "
                 f"{-np.nanmin(level_margin):+.5f}" + (
                     f" at {lat_s[np.unravel_index(np.nanargmin(level_margin), level_margin.shape)[0]]:.1f} deg, "
                     f"{section['pressure_label_Pa'].values[np.unravel_index(np.nanargmin(level_margin), level_margin.shape)[1]] / 100:.0f} mbar"))
    if negative.any():
        T_sec, p_sec = section["temperature_K"].values, section["pressure_Pa"].values
        i, j = np.nonzero(negative)
        size = -level_margin[i, j] * np.abs(np.log(p_sec[i, j + 1] / p_sec[i, j])) * T_sec[i, j]
        lines.append(f"    as temperature across the pair of levels: largest {size.max():.4f} K, median {np.median(size):.4f} K; "
                     f"between {section['pressure_label_Pa'].values[j].min() / 100:.0f} and {section['pressure_label_Pa'].values[j].max() / 100:.0f} mbar, "
                     f"{lat_s[i].min():.1f} to {lat_s[i].max():.1f} deg")
    lines.append("    the four runs, between delivered levels: " + "; ".join(
        f"{n} {int(product[n]['superadiabatic_layers'])} over, smallest margin {product[n]['stability_margin_minimum']:+.5f} at "
        f"{product[n]['stability_margin_minimum_pressure_Pa'] / 100:.0f} mbar" for n in names))
    m2 = section2["stability_margin_wind_layer"].values
    lines.append(f"for comparison, the product of voyager_fit_2 at the same tabulation: {int(section2.attrs['superadiabatic_wind_layers'])} "
                 f"superadiabatic layers of the wind grid, the least stable margin {np.nanmin(m2):+.5f}")
    record(3, f"no layer of the wind grid over the normal adiabat anywhere in the product's section or runs, and the least stable within "
              f"{tolerance} of it; any excess between delivered levels stated with its size",
           over_layers == 0 and not any(runs_over.values()) and 0.0 <= least <= tolerance, "\n".join(lines))
    summary["stability"] = {"section_superadiabatic_wind_layers": over_layers, "least_stable_margin": least,
                            "between_levels_over": int(negative.sum()), "between_levels_largest_excess": float(-np.nanmin(level_margin))}

    # ---- 4. closure -----------------------------------------------------------------------------------------
    lines, worst = [], 0.0
    summary["closure"] = {}
    for name in targets:
        final = kept["final_layer_means"][name]
        if COARSE is not None:
            # The fit's prediction taken to its limit: its final runs converge at first order (the linear reading).
            final = 2.0 * final - COARSE[name]
        predicted = final + offset
        mine = means_on(product[name]["p"], product[name]["T"], edges)
        d = mine - predicted
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        worst = max(worst, float(np.max(np.abs(d[band]))))
        summary["closure"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "largest_K": float(np.max(np.abs(d[good])))}
        lines.append(f"{PROFILES[name][1]}: {int(good.sum())} layers; the product's run minus the fit's prediction (its final run's layer "
                     f"mean plus the offset), largest {np.max(np.abs(d[band])):.3f} K to 1 mbar, {np.max(np.abs(d[good])):.3f} K over all; at "
                     "730, 290, 110, 30, 10, 1, 0.3 mbar " + row(at_standard(centers[good], d[good]), "{:+8.3f}"))
    record(4, f"closure at the three targets, on layer means to 1 mbar, bound {CLOSURE_K} K" + (
        "" if COARSE is None else "; the fit's prediction taken to its limit, twice its final run less its final run at half the "
                                  "points per layer (SPEC_22 v0.10 section 3b item 5)"), worst < CLOSURE_K, "\n".join(lines))

    # ---- 5. the reference swap ------------------------------------------------------------------------------
    swap = {name: run_profile(f"{RUNS}_swap_{PROFILES[name][0]}") for name in names}
    fit2 = {name: run_profile(f"{RUNS}_fit2_{PROFILES[name][0]}") for name in names}
    lines, worst = [], 0.0
    summary["swap"] = {}
    for name in names:
        d = means_on(swap[name]["p"], swap[name]["T"], edges) - means_on(product[name]["p"], product[name]["T"], edges)
        d2 = means_on(swap[name]["p"], swap[name]["T"], edges) - means_on(fit2[name]["p"], fit2[name]["T"], edges)
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        above = good & (centers < 100.0)
        worst = max(worst, float(np.max(np.abs(d[band]))))
        k = int(np.nanargmax(np.where(band, np.abs(d), np.nan)))
        summary["swap"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "rms_to_1mbar_K": float(np.sqrt(np.mean(d[band] ** 2))),
                                 "against_fit2_largest_to_1mbar_K": float(np.nanmax(np.abs(d2[band & np.isfinite(d2)])))}
        lines.append(f"{PROFILES[name][1]}: the 31.2 S-referenced product (voyager_fit_2_reference_31s, not refitted) minus the new product, "
                     f"layer means: largest {np.max(np.abs(d[band])):.2f} K at {centers[k] / 100:.1f} mbar, RMS {np.sqrt(np.mean(d[band] ** 2)):.2f} K "
                     f"to 1 mbar, layers over {MATERIAL_K:g} K {int(np.sum(np.abs(d[band]) > MATERIAL_K))} of {int(band.sum())}; above 1 mbar largest "
                     f"{(np.max(np.abs(d[above])) if above.any() else float('nan')):.2f} K; the same swap against voyager_fit_2's product at this "
                     f"tabulation, largest to 1 mbar {summary['swap'][name]['against_fit2_largest_to_1mbar_K']:.2f} K")
    record(5, f"the reference swap, not refitted, at the same {points} points per layer against the new product, on layer means to 1 mbar, "
              f"bound about {MATERIAL_K} K", worst < MATERIAL_K, "\n".join(lines))

    # ---- 6. reported ----------------------------------------------------------------------------------------
    lat_w, p_w = wind3["latitude_planetocentric_deg"].values, wind3["pressure_Pa"].values
    du = wind3["u_total_ms"].values - wind2["u_total_ms"].values
    lines = ["the wind, voyager_fit_3 minus voyager_fit_2, m/s:"]
    summary["wind_change"] = {}
    for label, (lo, hi) in {"500 mbar to 1.3 bar": (5.0e4, 1.3e5), "100 to 500 mbar": (1.0e4, 5.0e4), "10 to 100 mbar": (1.0e3, 1.0e4),
                            "1 to 10 mbar": (1.0e2, 1.0e3), "0.2 to 1 mbar": (2.0e1, 1.0e2)}.items():
        band = (p_w >= lo) & (p_w <= hi)
        part = du[:, band]
        i, j = np.unravel_index(int(np.argmax(np.abs(part))), part.shape)
        speed = float(np.max(np.abs(wind2["u_total_ms"].values[:, band])))
        summary["wind_change"][label] = {"largest": float(np.abs(part).max()), "rms": float(np.sqrt(np.mean(part ** 2)))}
        lines.append(f"    {label}: largest {np.abs(part).max():.1f} at {lat_w[i]:.1f} deg, {p_w[band][j] / 100:.2f} mbar; RMS "
                     f"{np.sqrt(np.mean(part ** 2)):.1f}; the wind itself there up to {speed:.0f}; the posterior sd of voyager_fit_3 at "
                     f"that point {wind3['u_total_uncertainty_ms'].values[:, band][i, j]:.1f}")
    lines.append("delivered temperature, the product of voyager_fit_3 minus the product of voyager_fit_2 at the same tabulation, layer means, K:")
    summary["temperature_change"] = {}
    for name in names:
        d = means_on(product[name]["p"], product[name]["T"], edges) - means_on(fit2[name]["p"], fit2[name]["T"], edges)
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        mid = good & (centers >= 500.0) & (centers <= 3000.0)
        k = int(np.nanargmax(np.where(band, np.abs(d), np.nan)))
        summary["temperature_change"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "at_mbar": float(centers[k] / 100),
                                               "largest_30_to_5_mbar_K": float(np.max(np.abs(d[mid])))}
        lines.append(f"    {PROFILES[name][1]}: largest {np.max(np.abs(d[band])):.2f} at {centers[k] / 100:.1f} mbar to 1 mbar (between 30 and 5 mbar "
                     f"{np.max(np.abs(d[mid])):.2f}); RMS {np.sqrt(np.mean(d[band] ** 2)):.2f}; above 1 mbar largest "
                     f"{(np.max(np.abs(d[good & (centers < 100.0)])) if (good & (centers < 100.0)).any() else float('nan')):.2f}; at 730, 290, 110, "
                     "30, 10, 1, 0.3 mbar " + row(at_standard(centers[good], d[good])))
    d_sec = on_isobars(section, np.geomspace(1.25e5, 1.0e2, 120)) - on_isobars(section2, np.geomspace(1.25e5, 1.0e2, 120))
    lines.append(f"    the two sections on isobars to 1 mbar, 71 latitudes: largest |difference| {np.nanmax(np.abs(d_sec)):.2f} K, RMS "
                 f"{np.sqrt(np.nanmean(d_sec ** 2)):.2f} K")
    lines.append("delivered minus observed at the profiles' own levels, RMS to 1 mbar, K (voyager_fit_3's product; voyager_fit_2's at the same tabulation):")
    summary["delivered_minus_observed"] = {}
    for name in names:
        pp, TT, _ = observed[name]
        inside = pp >= 100.0
        a = np.interp(np.log(pp), np.log(product[name]["p"]), product[name]["T"], left=np.nan, right=np.nan) - TT
        b = np.interp(np.log(pp), np.log(fit2[name]["p"]), fit2[name]["T"], left=np.nan, right=np.nan) - TT
        summary["delivered_minus_observed"][name] = {"fit3_rms_K": float(np.sqrt(np.nanmean(a[inside] ** 2))), "fit2_rms_K": float(np.sqrt(np.nanmean(b[inside] ** 2)))}
        lines.append(f"    {PROFILES[name][1]}: {np.sqrt(np.nanmean(a[inside] ** 2)):.2f}; {np.sqrt(np.nanmean(b[inside] ** 2)):.2f}; at 730, 290, 110, "
                     "30, 10, 1, 0.3 mbar " + row(at_standard(pp, a)) + "  ;" + row(at_standard(pp, b)))
    ratios = kept["consistency_final"]
    lines.append("each observation group's misfit over expected at the final state: voyager_fit_3 "
                 + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in ratios.items()))
    lines.append("    voyager_fit_2 (reports/step22_1/acceptance.log): "
                 + next(l for l in Path("reports/step22_1/acceptance.log").read_text().splitlines() if l.startswith("misfit over expected")).split(": ", 1)[1])
    lines.append("    voyager_fit_3's own misfit and expected value by group: "
                 + ", ".join(f"{k} {v['misfit']:.2f} of {v['expected']:.2f} ({v['count']} rows)" for k, v in ratios.items()))
    offset2 = np.full(centers.size, np.nan)
    offset2[np.searchsorted(nodes, level2["pressure_top_Pa"].values * (1 - 1e-9))] = level2["level_offset_K"].values
    d = offset - offset2
    good = np.isfinite(d)
    k = int(np.nanargmax(np.abs(d)))
    lines.append(f"the level offset against Step 1's (voyager_fit_2): largest change {np.nanmax(np.abs(d)):.2f} K at {centers[k] / 100:.1f} mbar, "
                 f"where its posterior sd is {level['level_offset_sd_K'].values[np.searchsorted(level['pressure_top_Pa'].values, nodes[k] * (1 - 1e-9))]:.2f} K; "
                 f"to 1 mbar {np.max(np.abs(d[good & (centers >= 100.0)])):.2f} K; below 100 mbar {np.max(np.abs(d[good & (centers >= 1.0e4)])):.2f} K")
    lines.append("    Lambda at 730, 290, 110, 30, 10, 1, 0.3 mbar: voyager_fit_3 " + row(at_standard(centers[good], offset[good]))
                 + "; voyager_fit_2 " + row(at_standard(centers[good], offset2[good])))
    down = kept["weights"] < 1.0
    lines.append(f"Huber's rule on the last linearization: {int(down.sum())} of {down.size} rows downweighted, the smallest weight {kept['weights'].min():.3f}")
    lines.append("the pressure identity of the product's runs, largest |p produced / p label - 1|: " + ", ".join(f"{n} {product[n]['identity']:.1e}" for n in names))
    record(6, "reported: the change from voyager_fit_2 in wind and in delivered temperature; each group's misfit; the level offset against Step 1's",
           None, "\n".join(lines))
    summary["level_offset_change_K"] = float(np.nanmax(np.abs(d)))
    summary["misfit"] = {k: v["ratio"] for k, v in ratios.items()}

    # ---- 7. figures, absolute first -------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 4, figsize=(20, 13), sharey=True, gridspec_kw={"height_ratios": [3, 2]})
    for column, name in enumerate(names):
        pp, TT, ss = observed[name]
        total = np.hypot(ss, rep.sigma(pp))
        ax = axes[0, column]
        ax.fill_betweenx(pp / 100, TT - total, TT + total, color="0.88", label="with sigma_rep added")
        ax.fill_betweenx(pp / 100, TT - ss, TT + ss, color="0.70", label="measurement error")
        ax.plot(TT, pp / 100, "k-", linewidth=0.9, label="observed")
        ax.plot(fit2[name]["T"], fit2[name]["p"] / 100, color="C0", linewidth=1.0, label="the product of voyager_fit_2 (same tabulation)")
        ax.plot(product[name]["T"], product[name]["p"] / 100, color="C3", linewidth=1.3, label="the product of voyager_fit_3")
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
        for runs, color, width in ((fit2, "C0", 0.9), (product, "C3", 1.2)):
            ax.plot(np.interp(np.log(pp), np.log(runs[name]["p"]), runs[name]["T"], left=np.nan, right=np.nan) - TT, pp / 100,
                    color=color, linewidth=width)
        ax.axvline(0.0, color="k", linewidth=0.5)
        ax.set_xlim(-20, 20)
        ax.set_xlabel("delivered minus observed (K)")
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1400.0, 0.2)
    fig.suptitle(f"SPEC_22 {LABEL}: the product of voyager_fit_3 at the four Voyager latitudes (planetographic, planetocentric in parentheses). "
                 "Above, absolute; below, delivered minus observed.", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / f"{FIGURES}_profiles.png", dpi=110)
    plt.close(fig)

    # The section: labeled temperature contours over the zonal wind shaded; then its difference from voyager_fit_2's.
    plot_grid = np.geomspace(1.25e5, 21.0, 160)
    T, u = on_isobars(section, plot_grid), on_isobars(section, plot_grid, "u_ms")
    T2, u2 = on_isobars(section2, plot_grid), on_isobars(section2, plot_grid, "u_ms")
    fig, axes = plt.subplots(1, 3, figsize=(27, 9), sharey=True)
    norm = matplotlib.colors.TwoSlopeNorm(vmin=-25, vcenter=0, vmax=550)
    cs = axes[0].contourf(lat_s, plot_grid / 100, u.T, levels=np.concatenate([np.arange(-25, 0, 5), np.arange(0, 551, 25)]),
                          cmap="RdBu_r", norm=norm, extend="both")
    ct = axes[0].contour(lat_s, plot_grid / 100, T.T, levels=np.arange(60, 181, 5), colors="k", linewidths=0.6)
    axes[0].clabel(ct, levels=np.arange(60, 181, 10), fmt="%d K", fontsize=7, inline_spacing=2)
    fig.colorbar(cs, ax=axes[0], label="zonal wind (m/s); blue and red on separate scales", shrink=0.8,
                 ticks=[-25, -20, -15, -10, -5, 0, 100, 200, 300, 400, 500])
    axes[0].set_title("the product of voyager_fit_3: temperature in contours every 5 K over the zonal wind", fontsize=10)
    D = T - T2
    limit = max(float(np.ceil(np.nanmax(np.abs(D)) * 2) / 2), 0.5)
    cd = axes[1].contourf(lat_s, plot_grid / 100, D.T, levels=np.linspace(-limit, limit, 25), cmap="RdBu_r")
    fig.colorbar(cd, ax=axes[1], label="temperature, voyager_fit_3's product minus voyager_fit_2's (K)", shrink=0.8)
    axes[1].set_title("temperature: its difference from the product of voyager_fit_2 at the same tabulation", fontsize=10)
    Du = u - u2
    limit = max(float(np.ceil(np.nanmax(np.abs(Du)))), 1.0)
    cw = axes[2].contourf(lat_s, plot_grid / 100, Du.T, levels=np.linspace(-limit, limit, 25), cmap="RdBu_r")
    fig.colorbar(cw, ax=axes[2], label="zonal wind, voyager_fit_3 minus voyager_fit_2 (m/s)", shrink=0.8)
    axes[2].set_title("zonal wind: its difference from voyager_fit_2", fontsize=10)
    for ax in axes:
        for value in latitude.values():
            ax.axvline(value, color="k", linewidth=0.7, linestyle="--")
        ax.axvline(PIONEER_DEG, color="k", linewidth=0.7, linestyle=":")
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1250, 0.21)
    fig.suptitle(f"SPEC_22 {LABEL}: the product's section. Vertical lines: the four Voyager profiles (dashed), Pioneer 11 (dotted).", fontsize=11)
    fig.savefig(FIG / f"{FIGURES}_section.png", dpi=110)
    plt.close(fig)

    # Stability: the margin on the wind grid's layers, both products, and between delivered levels for the new one.
    labels = section["pressure_label_Pa"].values
    order = np.argsort(labels)
    fig, axes = plt.subplots(1, 3, figsize=(24, 8), sharey=True)
    for ax, values, title in ((axes[0], section2["stability_margin_wind_layer"].values, "voyager_fit_2's product, on the wind grid's layers"),
                              (axes[1], layer_margin, "voyager_fit_3's product, on the wind grid's layers"),
                              (axes[2], level_margin, "voyager_fit_3's product, between delivered levels")):
        v = values[:, order]
        cm = ax.pcolormesh(lat_s, labels[order] / 100, v.T, cmap="viridis", vmin=-0.02, vmax=0.12, shading="nearest")
        bad = np.isfinite(v) & (v < 0.0)
        xs, ys = np.meshgrid(lat_s, labels[order] / 100, indexing="ij")
        ax.plot(xs[bad], ys[bad], "r.", ms=3)
        fig.colorbar(cm, ax=ax, label="kappa - d ln T / d ln p, normal hydrogen", shrink=0.8)
        ax.set_title(f"{title}\n{int(bad.sum())} levels in superadiabatic layers (red), smallest margin {np.nanmin(v):+.4f}", fontsize=10)
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1300, 0.2)
    fig.suptitle(f"SPEC_22 {LABEL}: the stability margin of the product's section against the dry adiabat for normal hydrogen, "
                 "the whole column to 0.2 mbar; the color scale ends at 0.12", fontsize=11)
    fig.savefig(FIG / f"{FIGURES}_stability.png", dpi=110)
    plt.close(fig)

    # The level offset, and the wind at the profile latitudes.
    fig, axes = plt.subplots(1, 5, figsize=(26, 8), sharey=True)
    ax = axes[0]
    c3 = np.sqrt(level["pressure_top_Pa"].values * level["pressure_bottom_Pa"].values) / 100
    c2 = np.sqrt(level2["pressure_top_Pa"].values * level2["pressure_bottom_Pa"].values) / 100
    ax.fill_betweenx(c3, level["level_offset_K"].values - level["level_offset_sd_K"].values,
                     level["level_offset_K"].values + level["level_offset_sd_K"].values, color="C3", alpha=0.25, label="posterior sd, voyager_fit_3")
    ax.plot(level2["level_offset_K"].values, c2, color="C0", linewidth=1.2, label="voyager_fit_2 (Step 1)")
    ax.plot(level["level_offset_K"].values, c3, color="C3", linewidth=1.6, label="voyager_fit_3")
    ax.axvline(0.0, color="k", linewidth=0.5)
    ax.set_xlabel("the level offset (K)")
    ax.set_ylabel("pressure (mbar)")
    ax.legend(fontsize=8)
    for ax, name in zip(axes[1:], names):
        i = int(np.argmin(np.abs(lat_w - latitude[name])))
        own = p_w >= 20.0
        ax.fill_betweenx(p_w[own] / 100, (wind3["u_total_ms"].values[i] - wind3["u_total_uncertainty_ms"].values[i])[own],
                         (wind3["u_total_ms"].values[i] + wind3["u_total_uncertainty_ms"].values[i])[own], color="C3", alpha=0.2)
        ax.plot(wind2["u_total_ms"].values[i][own], p_w[own] / 100, color="C0", linewidth=1.2, label="the fitted wind voyager_fit_2")
        ax.plot(wind3["u_total_ms"].values[i][own], p_w[own] / 100, color="C3", linewidth=1.5, label="the fitted wind voyager_fit_3, with its posterior sd")
        ax.set_title(f"{PROFILES[name][1]}\n(wind grid latitude {lat_w[i]:.1f} deg)", fontsize=9)
        ax.set_xlabel("zonal wind (m/s)")
        if name == names[0]:
            ax.legend(fontsize=7)
    axes[0].set_yscale("log")
    axes[0].set_ylim(1400.0, 0.2)
    fig.suptitle(f"SPEC_22 {LABEL}: the level offset at the reference, and the fitted wind at the four profile latitudes, absolute", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / f"{FIGURES}_offset_and_wind.png", dpi=110)
    plt.close(fig)
    record(7, f"figures, absolute first: {FIGURES}_profiles.png, {FIGURES}_section.png, {FIGURES}_stability.png, {FIGURES}_offset_and_wind.png",
           None, "written to reports/figures/")

    say()
    bounded = [(n, p) for n, p in results if p is not None]
    say(f"{sum(1 for _, p in bounded if p)} of {len(bounded)} bounded checks pass" + (
        "" if all(p for _, p in bounded) else "; failed: " + ", ".join(str(n) for n, p in bounded if not p)))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "acceptance.log").write_bytes(("\n".join(LINES) + "\n").encode("utf-8"))
    (OUT / "summary.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    SHARED.update(product=product, fit2=fit2, swap=swap, section=section, section2=section2, edges=edges, centers=centers,
                  names=names, targets=targets, points=points, kept=kept, tolerance=tolerance)
    return 0


if __name__ == "__main__":
    sys.exit(main())
