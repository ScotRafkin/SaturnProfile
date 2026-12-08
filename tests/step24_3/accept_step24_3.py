"""SPEC_24 Step 3 acceptance (v0.14 section 9 Step 3, sections 11j to 11l): the fit `cassini_fit_1` and its product.
Run from the repository root after `synthetic.py`, `fit_step24_3.py` (the fit and the variants of
`build_variants.py`) and `build_step24_3.py` (the product, and each variant's section):

    python tests/step24_3/accept_step24_3.py

It builds nothing. It reads each fit's kept memory (`reports/step24_3/<fit>.pkl`), its wind and level files, the
product's runs and section, `voyager_fit_4`'s product as it is on disk and the synthetic test's log, and writes
`reports/step24_3/acceptance.log`, `summary.json` and the figures `reports/figures/step24_3_*.png`. Acceptance 1
(`voyager_fit_4` under the new code) is `fit4_linearization.py`'s, made at the commit. The composition correction
of section 11c and the infrared's absolute temperatures of section 11h are `infrared_absolute.py`'s.

A variant that has not been run is reported as absent and its check is left open, not passed.
"""

from __future__ import annotations

import json
import pickle
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_2"))
import accept_step22_2 as base  # noqa: E402

from casspian.lib import heat_capacity as hc  # noqa: E402
from casspian.lib import io as cio  # noqa: E402
from casspian.tools.estimation.gradient import read_levels  # noqa: E402
from casspian.tools.estimation.radio import Representativeness  # noqa: E402

HERE = Path("reports/step24_3")
FIG = Path("reports/figures")
NAME = "cassini_fit_1"
FIT = Path("fits") / NAME
CONTROL = FIT / f"{NAME}.toml"
OLD = Path("fits/voyager_fit_4")
STARTS_SD, SWAP_K = 0.2, 1.0
NEWLINE = chr(10)
#: Each radio profile: its tag in a run's name and its label (planetographic, planetocentric in parentheses).
PROFILES = {"Rev 123E": ("123e", "1.9 N (1.5 N), Rev 123 egress, 26 Dec 2009"),
            "Rev 125I": ("125i", "1.9 S (1.5 S), Rev 125 ingress, 27 Jan 2010"),
            "Rev 125E": ("125e", "2.7 N (2.1 N), Rev 125 egress, 27 Jan 2010")}
#: The fits compared with `cassini_fit_1`: its name, what it is.
VARIANTS = {"cassini_start_voyager": "the start at voyager_fit_4's wind", "cassini_ref_125i": "Rev 125I the reference",
            "cassini_ref_125e": "Rev 125E the reference", "cassini_window": "the rows dated from 27 April 2010 only"}
LEVELS_PA = (1.0e5, 1.0e4, 1.0e3, 1.0e2)
say, record, row, at_standard, run_profile, means_on, on_isobars = (base.say, base.record, base.row, base.at_standard,
                                                                    base.run_profile, base.means_on, base.on_isobars)
summary = base.summary


class Fit:
    """What a fit left: its kept memory, its wind and level files, and its delivered layer means at the profiles."""

    def __init__(self, name, directory):
        self.name, self.directory = name, Path(directory)
        self.kept = pickle.load(open(HERE / f"{name}.pkl", "rb"))
        self.wind = xr.open_dataset(self.directory / f"{name}_wind.nc").load()
        with xr.open_dataset(self.directory / f"{name}_level.nc") as handle:
            self.level = handle.load()
        k = self.kept
        self.nodes = np.sort(np.asarray(k["nodes_Pa"], dtype="float64"))
        self.centers = np.sqrt(self.nodes[:-1] * self.nodes[1:])
        where = np.searchsorted(self.nodes, self.level["pressure_top_Pa"].values * (1 - 1e-9))
        on_layers = lambda values: _placed(self.centers.size, where, values)
        self.offset = on_layers(self.level["level_offset_K"].values)
        self.offset_sd = on_layers(self.level["level_offset_sd_K"].values)
        #: Delivered layer means: the reference's own with the offset, each target's final run with the offset.
        self.delivered = {k["reference"]: on_layers(self.level["reference_temperature_K"].values) + self.offset}
        for target in k["targets"]:
            self.delivered[target] = k["final_layer_means"][target] + self.offset
        section = Path("sections") / (f"{name}_product" if name == NAME else f"step24_3_{name}") / \
            (f"{name}_product_section.nc" if name == NAME else f"step24_3_{name}_section.nc")
        self.section = None
        if section.exists():
            with xr.open_dataset(section) as handle:
                self.section = handle.load()


def _placed(size, where, values):
    out = np.full(size, np.nan)
    out[where] = values
    return out


def compare(main, other, both):
    """`other` against `main`: the wind everywhere against `main`'s posterior sd, the delivered temperature at the
    profiles on layer means to 1 mbar against the level offset's posterior sd, and the two sections on isobars.
    Returns the lines and the numbers."""
    p_w = main.wind["pressure_Pa"].values
    lat_c = main.wind["latitude_planetocentric_deg"].values
    own = (p_w >= 20.0) & (p_w <= 1.3e5)
    du = (other.wind["u_total_ms"].values - main.wind["u_total_ms"].values)[:, own]
    sd = main.wind["u_total_uncertainty_ms"].values[:, own]
    z = np.abs(du) / sd
    i, j = np.unravel_index(int(np.nanargmax(z)), z.shape)
    a, b = np.unravel_index(int(np.nanargmax(np.abs(du))), du.shape)
    out = {"wind_largest_over_sd": float(z[i, j]), "wind_largest_ms": float(np.abs(du[a, b])),
           "wind_rms_ms": float(np.sqrt(np.nanmean(du ** 2)))}
    lines = [f"the wind, 0.2 mbar to 1.3 bar, {lat_c.size} latitudes: largest |difference| over the posterior sd {z[i, j]:.3f} "
             f"({du[i, j]:+.2f} m/s against {sd[i, j]:.1f}) at {both(lat_c[i])}, {p_w[own][j] / 100:.1f} mbar; largest |difference| "
             f"{du[a, b]:+.2f} m/s at {both(lat_c[a])}, {p_w[own][b] / 100:.1f} mbar (sd {sd[a, b]:.1f}); RMS "
             f"{np.sqrt(np.nanmean(du ** 2)):.2f} m/s; the share over {STARTS_SD} sd {100 * np.mean(z > STARTS_SD):.2f}%"]
    for level_Pa in LEVELS_PA:
        k = int(np.argmin(np.abs(np.log(p_w / level_Pa))))
        d, s = other.wind["u_total_ms"].values[:, k] - main.wind["u_total_ms"].values[:, k], main.wind["u_total_uncertainty_ms"].values[:, k]
        m = int(np.nanargmax(np.abs(d) / s))
        lines.append(f"    at {p_w[k] / 100:.0f} mbar: largest over sd {np.abs(d[m]) / s[m]:.3f} ({d[m]:+.2f} m/s against {s[m]:.1f}) at "
                     f"{both(lat_c[m])}; largest {np.nanmax(np.abs(d)):.2f} m/s; RMS {np.sqrt(np.nanmean(d ** 2)):.2f} m/s")
    worst_z, worst_K = 0.0, 0.0
    for name in PROFILES:
        d = other.delivered[name] - main.delivered[name]
        band = np.isfinite(d) & (main.centers >= 100.0)
        if not band.any():
            lines.append(f"    {name}: no layer common to both")
            continue
        zz = np.abs(d[band]) / main.offset_sd[band]
        k = int(np.argmax(np.abs(d[band])))
        worst_z, worst_K = max(worst_z, float(np.nanmax(zz))), max(worst_K, float(np.max(np.abs(d[band]))))
        lines.append(f"    delivered T at {name}, {int(band.sum())} layer means to 1 mbar: largest |difference| {np.max(np.abs(d[band])):.3f} K "
                     f"at {main.centers[band][k] / 100:.1f} mbar; over the level offset's posterior sd largest {np.nanmax(zz):.3f}; at 730, "
                     "290, 110, 30, 10, 1, 0.3 mbar " + row(at_standard(main.centers[np.isfinite(d)], d[np.isfinite(d)]), "{:+8.3f}"))
    out.update({"temperature_largest_over_sd": worst_z, "temperature_largest_K": worst_K})
    if main.section is not None and other.section is not None:
        grid = np.geomspace(1.25e5, 1.0e2, 120)
        d = on_isobars(other.section, grid) - on_isobars(main.section, grid)
        lat_s = main.section["latitude_planetocentric_deg"].values
        i, j = np.unravel_index(int(np.nanargmax(np.abs(d))), d.shape)
        out["section_largest_K"] = float(np.nanmax(np.abs(d)))
        lines.append(f"    the two sections on isobars to 1 mbar, {lat_s.size} latitudes: largest |difference| {np.nanmax(np.abs(d)):.3f} K at "
                     f"{both(lat_s[i])}, {grid[j] / 100:.0f} mbar; RMS {np.sqrt(np.nanmean(d ** 2)):.3f} K")
    else:
        lines.append("    no section of this fit: the temperature is compared at the three profiles only")
    return lines, out


def dates_of(path) -> list:
    """The `date` column of a dataset's table, as text, in the rows' order."""
    rows = [line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
    column = rows[0].split(",").index("date")
    return [line.split(",")[column] for line in rows[1:]]


def layer_value(p, T, center_Pa, thickness):
    """The uniform mean of `T` in `ln p` over the layer of `thickness` centered on `center_Pa`."""
    order = np.argsort(p)
    x = np.log(center_Pa) + thickness * np.linspace(-0.5, 0.5, 201)
    return float(np.mean(np.interp(x, np.log(p[order]), T[order], left=np.nan, right=np.nan)))


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    fit = Fit(NAME, FIT)
    kept = fit.kept
    with open(CONTROL, "rb") as handle:
        control = tomllib.load(handle)
    rep_t = control["representativeness"]
    rep = Representativeness(float(rep_t["sigma_K"]), float(rep_t["sigma_reference_Pa"]), float(rep_t["sigma_exponent"]),
                             float(rep_t["sigma_cap_K"]), float(rep_t["correlation_ln_p"]), rep_t["correlation_form"])
    r = control["radio"]
    latitude = {e["name"]: float(e["latitude_planetocentric_deg"]) for e in (r["reference"], *r["target"])}
    names, targets, reference_name = list(latitude), kept["targets"], kept["reference"]
    run = control["base"]["run"]
    composition = cio.read(Path("forward") / run / "inputs" / f"{run}_composition.nc", "composition").load() \
        if (Path("forward") / run / "inputs" / f"{run}_composition.nc").exists() \
        else cio.read(Path("data_static/composition/model_composition.nc"), "composition").load()
    tolerance = float(control["stability"]["tolerance"])
    nodes, centers = fit.nodes, fit.centers
    edges = np.log(nodes)
    points = int(fit.level.attrs["points_per_layer"])
    lat_c, lat_g = kept["latitude_planetocentric_deg"], kept["latitude_planetographic_deg"]
    graphic = lambda c: np.interp(c, lat_c, lat_g)
    both = lambda c: f"{graphic(c):+.1f} ({c:+.1f})"
    (cloud_name, cloud), = kept["winds"].items()
    rows_c = cloud["latitude_planetocentric_deg"]
    p_w = fit.wind["pressure_Pa"].values
    observed = {name: kept["last_reduced"][name] for name in names}
    first = {name: kept["first_reduced"][name] for name in names}

    say("SPEC_24 Step 3 acceptance: the fit cassini_fit_1 and its product")
    say(f"the fit: passes, first fit {kept['passes'][0]}, second fit {kept['passes'][1]}, {kept['seconds'] / 3600:.2f} h; the wind made "
        f"{fit.wind.attrs['created_at']}; systematic parts {fit.wind.attrs['iris_systematic_per_rad']}; {points} points per layer; the "
        f"reading {kept['reading']}; the state {kept['n_shear']} shear coefficients and {kept['n_ref']} of the reference wind; "
        f"{rows_c.size} wind rows ({cloud_name}) at {cloud['nominal_Pa'] / 100:.0f} mbar, range {cloud['range_Pa'][0] / 100:.0f} to "
        f"{cloud['range_Pa'][1] / 100:.0f} mbar; the start {kept['start']}")
    say("the stability outcome at every linearization of the passes:")
    for n, o in enumerate(kept["outcomes"]):
        say(f"    {n:2d}: over {o['over']:4d} at {o['latitudes_over']:2d} latitudes; least stable {o['largest_excess']:+.5f} at "
            f"{o['at_latitude_deg']:.1f} deg, {o['at_pressure_Pa'][0] / 100:.0f} to {o['at_pressure_Pa'][1] / 100:.0f} mbar; followed "
            f"{o['watched']:4d}, farthest past {o['overshoot']:.5f}; outcome {'holds' if o['ok'] else 'does not hold'}")
    say("the largest change in delivered T at each pass, K: first fit " + "; ".join(
        f"{max(c.values()):.3f}" for c in kept["first_changes_K"]) + "; second fit " + "; ".join(
        f"{max(c.values()):.3f}" for c in kept["changes_K"]))
    say()

    # ---- 2. the synthetic test (section 11l) ------------------------------------------------------------------
    text = (HERE / "synthetic.log").read_text(encoding="utf-8").splitlines()
    verdict = [line for line in text if line.startswith("acceptance 2, part (a)")]
    part_a = [line.strip() for line in text if "[PASS]" in line or "[FAIL]" in line]
    record(2, "synthetic, before real data (section 11l): coverage over many truths drawn from the prior about one linearization, "
              "pooled over truths, overall and in each gap of section 0a; the real winds through the full model reported",
           bool(verdict) and verdict[-1].endswith("PASS"), NEWLINE.join(part_a) + NEWLINE + "the whole of it, with part (b): "
           "reports/step24_3/synthetic.log")

    # ---- 3. convergence and the tabulation --------------------------------------------------------------------
    tab = kept["tabulation"]
    own = [t for t in tab["tests"] if not t["where"].startswith("the product's reference")]
    of_product = [t for t in tab["tests"] if t["where"].startswith("the product's reference")]
    last, last_product = own[-1], of_product[-1]
    ok = (last["points"] == tab["points"] and max(last["estimate_K"].values()) <= tab["tolerance_K"]
          and last_product["points"] == points == tab["product_points"]
          and max(last_product["estimate_K"].values()) <= tab["tolerance_K"])
    record(3, "the fit converges under the existing stopping rule, with n found by the tabulation rule", ok,
           f"converged: first fit {kept['passes'][0]} passes, second fit {kept['passes'][1]}; the last change in delivered T "
           f"{max(kept['changes_K'][-1].values()):.3f} K against {control['solve']['tolerance_K']} K" + NEWLINE
           + f"each tabulated profile with the n it finds (section 11n): the fit's anchor, the reference as it is, "
             f"{tab['points']} points per layer; the product's reference, smoothed, {points}, the level file's own" + NEWLINE
           + "the product's reference, every test: " + "; ".join(
               f"{t['where'].split(', ', 1)[1]}, {t['points']} against {t['points'] // 2}: {max(t['estimate_K'].values()):.3f} K"
               for t in of_product) + NEWLINE
           + "the fit's anchors made: "
           + ", ".join(f"{n} per layer {v} levels" for n, v in sorted(kept["tabulation"]["anchor_levels"].items())) + NEWLINE
           + f"the last test, {last['where']}, {last['points']} against {last['points'] // 2}: "
           + ", ".join(f"{k} {v:.4f} K" for k, v in last["estimate_K"].items()) + f"; tolerance {kept['tabulation']['tolerance_K']} K" + NEWLINE
           + "the reference wind, largest change anywhere pass by pass, m/s: first fit "
           + ", ".join(f"{np.max(np.abs(b - a)):.2f}" for a, b in zip(kept["reference_first_fit_ms"][:-1], kept["reference_first_fit_ms"][1:]))
           + "; second fit " + ", ".join(f"{np.max(np.abs(b - a)):.2f}" for a, b in
                                         zip(kept["reference_second_fit_ms"][:-1], kept["reference_second_fit_ms"][1:])))
    summary["tabulation"] = {"points": points, "tests": kept["tabulation"]["tests"], "passes": kept["passes"]}

    # ---- 4. stability -----------------------------------------------------------------------------------------
    product = {name: run_profile(f"{NAME}_product_{PROFILES[name][0]}") for name in names}
    section = fit.section
    lat_s = section["latitude_planetocentric_deg"].values
    layer_margin, level_margin = section["stability_margin_wind_layer"].values, section["stability_margin"].values
    over_layers = int(section.attrs["superadiabatic_wind_layers"])
    least = min(float(section.attrs["stability_margin_wind_layer_minimum"]),
                *(product[n]["stability_margin_wind_layer_minimum"] for n in names))
    runs_over = {n: int(product[n]["superadiabatic_wind_layers"]) for n in names}
    negative = np.isfinite(level_margin) & (level_margin < 0.0)
    reference_least = float(np.nanmin(kept["reference_margin"]))
    lines = [f"the product's section, {lat_s.size} latitudes, on the layers of the wind grid: {over_layers} of "
             f"{int(np.isfinite(layer_margin).sum())} superadiabatic; the least stable margin "
             f"{float(section.attrs['stability_margin_wind_layer_minimum']):+.5f} at "
             f"{float(section.attrs['stability_margin_wind_layer_minimum_latitude_planetocentric_deg']):.1f} deg, "
             f"{float(section.attrs['stability_margin_wind_layer_minimum_pressure_label_Pa']) / 100:.0f} mbar",
             "the product's three runs, on the layers of the wind grid: " + "; ".join(
                 f"{n} {runs_over[n]} superadiabatic, smallest margin {product[n]['stability_margin_wind_layer_minimum']:+.5f} at "
                 f"{product[n]['stability_margin_wind_layer_minimum_pressure_Pa'] / 100:.0f} mbar" for n in names),
             f"the least stable layer of the delivered field: margin {least:+.5f}; tolerance {tolerance}; the reference's own least "
             f"stable layer as the fit holds it, margin {reference_least:+.5f}",
             f"the fit's own test of the product: over {kept['product']['over']}, least stable excess {kept['product']['largest_excess']:+.5f}"]
    record("4a", "no layer of the wind grid over the normal adiabat in the product's section or runs, read with the spline",
           over_layers == 0 and not any(runs_over.values()) and least >= 0.0, NEWLINE.join(lines))
    pairs = np.argwhere(negative)
    labels = np.asarray(section["pressure_label_Pa"].values, dtype="float64") if "pressure_label_Pa" in section else None
    where = "none"
    if labels is not None and labels.ndim == 2:
        labels = labels[0]
    if pairs.size:
        axis = [n for n, d in enumerate(section["stability_margin"].dims) if d != "latitude"][0]
        rows = np.unique(pairs[:, axis])
        where = (f"{int(negative.sum())} pairs at {np.unique(pairs[:, 1 - axis]).size} latitudes, level pairs {rows.min()} to {rows.max()}"
                 + ("" if labels is None else f", labels {labels[rows.min()] / 100:.1f} to {labels[min(rows.max() + 1, labels.size - 1)] / 100:.1f} mbar")
                 + f", the farthest over by {-float(np.nanmin(level_margin)):.4f}")
    record("4b", f"no layer of the wind grid more than {tolerance} over the adiabat (section 11m's reading)",
           least >= -tolerance,
           f"the least stable layer's margin {least:+.5f} against -{tolerance}. The reference itself stands {reference_least:+.5f} "
           f"from the adiabat in its least stable layer." + NEWLINE
           + f"between delivered levels, reported: level pairs over the adiabat: {where}")
    summary["stability"] = {"section_superadiabatic_wind_layers": over_layers, "least_stable_margin": least,
                            "reference_least_margin": reference_least, "runs_over": runs_over,
                            "between_levels_over": int(negative.sum())}

    # ---- 5. closure -------------------------------------------------------------------------------------------
    lines, worst = [], 0.0
    summary["closure"] = {}
    for name in names:
        d = means_on(product[name]["p"], product[name]["T"], edges) - fit.delivered[name]
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        if name in targets:
            worst = max(worst, float(np.max(np.abs(d[band]))))
        summary["closure"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "largest_K": float(np.max(np.abs(d[good])))}
        lines.append(f"{PROFILES[name][1]}{' (the reference, reported)' if name == reference_name else ''}: {int(good.sum())} layers; the "
                     f"product's run minus the fit's prediction, largest {np.max(np.abs(d[band])):.3f} K to 1 mbar, "
                     f"{np.max(np.abs(d[good])):.3f} K over all; at 730, 290, 110, 30, 10, 1, 0.3 mbar "
                     + row(at_standard(centers[good], d[good]), "{:+8.3f}"))
    bound = float(control["tabulation"]["truncation_tolerance_K"])
    record(5, f"closure at the two targets, on layer means to 1 mbar, the fit and the product on one reading, within the "
              f"tabulation tolerance {bound} K (section 11n)", worst <= bound, NEWLINE.join(lines))

    # ---- 6, 7 and the within-window check: the variants -------------------------------------------------------
    variants, compared = {}, {}
    for name in VARIANTS:
        if (HERE / f"{name}.pkl").exists() and (HERE / name / f"{name}_wind.nc").exists():
            variants[name] = Fit(name, HERE / name)
            compared[name] = compare(fit, variants[name], both)
    summary["variants"] = {name: out for name, (_, out) in compared.items()}
    absent = lambda name: f"{name} ({VARIANTS[name]}) has not been run: reports/step24_3/{name}.pkl is absent"

    name = "cassini_start_voyager"
    if name in compared:
        lines, out = compared[name]
        v = variants[name].kept
        log = [line for line in (HERE / f"{NAME}.out").read_text(encoding="utf-8", errors="replace").splitlines()
               if line.startswith("pass 1 solve, the cost's parts before -> after: prior")]
        at_start = log[0].split("prior ")[1].split(" ->")[0] if log else "not found"
        head = [f"cassini_fit_1 starts at the prior mean: its start is the base run's wind, which is the prior's mean (the prior's part of "
                f"the cost at its start, from the fit's log: {at_start})",
                f"{name}: passes first fit {v['passes'][0]}, second fit {v['passes'][1]}, {v['seconds'] / 3600:.2f} h; its start's reference "
                f"wind differs from the prior mean by at most {np.max(np.abs(v['reference_start_ms'] - kept['reference_start_ms'])):.0f} m/s"]
        record(6, f"two starts, the prior mean and voyager_fit_4's wind: the delivered temperature and wind agree within {STARTS_SD} "
                  "posterior sd everywhere (the temperature against the level offset's posterior sd)",
               out["wind_largest_over_sd"] <= STARTS_SD and out["temperature_largest_over_sd"] <= STARTS_SD, NEWLINE.join(head + lines))
    else:
        record(6, "two starts", None, absent(name))
    lines, passed = [], True
    for name in ("cassini_ref_125i", "cassini_ref_125e"):
        if name not in compared:
            lines.append(absent(name))
            passed = None
            continue
        v = variants[name]
        lines.append(f"{name}, {VARIANTS[name]}: passes first fit {v.kept['passes'][0]}, second fit {v.kept['passes'][1]}, "
                     f"{v.kept['seconds'] / 3600:.2f} h; misfit over expected " + ", ".join(
                         f"{k} {x['ratio']:.2f}" for k, x in v.kept["consistency_final"].items()))
        lines += compared[name][0]
        if passed is not None:
            passed = passed and max(compared[name][1]["temperature_largest_K"], compared[name][1].get("section_largest_K", 0.0)) <= SWAP_K
    record(7, f"the reference swap: each of the other two profiles as reference; the delivered change against about {SWAP_K:.0f} K", passed,
           NEWLINE.join(lines))

    # ---- 8. reported ------------------------------------------------------------------------------------------
    ratios = kept["consistency_final"]
    lines = ["each group's misfit over expected at the final state: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in ratios.items()),
             "    misfit and expected value by group: " + ", ".join(f"{k} {v['misfit']:.2f} of {v['expected']:.2f} ({v['count']} rows)"
                                                                   for k, v in ratios.items()),
             "    before the systematic parts: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in kept["before"].items())]
    resid = kept["observed_y"][kept["observed_groups"] == cloud_name] - kept["observed_h"][kept["observed_groups"] == cloud_name]
    lines.append(f"    the cloud rows at the final state: observed minus the model's wind, RMS {np.sqrt(np.mean(resid ** 2)):.2f} m/s, largest "
                 f"{np.max(np.abs(resid)):.1f} m/s at {both(rows_c[np.argmax(np.abs(resid))])}; over the rows' error RMS "
                 f"{np.sqrt(np.mean((resid / cloud['sigma_ms']) ** 2)):.2f}, largest {np.max(np.abs(resid / cloud['sigma_ms'])):.2f}")
    down = kept["weights"] < 1.0
    lines.append(f"    Huber's rule on the last linearization: {int(down.sum())} of {down.size} rows downweighted, the smallest weight "
                 f"{kept['weights'].min():.3f}")
    summary["misfit"] = {k: v["ratio"] for k, v in ratios.items()}

    name = "cassini_window"
    lines.append("the within-window check (section 11 item 1): every temperature row dated before 27 April 2010 removed, the radio kept:")
    if name in compared:
        v = variants[name]
        lines.append(f"    passes first fit {v.kept['passes'][0]}, second fit {v.kept['passes'][1]}, {v.kept['seconds'] / 3600:.2f} h; rows by "
                     "group " + ", ".join(f"{k} {x['count']}" for k, x in v.kept["consistency_final"].items()))
        lines += ["    " + line for line in compared[name][0]]
    else:
        lines.append("    " + absent(name))

    # Sinclair's equatorial 2.1 mbar, 2009 against 2010.
    table = cio.read_csv("data_static/temperatures/sinclair2014_fig8.csv")
    eq = (table["pressure_mbar"] == 2.1) & (table["latitude_planetographic_deg"] == 0.0)
    dates = [d for d, e in zip(dates_of("data_static/temperatures/sinclair2014_fig8.csv"), eq) if e]
    T_eq, s_eq = table["temperature_K"][eq], table["temperature_uncertainty_K"][eq]
    if len(dates) == 2:
        lines.append(f"Sinclair's equatorial 2.1 mbar inside the window: {dates[0]} {T_eq[0]:.2f} +- {s_eq[0]:.2f} K, {dates[1]} {T_eq[1]:.2f} +- "
                     f"{s_eq[1]:.2f} K; the later minus the earlier {T_eq[1] - T_eq[0]:+.2f} +- {np.hypot(s_eq[0], s_eq[1]):.2f} K "
                     f"({(T_eq[1] - T_eq[0]) / np.hypot(s_eq[0], s_eq[1]):+.1f} of its error); his Table 2 gives 2009 minus 1980 7.1 +- 1.2 K "
                     "and 2010 minus 1980 5.9 +- 0.7 K, a difference of -1.2 K")
        summary["sinclair_equator_2p1"] = {"dates": dates, "T_K": [float(x) for x in T_eq], "sigma_K": [float(x) for x in s_eq]}

    # The posterior sd of the wind.
    sd = fit.wind["u_total_uncertainty_ms"].values
    near = np.min(np.abs(lat_c[:, None] - rows_c[None, :]), axis=1)
    bands = (("south of 60 S", lat_c < -60), ("60 S to 20 S", (lat_c >= -60) & (lat_c < -20)), ("20 S to 5 S", (lat_c >= -20) & (lat_c < -5)),
             ("within 5 deg of the equator", np.abs(lat_c) <= 5), ("5 N to 15 N", (lat_c > 5) & (lat_c < 15)),
             ("at the cloud rows, 15 to 70 N", near <= 0.5), ("north of 70 N", (lat_c > 70) & (lat_c < 90)))
    lines.append("the posterior sd of the wind, m/s (median, largest) by planetocentric latitude band:")
    summary["wind_sd"] = {}
    for level_Pa in (1.0e5, 1.0e4, 1.0e3):
        k = int(np.argmin(np.abs(np.log(p_w / level_Pa))))
        lines.append(f"    {p_w[k] / 100:.0f} mbar: " + "; ".join(f"{label} {np.median(sd[band, k]):.1f}, {sd[band, k].max():.1f}" for label, band in bands))
        for label, band in bands:
            summary["wind_sd"][f"{level_Pa / 100:.0f} mbar, {label}"] = [float(np.median(sd[band, k])), float(sd[band, k].max())]
    ref_sd = kept["reference_sd_ms"]
    lines.append(f"    the reference wind's posterior sd at the cloud rows: median {np.median(ref_sd[near <= 0.5]):.1f} m/s, largest "
                 f"{ref_sd[near <= 0.5].max():.1f}; the prior's sd there {np.median(kept['reference_prior_sd_ms'][near <= 0.5]):.0f}; at the "
                 f"equator {ref_sd[np.argmin(np.abs(lat_c))]:.0f} against the prior's {kept['reference_prior_sd_ms'][np.argmin(np.abs(lat_c))]:.0f}")
    lines.append("    the fitted reference wind against the start (the prior mean), m/s: " + "; ".join(
        f"{label} largest {np.max(np.abs((kept['reference_final_ms'] - kept['reference_start_ms'])[band])):.1f}" for label, band in bands))

    # The limb rows' residuals beside Guerlet's waves.
    lat_wc = fit.wind["latitude_planetocentric_deg"].values
    lat_wg = fit.wind["latitude_planetographic_deg"].values
    number = lambda t: {float(k): v for k, v in t.items()}
    levels = []
    for g in control["gradient"]:
        with open(g["properties"], "rb") as handle:
            properties = tomllib.load(handle)
        levels += read_levels(cio.read_csv(g["data"]), Path(g["data"]).stem, number(g["levels_Pa"]), lat_wc, lat_wg, g["sample_deg"],
                              g["gap_deg"], number(properties.get("layer_thickness_ln_p", {})),
                              (g["systematic"]["latitude_correlation_deg"], g["systematic"]["form"]),
                              number(properties.get("level_range_Pa", {})))
    lines.append("the temperature rows' residuals at the final state as temperature, K per degree of planetocentric latitude (observed "
                 "minus the model's gradient, times the row's temperature); and across the dataset's own row spacing, K:")
    summary["row_residuals"] = {}
    spacing = {Path(g["data"]).stem: float(g["sample_deg"]) for g in control["gradient"]}
    for level in levels:
        rows = kept["observed_groups"] == level.name
        d = (kept["observed_y"][rows] - kept["observed_h"][rows]) * level.temperature_K * np.pi / 180.0
        step = spacing[level.name.split(" ")[0]]
        summary["row_residuals"][level.name] = {"rms_K_per_deg": float(np.sqrt(np.mean(d ** 2))), "rms_across_spacing_K": float(np.sqrt(np.mean(d ** 2)) * step)}
        lines.append(f"    {level.name} ({int(rows.sum())} rows, {step:g} deg apart): RMS {np.sqrt(np.mean(d ** 2)):.3f} K/deg, largest "
                     f"{d[np.argmax(np.abs(d))]:+.3f} at {both(lat_wc[level.indices][np.argmax(np.abs(d))])}; across the spacing RMS "
                     f"{np.sqrt(np.mean(d ** 2)) * step:.2f} K, largest {np.max(np.abs(d)) * step:.2f} K")
    lines.append("    beside them: Guerlet et al. (2018) give waves of 2.5 K peak to peak at 0.5 hPa at 15 N and 15 S (0.9 K rms), 1.5 to 3 K "
                 "in the window's other rows of their Table 2. The limb rows are at 10 and 1 hPa (section 11a item J); none stands at 0.5 hPa")

    # Between delivered levels.
    lines.append(f"the margin between delivered levels: the section, {int(negative.sum())} of {int(np.isfinite(level_margin).sum())} level "
                 f"pairs over the adiabat at {int(negative.any(axis=1).sum())} latitudes, the smallest margin {np.nanmin(level_margin):+.5f}; the "
                 "three runs: " + "; ".join(f"{n} {int(product[n]['superadiabatic_layers'])} over, smallest margin "
                                           f"{product[n]['stability_margin_minimum']:+.5f}" for n in names))

    # The reduced profiles, first pass to last (section 11j item 2).
    lines.append("the profiles as the fit reduced them, the last reduction (under the fitted wind) minus the first (under the base run's "
                 "wind), on their own levels and as layer means, K:")
    summary["reduced_change"] = {}
    for name in names:
        (p0, T0, _), (p1, T1, _) = first[name], observed[name]
        d = np.interp(np.log(p0), np.log(p1[np.argsort(p1)]), T1[np.argsort(p1)]) - T0
        m = means_on(p1[np.argsort(p1)], T1[np.argsort(p1)], edges) - means_on(p0[np.argsort(p0)], T0[np.argsort(p0)], edges)
        good = np.isfinite(m)
        k = int(np.argmax(np.abs(d)))
        summary["reduced_change"][name] = {"largest_K": float(np.max(np.abs(d))), "largest_layer_mean_K": float(np.nanmax(np.abs(m)))}
        lines.append(f"    {name}: largest {d[k]:+.4f} K at {p0[k] / 100:.2f} mbar; layer means largest {np.nanmax(np.abs(m)):.4f} K at "
                     f"{centers[good][np.argmax(np.abs(m[good]))] / 100:.1f} mbar; at 730, 290, 110, 30, 10, 1, 0.3 mbar "
                     + row(at_standard(centers[good], m[good]), "{:+8.4f}") + f"; the wind at its latitude at the reference level "
                     f"{np.interp(latitude[name], lat_c, kept['reference_start_ms']):.1f} to {np.interp(latitude[name], lat_c, kept['reference_final_ms']):.1f} m/s")
    lines.append("    its effect on the delivered field: the reference's change is carried to every latitude as it stands, layer by layer "
                 "(the product is the reference with the offset, transferred); the targets' changes move their rows' observed values by "
                 "the same amounts, against row errors of 0.3 K and more")

    # The product's own truncation and identity.
    half = {name: run_profile(f"step24_3_half_{PROFILES[name][0]}") for name in targets}
    lines.append(f"the product's truncation, {points} against {max(points // 2, 1)} point(s) per layer, layer means: " + ", ".join(
        f"{n} {np.nanmax(np.abs(means_on(product[n]['p'], product[n]['T'], edges) - means_on(half[n]['p'], half[n]['T'], edges))):.4f} K"
        for n in targets))
    lines.append("the pressure identity of the product's runs, largest |p produced / p label - 1|: "
                 + ", ".join(f"{n} {product[n]['identity']:.1e}" for n in names))
    lines.append("delivered minus observed at the profiles' own levels (the last reduction), RMS to 1 mbar, K: " + "; ".join(
        f"{n} {np.sqrt(np.nanmean((np.interp(np.log(observed[n][0]), np.log(product[n]['p']), product[n]['T'], left=np.nan, right=np.nan) - observed[n][1])[observed[n][0] >= 100.0] ** 2)):.2f}"
        for n in names))
    good = np.isfinite(fit.offset)
    lines.append(f"the level offset Lambda at 730, 290, 110, 30, 10, 1, 0.3 mbar, K: " + row(at_standard(centers[good], fit.offset[good]))
                 + "; its posterior sd " + row(at_standard(centers[good], fit.offset_sd[good])))

    # ---- Cassini minus Voyager ---------------------------------------------------------------------------------
    wind4 = xr.open_dataset(OLD / "voyager_fit_4_wind.nc").load()
    with xr.open_dataset("sections/voyager_fit_4_product/voyager_fit_4_product_section.nc") as handle:
        section4 = handle.load()
    with xr.open_dataset(OLD / "voyager_fit_4_level.nc") as handle:
        level4 = handle.load()
    p4 = wind4["pressure_Pa"].values
    common = np.array([p for p in p_w if np.min(np.abs(np.log(p4 / p))) < 1e-6 and 20.0 <= p <= 1.3e5])
    take = lambda wind, name: np.stack([wind[name].values[:, int(np.argmin(np.abs(np.log(wind["pressure_Pa"].values / p))))] for p in common], axis=1)
    du_cv = take(fit.wind, "u_total_ms") - take(wind4, "u_total_ms")
    sd_cv = np.hypot(take(fit.wind, "u_total_uncertainty_ms"), take(wind4, "u_total_uncertainty_ms"))
    lines.append(f"Cassini minus Voyager (cassini_fit_1 minus voyager_fit_4), an upper bound on interannual variance: it also holds what "
                 f"is left of the bias between missions. The wind at {common.size} common pressures, 0.2 mbar to 1.3 bar; the two posterior "
                 "sds combined in quadrature; m/s (median |difference|, largest, RMS; RMS over the combined sd):")
    summary["cassini_minus_voyager"] = {"wind": {}, "temperature": {}}
    for level_Pa in LEVELS_PA:
        k = int(np.argmin(np.abs(np.log(common / level_Pa))))
        parts = []
        for label, band in bands:
            d, s = du_cv[band, k], sd_cv[band, k]
            parts.append(f"{label} {np.median(np.abs(d)):.0f}, {d[np.argmax(np.abs(d))]:+.0f}, {np.sqrt(np.mean(d ** 2)):.0f}; {np.sqrt(np.mean((d / s) ** 2)):.2f}")
            summary["cassini_minus_voyager"]["wind"][f"{common[k] / 100:.0f} mbar, {label}"] = [float(np.sqrt(np.mean(d ** 2))), float(np.sqrt(np.mean((d / s) ** 2)))]
        lines.append(f"    {common[k] / 100:.0f} mbar: " + " | ".join(parts))
    grid = np.geomspace(1.25e5, 1.0e2, 120)
    lat_4 = section4["latitude_planetocentric_deg"].values
    same = lat_s.size == lat_4.size and float(np.max(np.abs(lat_s - lat_4))) < 1e-9
    T_c, T_v = on_isobars(section, grid), on_isobars(section4, grid)
    if not same:
        T_v = np.stack([np.interp(lat_s, lat_4, T_v[:, j]) for j in range(grid.size)], axis=1)
    dT_cv = T_c - T_v
    mid = lambda lev: np.sqrt(lev["pressure_top_Pa"].values * lev["pressure_bottom_Pa"].values)
    sd_of = lambda lev: np.interp(np.log(grid), np.log(np.sort(mid(lev))), lev["level_offset_sd_K"].values[np.argsort(mid(lev))])
    sd_on_grid = np.hypot(sd_of(fit.level), sd_of(level4))
    lines.append("    the temperature, the two products' sections on isobars to 1 mbar, K; the sd is the two level offsets' posterior sds "
                 "combined, which leaves out the wind's part away from each reference (largest, RMS; RMS over that sd):")
    for label, band in (("south of 60 S", lat_s < -60), ("60 S to 20 S", (lat_s >= -60) & (lat_s < -20)), ("within 20 deg of the equator", np.abs(lat_s) <= 20),
                        ("20 N to 60 N", (lat_s > 20) & (lat_s <= 60)), ("north of 60 N", lat_s > 60)):
        for name_p, rows_p in (("1.25 bar to 100 mbar", grid >= 1.0e4), ("100 to 1 mbar", grid < 1.0e4)):
            d = dT_cv[np.ix_(band, rows_p)]
            i, j = np.unravel_index(int(np.nanargmax(np.abs(d))), d.shape)
            z = d / sd_on_grid[rows_p][None, :]
            summary["cassini_minus_voyager"]["temperature"][f"{label}, {name_p}"] = [float(np.nanmax(np.abs(d))), float(np.sqrt(np.nanmean(d ** 2)))]
            lines.append(f"    {label}, {name_p}: largest {d[i, j]:+.1f} at {both(lat_s[band][i])}, {grid[rows_p][j] / 100:.0f} mbar; RMS "
                         f"{np.sqrt(np.nanmean(d ** 2)):.1f}; over the sd RMS {np.sqrt(np.nanmean(z ** 2)):.1f}")

    # The equatorial 2.1 mbar difference against Sinclair's Table 2.
    with open("data_static/temperatures/sinclair2014_fig8.toml", "rb") as handle:
        width = float(number(tomllib.load(handle)["layer_thickness_ln_p"])[2.1])
    i_c, i_v = int(np.argmin(np.abs(lat_s))), int(np.argmin(np.abs(lat_4)))
    eq_c = layer_value(section["pressure_Pa"].values[i_c], section["temperature_K"].values[i_c], 210.0, width)
    eq_v = layer_value(section4["pressure_Pa"].values[i_v], section4["temperature_K"].values[i_v], 210.0, width)
    at_c = layer_value(section["pressure_Pa"].values[i_c], section["temperature_K"].values[i_c], 210.0, 1e-6)
    at_v = layer_value(section4["pressure_Pa"].values[i_v], section4["temperature_K"].values[i_v], 210.0, 1e-6)
    lines.append(f"the equatorial 2.1 mbar difference: the delivered temperature at the equator averaged over Sinclair's row width "
                 f"({width} in ln p), cassini_fit_1 {eq_c:.1f} K, voyager_fit_4 {eq_v:.1f} K, Cassini minus Voyager {eq_c - eq_v:+.1f} K (at the "
                 f"level itself {at_c:.1f} and {at_v:.1f}, {at_c - at_v:+.1f} K); Sinclair's Table 2: 2009 minus 1980 7.1 +- 1.2 K, 2010 minus "
                 "1980 5.9 +- 0.7 K")
    summary["equator_2p1"] = {"cassini_K": eq_c, "voyager_K": eq_v, "difference_K": eq_c - eq_v}

    # The Voyager 3.0 S inversion near 10 to 20 mbar.
    voyager = run_profile("voyager_fit_4_product_03s")
    band_p = np.geomspace(3000.0, 500.0, 60)

    def lapse(p, T):
        order = np.argsort(p)
        value = np.interp(np.log(band_p), np.log(p[order]), T[order], left=np.nan, right=np.nan)
        slope = np.gradient(value, np.log(band_p))
        return value, slope

    lines.append("the Voyager 3.0 S (2.4 S) inversion near 10 to 20 mbar: d T / d ln p between 30 and 5 mbar (negative where temperature "
                 "rises upward, positive where it falls upward, an inversion's lower side), its range, and T at 30, 20, 15, 10, 5 mbar:")
    summary["inversion"] = {}
    shown = np.array([3000.0, 2000.0, 1500.0, 1000.0, 500.0])
    for label, (p, T) in (("voyager_fit_4's product at 3.0 S (2.4 S)", (voyager["p"], voyager["T"])),
                          *((f"cassini_fit_1's product at {n}", (product[n]["p"], product[n]["T"])) for n in names),
                          *((f"{n} as reduced (observed)", (observed[n][0], observed[n][1])) for n in names)):
        value, slope = lapse(p, T)
        order = np.argsort(p)
        summary["inversion"][label] = {"slope_min": float(np.nanmin(slope)), "slope_max": float(np.nanmax(slope))}
        lines.append(f"    {label}: {np.nanmin(slope):+.1f} to {np.nanmax(slope):+.1f} K per unit ln p; "
                     f"{'falls upward somewhere in the band' if np.nanmax(slope) > 0 else 'rises upward throughout'}; T "
                     + row(np.interp(np.log(shown), np.log(p[order]), T[order], left=np.nan, right=np.nan), "{:8.1f}"))
    record(8, "reported, not bounded", None, NEWLINE.join(lines))

    # ---- 9. figures, absolute first ---------------------------------------------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(16, 13), sharey=True, gridspec_kw={"height_ratios": [3, 2]})
    for column, name in enumerate(names):
        pp, TT, ss = observed[name]
        total = np.hypot(ss, rep.sigma(pp))
        ax = axes[0, column]
        ax.fill_betweenx(pp / 100, TT - total, TT + total, color="0.88", label="with sigma_rep added")
        ax.fill_betweenx(pp / 100, TT - ss, TT + ss, color="0.70", label="the source's error")
        ax.plot(TT, pp / 100, "k-", linewidth=0.9, label="observed, reduced under the fit's assumptions")
        ax.plot(product[name]["T"], product[name]["p"] / 100, color="C3", linewidth=1.3, label="the product of cassini_fit_1")
        deepest = int(np.argmax(pp))
        for mode, style in (("normal", "--"), ("equilibrium", ":")):
            pa, ta = hc.adiabat(float(TT[deepest]), float(pp[deepest]), 1.0e4, composition, latitude[name], mode)
            ax.plot(ta, pa / 100.0, color="0.35", linestyle=style, linewidth=1.1, label=f"dry adiabat, {mode} H2")
        ax.set_title(PROFILES[name][1] + (" (the reference)" if name == reference_name else ""), fontsize=10)
        ax.set_xlabel("temperature (K)")
        ax.set_xlim(60, 190)
        if column == 0:
            ax.legend(fontsize=7, loc="lower left")
        ax = axes[1, column]
        ax.fill_betweenx(pp / 100, -total, total, color="0.88")
        ax.fill_betweenx(pp / 100, -ss, ss, color="0.70")
        ax.plot(np.interp(np.log(pp), np.log(product[name]["p"]), product[name]["T"], left=np.nan, right=np.nan) - TT, pp / 100,
                color="C3", linewidth=1.2)
        ax.axvline(0.0, color="k", linewidth=0.5)
        ax.set_xlim(-10, 10)
        ax.set_xlabel("delivered minus observed (K)")
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_24 Step 3: the product of cassini_fit_1 at the three Cassini radio latitudes (planetographic, planetocentric in "
                 "parentheses). Above, absolute; below, delivered minus observed.", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step24_3_profiles.png", dpi=110)
    plt.close(fig)

    # The section, and its posterior sd.
    plot_grid = np.geomspace(1.25e5, 21.0, 160)
    T, u = on_isobars(section, plot_grid), on_isobars(section, plot_grid, "u_ms")
    own = (p_w >= 20.0) & (p_w <= 1.3e5)
    fig, axes = plt.subplots(1, 2, figsize=(22, 9), sharey=True)
    norm = matplotlib.colors.TwoSlopeNorm(vmin=-50, vcenter=0, vmax=550)
    cs = axes[0].contourf(lat_s, plot_grid / 100, u.T, levels=np.concatenate([np.arange(-50, 0, 10), np.arange(0, 551, 25)]),
                          cmap="RdBu_r", norm=norm, extend="both")
    ct = axes[0].contour(lat_s, plot_grid / 100, T.T, levels=np.arange(60, 181, 5), colors="k", linewidths=0.6)
    axes[0].clabel(ct, levels=np.arange(60, 181, 10), fmt="%d K", fontsize=7, inline_spacing=2)
    fig.colorbar(cs, ax=axes[0], label="zonal wind (m/s); blue and red on separate scales", shrink=0.8)
    axes[0].set_title("the product of cassini_fit_1: temperature in contours every 5 K over the zonal wind", fontsize=10)
    sd_levels = [0, 2, 5, 10, 15, 20, 30, 40, 50, 60, 80, 100, 150, 200, 300]
    cm = axes[1].contourf(lat_c, p_w[own] / 100, sd[:, own].T, levels=sd_levels, norm=matplotlib.colors.BoundaryNorm(sd_levels, 256),
                          cmap="viridis", extend="max")
    axes[1].contour(lat_c, p_w[own] / 100, sd[:, own].T, levels=[10, 20, 50, 100], colors="w", linewidths=0.5)
    fig.colorbar(cm, ax=axes[1], label="posterior sd of the zonal wind (m/s)", shrink=0.8)
    axes[1].set_title("the posterior sd of the zonal wind", fontsize=10)
    for ax in axes:
        for value in latitude.values():
            ax.axvline(value, color="k", linewidth=0.6, linestyle="--")
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1250, 0.21)
    fig.suptitle("SPEC_24 Step 3: the product's section and the wind's posterior sd. Dashed: the three radio profiles, at "
                 + ", ".join(PROFILES[n][1].split(",")[0] for n in names) + ". Planetocentric latitude.", fontsize=11)
    fig.savefig(FIG / "step24_3_section.png", dpi=110)
    plt.close(fig)

    # The fitted wind at the reference level against latitude, absolute, with the cloud rows and voyager_fit_4's.
    fig, axes = plt.subplots(2, 1, figsize=(15, 11), sharex=True)
    k_ref = int(np.argmin(np.abs(np.log(p_w / float(fit.wind["reference_level_pressure_Pa"])))))
    ax = axes[0]
    ax.fill_between(lat_g, kept["reference_final_ms"] - ref_sd, kept["reference_final_ms"] + ref_sd, color="C3", alpha=0.25, linewidth=0)
    ax.plot(lat_g, kept["reference_final_ms"], color="C3", linewidth=1.4,
            label=f"cassini_fit_1, the reference wind at {p_w[k_ref] / 100:.0f} mbar, with its posterior sd")
    ax.plot(lat_g, kept["reference_start_ms"], color="0.3", linewidth=0.9, linestyle="--", label="its start and prior mean (the base run's wind)")
    ax.plot(wind4["latitude_planetographic_deg"].values, wind4["u_total_ms"].values[:, int(np.argmin(np.abs(np.log(p4 / p_w[k_ref]))))],
            color="C0", linewidth=0.9, label=f"voyager_fit_4 at {p_w[k_ref] / 100:.0f} mbar")
    ax.errorbar(graphic(rows_c), cloud["u_ms"], yerr=cloud["sigma_ms"], fmt=".", color="k", markersize=3, elinewidth=0.6,
                label=f"the cloud rows with their errors ({rows_c.size} rows, {cloud['nominal_Pa'] / 100:.0f} mbar)")
    ax.set_ylabel("zonal wind (m/s)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    ax = axes[1]
    for level_Pa, color in ((1.0e5, "C3"), (1.0e4, "C0"), (1.0e3, "C2")):
        k = int(np.argmin(np.abs(np.log(p_w / level_Pa))))
        ax.plot(lat_g, sd[:, k], color=color, linewidth=1.3, label=f"cassini_fit_1 at {p_w[k] / 100:.0f} mbar")
        k4 = int(np.argmin(np.abs(np.log(p4 / level_Pa))))
        ax.plot(wind4["latitude_planetographic_deg"].values, wind4["u_total_uncertainty_ms"].values[:, k4], color=color, linewidth=0.8,
                linestyle="--", label=f"voyager_fit_4 at {p4[k4] / 100:.0f} mbar")
    ax.plot(graphic(rows_c), np.zeros(rows_c.size), "|", color="k", markersize=6, label="the cloud rows' latitudes")
    for level in levels:
        ax.plot(lat_wg[level.indices], np.full(level.indices.size, -8.0 - 6.0 * levels.index(level)), ".", markersize=3,
                color="0.4")
    ax.set_ylabel("posterior sd of the zonal wind (m/s)")
    ax.set_xlabel("planetographic latitude (deg); gray dots below zero: the temperature rows' latitudes, one line per group")
    ax.set_xlim(-90, 90)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=3)
    fig.suptitle("SPEC_24 Step 3: the fitted wind at the reference level, and the posterior sd of the wind at 1 bar, 100 mbar and 10 mbar",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step24_3_reference_wind.png", dpi=130)
    plt.close(fig)

    # Cassini minus Voyager: absolute first, then the differences.
    T4, u4 = on_isobars(section4, plot_grid), on_isobars(section4, plot_grid, "u_ms")
    if not same:
        T4 = np.stack([np.interp(lat_s, lat_4, T4[:, j]) for j in range(plot_grid.size)], axis=1)
        u4 = np.stack([np.interp(lat_s, lat_4, u4[:, j]) for j in range(plot_grid.size)], axis=1)
    fig, axes = plt.subplots(2, 2, figsize=(22, 16), sharey=True, sharex=True)
    for ax, TT, uu, title in ((axes[0, 0], T4, u4, "voyager_fit_4's product (1980 to 1981)"), (axes[0, 1], T, u, "cassini_fit_1's product (2009 to 2010)")):
        cs = ax.contourf(lat_s, plot_grid / 100, uu.T, levels=np.concatenate([np.arange(-50, 0, 10), np.arange(0, 551, 25)]),
                         cmap="RdBu_r", norm=norm, extend="both")
        ct = ax.contour(lat_s, plot_grid / 100, TT.T, levels=np.arange(60, 181, 5), colors="k", linewidths=0.6)
        ax.clabel(ct, levels=np.arange(60, 181, 10), fmt="%d K", fontsize=7, inline_spacing=2)
        fig.colorbar(cs, ax=ax, label="zonal wind (m/s)", shrink=0.8)
        ax.set_title(title + ": temperature in contours every 5 K over the zonal wind", fontsize=10)
    for ax, D, label, title, limit in ((axes[1, 0], T - T4, "temperature, Cassini minus Voyager (K)", "temperature: Cassini minus Voyager", 20.0),
                                       (axes[1, 1], u - u4, "zonal wind, Cassini minus Voyager (m/s)", "zonal wind: Cassini minus Voyager", 200.0)):
        cd = ax.contourf(lat_s, plot_grid / 100, np.clip(D, -limit, limit).T, levels=np.linspace(-limit, limit, 41), cmap="RdBu_r", extend="both")
        fig.colorbar(cd, ax=ax, label=label, shrink=0.8)
        ax.set_title(title + f" (the scale ends at {limit:g}; largest {np.nanmax(np.abs(D)):.0f})", fontsize=10)
        ax.set_xlabel("planetocentric latitude (deg)")
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1250, 0.21)
    fig.suptitle("SPEC_24 Step 3: Cassini minus Voyager, the two products' sections. An upper bound on interannual variance: the "
                 "difference also holds what is left of the bias between missions.", fontsize=12)
    fig.savefig(FIG / "step24_3_cassini_minus_voyager.png", dpi=100)
    plt.close(fig)

    # The same against latitude at four levels, with the combined posterior sd.
    fig, axes = plt.subplots(2, 2, figsize=(18, 11), sharex=True)
    for ax, level_Pa in zip(axes.ravel(), LEVELS_PA):
        k = int(np.argmin(np.abs(np.log(common / level_Pa))))
        ax.fill_between(lat_g, -sd_cv[:, k], sd_cv[:, k], color="0.8", label="the two posterior sds combined")
        ax.plot(lat_g, du_cv[:, k], color="C3", linewidth=1.2, label="cassini_fit_1 minus voyager_fit_4")
        ax.set_title(f"{common[k] / 100:.0f} mbar", fontsize=10)
        ax.set_ylabel("zonal wind difference (m/s)")
        ax.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=8)
    for ax in axes[1]:
        ax.set_xlabel("planetographic latitude (deg)")
        ax.set_xlim(-90, 90)
    fig.suptitle("SPEC_24 Step 3: the wind, Cassini minus Voyager, at common pressures, beside the combined posterior sd", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step24_3_cassini_minus_voyager_wind.png", dpi=110)
    plt.close(fig)

    # The equatorial stratosphere: the 3.0 S inversion, and the 2.1 mbar level.
    fig, axes = plt.subplots(1, 2, figsize=(15, 9), sharey=True)
    ax = axes[0]
    ax.plot(voyager["T"], voyager["p"] / 100, color="C0", linewidth=1.4, label="voyager_fit_4's product at 3.0 S (2.4 S)")
    for name, color in zip(names, ("C3", "C1", "C2")):
        ax.plot(product[name]["T"], product[name]["p"] / 100, color=color, linewidth=1.3, label=f"cassini_fit_1's product at {PROFILES[name][1].split(',')[0]}")
        ax.plot(observed[name][1], observed[name][0] / 100, color=color, linewidth=0.6, linestyle=":", label=f"{name} as reduced")
    ax.axhspan(10.0, 20.0, color="0.9")
    ax.set_xlabel("temperature (K)")
    ax.set_ylabel("pressure (mbar)")
    ax.set_xlim(80, 160)
    ax.legend(fontsize=8)
    ax.set_title("absolute; shaded, 10 to 20 mbar", fontsize=10)
    ax = axes[1]
    grid_e = np.geomspace(1.0e4, 30.0, 200)
    v_on = np.interp(np.log(grid_e), np.log(voyager["p"]), voyager["T"], left=np.nan, right=np.nan)
    for name, color in zip(names, ("C3", "C1", "C2")):
        ax.plot(np.interp(np.log(grid_e), np.log(product[name]["p"]), product[name]["T"], left=np.nan, right=np.nan) - v_on, grid_e / 100,
                color=color, linewidth=1.3, label=f"{PROFILES[name][1].split(',')[0]} minus Voyager's 3.0 S (2.4 S)")
    ax.errorbar([7.1, 5.9], [2.1 * 0.93, 2.1 * 1.07], xerr=[1.2, 0.7], fmt="s", color="k", markersize=4,
                label="Sinclair et al. (2014) Table 2 at 2.1 mbar: 2009 minus 1980, 2010 minus 1980 (offset in pressure to be seen)")
    ax.plot([eq_c - eq_v], [2.1], "D", color="C4", markersize=7, label="the delivered equatorial difference over Sinclair's row width")
    ax.axvline(0.0, color="k", linewidth=0.5)
    ax.axhspan(10.0, 20.0, color="0.9")
    ax.set_xlabel("delivered temperature, Cassini minus Voyager (K)")
    ax.legend(fontsize=8)
    ax.set_title("the difference", fontsize=10)
    axes[0].set_yscale("log")
    axes[0].set_ylim(100.0, 0.3)
    fig.suptitle("SPEC_24 Step 3: the equatorial stratosphere, the Cassini profiles beside Voyager 1 egress at 3.0 S (2.4 S)", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step24_3_equator.png", dpi=120)
    plt.close(fig)
    record(9, "figures, absolute first: step24_3_profiles.png, step24_3_section.png, step24_3_reference_wind.png, "
              "step24_3_cassini_minus_voyager.png, step24_3_cassini_minus_voyager_wind.png, step24_3_equator.png, and the synthetic "
              "test's step24_3_synthetic_*.png", None, "written to reports/figures/")

    say()
    bounded = [(n, p) for n, p in base.results if p is not None]
    opened = [str(n) for n, p in base.results if p is None and n in (6, 7)]
    say(f"{sum(1 for _, p in bounded if p)} of {len(bounded)} bounded checks pass" + (
        "" if all(p for _, p in bounded) else "; failed: " + ", ".join(str(n) for n, p in bounded if not p))
        + ("" if not opened else "; left open, the fit not run: " + ", ".join(opened)))
    (HERE / "acceptance.log").write_bytes((NEWLINE.join(base.LINES) + NEWLINE).encode("utf-8"))
    (HERE / "summary.json").write_bytes((json.dumps(summary, indent=1, default=float) + NEWLINE).encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
