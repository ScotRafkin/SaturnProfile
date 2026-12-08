"""SPEC_22 Step 1 acceptance: the blended product of `voyager_fit_2`. Run from the repository root.

    python tests/step22_1/accept_step22_1.py            # one linearization at the final state, then everything
    python tests/step22_1/accept_step22_1.py --resume   # from reports/step22_1/final.pkl

Before it: `tests/step22_1/rebuild_h4_runs.py` (deliverable 1), `casspian-wind-fit` on both control files
(deliverables 2 and 5), `tests/step22_1/build_product.py` for both fits (deliverables 3 to 5), and `casspian-section`
on `sections/lindal_voyager_fit_2`. This script builds nothing but one linearization: the fit's final state is
recovered from its wind file, as in Step 0 (`tests/step22_0/linearize_h4.py`), and the level offset computed from it
is checked against the level file the fit wrote.

Writes `reports/step22_1/acceptance.log`, `summary.json` and the figures `reports/figures/step22_1_*.png`.
"""

from __future__ import annotations

import argparse
import json
import pickle
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_0"))
import linearize_h4 as step0  # noqa: E402
from casspian.lib import heat_capacity as hc  # noqa: E402
from casspian.lib.constants import MOLAR_GAS_CONSTANT  # noqa: E402
from casspian.tools.iris import iris_wind as lw  # noqa: E402
from casspian.tools.estimation.balance import balance_weight  # noqa: E402
from casspian.tools.estimation import driver, reference, solver  # noqa: E402
from casspian.tools.estimation.gradient import Systematic, wind_term  # noqa: E402
from casspian.tools.estimation.radio import correlation, layer_mean  # noqa: E402
from casspian.tools.estimation.stability import GROUP as STABILITY  # noqa: E402

HERE = Path("reports/step22_1")
FIG = Path("reports/figures")
CONTROL = Path("fits/voyager_fit_2/voyager_fit_2.toml")
WORK = Path("fits/voyager_fit_2/work_step22_1")
STANDARD_MBAR = np.array([730.0, 290.0, 110.0, 30.0, 10.0, 1.0, 0.3])
DECADES = {"1.3 bar to 100 mbar": (1.0e4, 1.3e5), "100 to 10 mbar": (1.0e3, 1.0e4), "10 to 1 mbar": (1.0e2, 1.0e3),
           "1 to 0.2 mbar": (2.0e1, 1.0e2)}
#: Profile name, its tag in a run's name, its anchor slug, and its label (planetographic, planetocentric in parentheses).
PROFILES = {"36.3 N": ("36n", "lindal", "36.3 N (30.8 N), Voyager 2 ingress (Lindal)"),
            "31.2 S": ("31s", "voyager2_egress", "31.2 S (26.1 S), Voyager 2 egress"),
            "74.2 S": ("74s", "voyager1_ingress", "74.2 S (71.1 S), Voyager 1 ingress"),
            "3.0 S": ("03s", "voyager1_egress", "3.0 S (2.4 S), Voyager 1 egress")}
#: The full-resolution single-anchor runs of hypothesis 4 from Lindal's anchor.
FULL_RUNS = {"31.2 S": "lindal_voyager_fit_2", "74.2 S": "lindal_voyager_fit_2_74s", "3.0 S": "lindal_voyager_fit_2_03s"}
PRODUCT = "voyager_fit_2_product"
SWAP = "voyager_fit_2_reference_31s_product"
PIONEER_DEG = -9.5
#: Closure and the algorithm checks: about 0.1 K (SPEC_22 section 3 acceptance 2). Materiality: about 1 K (acceptance 4).
CLOSURE_K, MATERIAL_K = 0.1, 1.0
#: The pressure the fixed-altitude density spread is integrated from: the run's datum isobar.
BASE_PA = 1.0e5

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


def by_decade(p, values):
    out = {}
    for name, (lo, hi) in DECADES.items():
        inside = (p >= lo) & (p <= hi) & np.isfinite(values)
        out[name] = (float(np.sqrt(np.mean(values[inside] ** 2))), float(np.max(np.abs(values[inside])))) if inside.any() else (np.nan, np.nan)
    return out


def run_profile(run):
    """A run's delivered profile, increasing pressure: `(p, T, labels, identity residual, density)`."""
    tree = xr.open_datatree(Path("forward") / run / "output" / f"{run}_profile.nc")
    root = tree.to_dataset(inherit=False).load()
    tree.close()
    p = np.asarray(root["pressure_Pa"].values, dtype="float64")
    order = np.argsort(p)
    density = np.asarray(root["number_density_m3"].values, dtype="float64") * np.asarray(root["mean_molar_mass_kg_mol"].values) / 6.02214076e23
    return {"p": p[order], "T": np.asarray(root["temperature_K"].values, dtype="float64")[order],
            "labels": np.asarray(root["pressure_label_Pa"].values, dtype="float64")[order],
            "identity": float(np.nanmax(np.abs(root["pressure_identity_residual"].values))), "density": density[order],
            "made": str(root.attrs.get("created_at"))}


def layer_means(p, T, edges):
    """Layer means of `T` in `ln p`: `(means, covered layers)`."""
    W, covered = layer_mean(np.log(p), edges)
    return W[covered] @ T, np.flatnonzero(covered)


def on_isobars(section, grid_Pa, name="temperature_K"):
    p, v = section["pressure_Pa"].values, section[name].values
    out = np.full((p.shape[0], grid_Pa.size), np.nan)
    for i in range(p.shape[0]):
        order = np.argsort(p[i])
        out[i] = np.interp(np.log(grid_Pa), np.log(p[i][order]), v[i][order], left=np.nan, right=np.nan)
    return out


# ---- the final state --------------------------------------------------------------------------------------

def final_state(problem, pool):
    stored = xr.open_dataset(problem.output).load()
    state, check = step0.project_wind(problem, stored)
    sizes = {}
    for part in str(stored.attrs["iris_systematic_per_rad"]).split(","):
        name, value = part.strip().rsplit(" ", 1)
        sizes[name] = float(value)
    # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
    # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
    problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], sizes.values())))
    grab = {}
    method = problem.radio.delivered

    def keeping(*a, **k):
        grab["delivered"] = method(*a, **k)
        return grab["delivered"]

    problem.radio.delivered = keeping
    current = driver.linearize(problem, state, WORK, pool)
    problem.radio.delivered = method
    return {"state": state, "projection": check, "sizes": sizes, "blocks": current.blocks, "shared": current.shared,
            "delivered": grab["delivered"], "active": current.active}


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--no-swap", action="store_true", help="leave out acceptance 4, before the swap fit is done")
    args = parser.parse_args(argv)
    HERE.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    problem = driver.read_control(CONTROL)
    if args.resume:
        kept = pickle.load(open(HERE / "final.pkl", "rb"))
        # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
        # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
        problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], kept["sizes"].values())))
    else:
        with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
            kept = final_state(problem, pool)
        pickle.dump(kept, open(HERE / "final.pkl", "wb"))
    radio = problem.radio
    radio.layer_block(kept["delivered"], problem.pressure)
    if not np.array_equal(radio.shared, kept["shared"]):
        raise RuntimeError("the shared term rebuilt from the kept rows is not the linearization's")
    term = radio.reference_term
    fit = SimpleNamespace(state=kept["state"], final=SimpleNamespace(blocks=kept["blocks"], shared=kept["shared"],
                                                                     reference_term=term))
    reference_name = radio.reference.name
    names = [reference_name] + [t.name for t in radio.targets]
    edges = term.edges
    node_p = np.exp(edges)
    say("SPEC_22 Step 1 acceptance: the blended product of voyager_fit_2")
    say(f"the final state from the wind file: the rebuilt wind minus the stored, largest |difference| "
        f"{kept['projection']['own levels']:.2e} m/s; stability active at {kept['active']}")

    level = driver.level_offset(problem, fit)
    solution, weighted = level["solution"], level["weighted"]
    with xr.open_dataset(problem.directory / f"{problem.name}_level.nc") as handle:
        level_file = handle.load()
    offset = np.asarray(level_file["level_offset_K"].values)
    offset_sd = np.asarray(level_file["level_offset_sd_K"].values)
    layer_index = np.searchsorted(node_p, level_file["pressure_top_Pa"].values * (1 - 1e-9))
    centers = np.sqrt(level_file["pressure_top_Pa"].values * level_file["pressure_bottom_Pa"].values)
    offset_of = dict(zip(layer_index.tolist(), offset.tolist()))
    T_ref_layer = np.asarray(level_file["reference_temperature_K"].values)
    ratios = solver.consistency(weighted, solution, exclude=(STABILITY,))
    say(f"the level file against the offset recomputed here at the final state: offset, largest |difference| "
        f"{np.max(np.abs(level['level_offset_K'] - offset)):.2e} K; sd {np.max(np.abs(np.sqrt(np.diag(level['covariance_K2'])) - offset_sd)):.2e} K")
    say("misfit over expected at the final state: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in ratios.items()))
    summary["level"] = {"center_mbar": (centers / 100).tolist(), "offset_K": offset.tolist(), "sd_K": offset_sd.tolist(),
                        "recomputed_difference_K": float(np.max(np.abs(level["level_offset_K"] - offset)))}
    say()

    # ---- 0. the deliverables' own checks ------------------------------------------------------------------
    committed = xr.open_dataset(HERE / "committed" / "voyager_fit_2_wind.nc").load()
    rerun = xr.open_dataset(problem.output).load()
    worst = {name: float(np.nanmax(np.abs(np.asarray(rerun[name].values, dtype="float64") - np.asarray(committed[name].values, dtype="float64"))))
             for name in committed.data_vars if np.issubdtype(committed[name].dtype, np.number)}
    equal = all(v == 0.0 for v in worst.values()) and all(
        np.array_equal(np.isnan(rerun[name].values), np.isnan(committed[name].values)) for name in committed.data_vars
        if np.issubdtype(committed[name].dtype, np.floating))
    record("0a", "deliverable 2: voyager_fit_2 run once more, its wind equal in value to the committed one", bool(equal),
           f"every variable against the bytes at HEAD: largest |difference| {max(worst.values()):.3e} "
           f"(u_total_ms {worst['u_total_ms']:.3e} m/s, its posterior sd {worst['u_total_uncertainty_ms']:.3e} m/s); "
           f"rerun made {rerun.attrs['created_at']}, passes: {rerun.attrs['passes']}; IRIS parts {rerun.attrs['iris_systematic_per_rad']}")
    done = subprocess.run([sys.executable, "tests/step22_1/rebuild_h4_runs.py", "--check"], capture_output=True, text=True)
    stale = [line for line in done.stdout.splitlines() if "0.000e+00" not in line]
    record("0b", "deliverable 1: the twelve hypothesis 4 runs under forward/ at the committed wind", not stale and done.returncode == 0,
           done.stdout.strip() or done.stderr[-500:])
    summary["wind_rerun"] = worst

    # ---- 1. Lindal's answer unchanged ---------------------------------------------------------------------
    before = dict(line.split()[::-1] for line in (HERE / "lindal_md5_before.txt").read_text().splitlines())
    now = subprocess.run("md5sum occul_data/lindal/lindal_*.nc occul_data/lindal/lindal_*.toml occul_data/lindal/lindal_temperature_uncertainty.csv",
                         shell=True, capture_output=True, text=True).stdout
    after = dict(line.split()[::-1] for line in now.splitlines())
    changed = [k for k in before if after.get(k) != before[k]]
    status = subprocess.run(["git", "status", "--short", "occul_data"], capture_output=True, text=True).stdout.strip()
    lines = [f"{len(before)} registered Lindal files by md5, before the step and now: {len(changed)} changed; git status of occul_data/: "
             f"{status or 'clean'}"]
    same = True
    step0_kept = pickle.load(open("reports/step22_0/linearization.pkl", "rb"))
    for name, run in FULL_RUNS.items():
        mine = run_profile(run)
        p0, T0 = step0_kept["products"][name]["pressure_Pa"], step0_kept["products"][name]["temperature_K"]
        o = np.argsort(p0)
        diff = float(np.nanmax(np.abs(mine["T"] - T0[o])))
        again = float(np.nanmax(np.abs(mine["T"] - np.exp(kept["delivered"][name][1]))))
        same &= diff < 1e-6 and again < 1e-6
        lines.append(f"{PROFILES[name][2]}: the rebuilt run {run} against the run at the same wind made in Step 0, largest |dT| "
                     f"{diff:.2e} K; against this script's linearization {again:.2e} K")
    record(1, "Lindal's answer is unchanged: every registered Lindal file, and his full-resolution single-anchor runs of hypothesis 4",
           not changed and not status and same, "\n".join(lines))

    # ---- 2. closure -----------------------------------------------------------------------------------------
    product_runs = {name: run_profile(f"{PRODUCT}_{PROFILES[name][0]}") for name in names}
    full = {name: {"p": kept["delivered"][name][0], "T": np.exp(kept["delivered"][name][1])} for name in FULL_RUNS}
    rp, rT, _ = radio.profiles[reference_name]
    full[reference_name] = {"p": rp, "T": rT}
    smoothed_runs = {name: run_profile(f"{PRODUCT}_smoothed_{PROFILES[name][0]}") for name in names}
    lines, worst_closure, worst_offset, closure = [], 0.0, 0.0, {}
    for name in names:
        mean_full, layers_full = layer_means(full[name]["p"], full[name]["T"], edges)
        mean_product, layers_product = layer_means(product_runs[name]["p"], product_runs[name]["T"], edges)
        mean_smoothed, layers_smoothed = layer_means(smoothed_runs[name]["p"], smoothed_runs[name]["T"], edges)
        both = [k for k in layers_full if k in set(layers_product.tolist()) and k in set(layers_smoothed.tolist()) and k in offset_of]
        lam = np.array([offset_of[k] for k in both])
        a = mean_full[np.searchsorted(layers_full, both)]
        b = mean_product[np.searchsorted(layers_product, both)]
        c = mean_smoothed[np.searchsorted(layers_smoothed, both)]
        pc = np.sqrt(node_p[both] * node_p[np.array(both) + 1])
        d, d_offset, d_levels = b - a - lam, b - c - lam, c - a
        band = pc >= 100.0
        closure[name] = {"p": pc, "d": d, "offset": d_offset, "levels": d_levels}
        worst_closure = max(worst_closure, float(np.max(np.abs(d[band]))))
        worst_offset = max(worst_offset, float(np.max(np.abs(d_offset[band]))))
        k_ = int(np.argmax(np.abs(d_levels)))
        point = np.interp(np.log(full[name]["p"]), np.log(smoothed_runs[name]["p"]), smoothed_runs[name]["T"]) - full[name]["T"]
        lines.append(f"{PROFILES[name][2]}: {len(both)} layers")
        lines.append(f"    the product's run minus the prediction (the full-resolution layer mean plus the offset): largest "
                     f"{np.max(np.abs(d[band])):.3f} K to 1 mbar, {np.max(np.abs(d)):.3f} K to 0.2 mbar; at the standard levels "
                     + row(at_standard(pc, d), "{:+8.3f}"))
        lines.append(f"    in two parts. The offset: the product's run minus the run from the smoothed reference without it, minus the "
                     f"offset, largest {np.max(np.abs(d_offset[band])):.3f} K to 1 mbar, {np.max(np.abs(d_offset)):.3f} K to 0.2 mbar")
        lines.append(f"    The smoothing and the levels: the run from the smoothed reference ({smoothed_runs[name]['p'].size} levels) minus the "
                     f"full-resolution run ({full[name]['p'].size} levels), layer means, largest {np.max(np.abs(d_levels[band])):.3f} K to 1 mbar, "
                     f"{np.max(np.abs(d_levels)):.3f} K to 0.2 mbar, at {pc[k_] / 100:.2f} mbar; RMS (largest) per decade "
                     + "; ".join(f"{k} {r:.3f} ({g:.3f})" for k, (r, g) in by_decade(pc, d_levels).items())
                     + f"; at the full-resolution run's own levels, largest {np.nanmax(np.abs(point)):.3f} K at "
                       f"{full[name]['p'][int(np.nanargmax(np.abs(point)))] / 100:.2f} mbar")
    record(2, f"closure: the forward run with the wind and the level offset delivers the fit's prediction at each profile, on layer "
              f"means to 1 mbar, bound {CLOSURE_K} K", worst_closure < CLOSURE_K, "\n".join(lines))
    record("2a", f"the offset's part of closure alone: carried as the same number of kelvin, bound {CLOSURE_K} K to 1 mbar",
           worst_offset < CLOSURE_K, f"largest over the four profiles {worst_offset:.3f} K (the lines above)")
    summary["closure"] = {k: {"largest_to_1mbar_K": float(np.max(np.abs(v["d"][v["p"] >= 100.0]))), "largest_K": float(np.max(np.abs(v["d"]))),
                              "offset_part_to_1mbar_K": float(np.max(np.abs(v["offset"][v["p"] >= 100.0]))),
                              "levels_part_to_1mbar_K": float(np.max(np.abs(v["levels"][v["p"] >= 100.0]))),
                              "levels_part_K": float(np.max(np.abs(v["levels"])))}
                          for k, v in closure.items()}

    # ---- 3. balance and the pressure identity ---------------------------------------------------------------
    sections = {"product": xr.open_dataset(f"sections/{PRODUCT}/{PRODUCT}_section.nc").load(),
                "smoothed": xr.open_dataset(f"sections/{PRODUCT}_smoothed/{PRODUCT}_smoothed_section.nc").load(),
                "lindal": xr.open_dataset("sections/lindal_voyager_fit_2/lindal_voyager_fit_2_section.nc").load(),
                **({} if args.no_swap else {"swap": xr.open_dataset(f"sections/{SWAP}/{SWAP}_section.nc").load()})}
    lat_s = sections["product"]["latitude_planetocentric_deg"].values
    grid = np.geomspace(1.25e5, 21.0, 140)
    T_sec = {k: on_isobars(v, grid) for k, v in sections.items()}
    # (a) the same wind carries the same gradient: the product minus the Lindal-only section is the same number of
    # kelvin at every latitude on an isobar.
    difference = T_sec["product"] - T_sec["smoothed"]
    spread = np.nanmax(difference, axis=0) - np.nanmin(difference, axis=0)
    band = grid >= 100.0
    against_lindal = T_sec["product"] - T_sec["lindal"]
    spread_lindal = np.nanmax(against_lindal, axis=0) - np.nanmin(against_lindal, axis=0)
    # (b) directly: T between neighboring section latitudes on an isobar against the integral of the balance,
    # dT/dphi = w_1 s + T a, on the wind's grid, w_1 the balance weight with T = 1, s the shear as the run sees it.
    wind = driver.wind_dataset(problem, kept["state"])
    at = STANDARD_MBAR[:6] * 100.0
    unit = balance_weight(wind, problem.composition, problem.gravity, problem.rotation, at, np.ones((at.size, problem.lat.size)))
    shear = (problem.basis.lat_matrix(problem.lat) @ np.asarray(kept["state"]).reshape(problem.basis.n_lat, problem.basis.n_x)
             @ problem.basis.x_matrix_forward(at, problem.pressure).T)
    T_at = on_isobars(sections["product"], at)
    lines = [f"(a) the product's section minus the section from the smoothed reference without the offset, on isobars: its spread over "
             f"the 71 latitudes (largest minus smallest), largest {np.nanmax(spread[band]):.3f} K to 1 mbar, {np.nanmax(spread):.3f} K to "
             "0.2 mbar; at 730, 290, 110, 30, 10, 1, 0.3 mbar " + row(at_standard(grid, spread), "{:8.3f}"),
             f"    for comparison, against the Lindal-only section of hypothesis 4 (66 levels, full resolution) the same spread is "
             f"{np.nanmax(spread_lindal[band]):.3f} K to 1 mbar: the difference of the two sets of levels (check 2), not the offset",
             "(b) T between neighboring section latitudes against the integral of the balance along the isobar, K: RMS of the step, "
             "RMS and largest of step minus integral"]
    worst_rel = 0.0
    for j, level_p in enumerate(at):
        a_term = wind_term(wind, problem.gravity, problem.rotation, level_p)
        T_wind = np.interp(problem.lat, lat_s, T_at[:, j])
        rate = unit[j] * shear[:, j] + T_wind * a_term
        steps, errors = [], []
        for i in range(lat_s.size - 1):
            inside = (problem.lat >= lat_s[i]) & (problem.lat <= lat_s[i + 1])
            integral = np.trapezoid(rate[inside], np.radians(problem.lat[inside]))
            steps.append(T_at[i + 1, j] - T_at[i, j])
            errors.append(steps[-1] - integral)
        steps, errors = np.array(steps), np.array(errors)
        good = np.isfinite(errors)
        rel = float(np.sqrt(np.mean(errors[good] ** 2)) / np.sqrt(np.mean(steps[good] ** 2)))
        worst_rel = max(worst_rel, rel)
        lines.append(f"    {level_p / 100:5.0f} mbar: step RMS {np.sqrt(np.mean(steps[good] ** 2)):.3f}; step minus integral RMS "
                     f"{np.sqrt(np.mean(errors[good] ** 2)):.3f}, largest {np.max(np.abs(errors[good])):.3f}; ratio {rel:.3f}")
    identity = {name: product_runs[name]["identity"] for name in names}
    identity_full = {name: run_profile(run)["identity"] for name, run in FULL_RUNS.items()}
    identity_sections = {k: float(np.nanmax(np.abs(v["pressure_identity_residual"].values))) for k, v in sections.items()}
    lines.append("(c) the pressure identity, largest |p produced / p label - 1|: the product's runs " + ", ".join(f"{k} {v:.1e}" for k, v in identity.items())
                 + "; the full-resolution runs of hypothesis 4 " + ", ".join(f"{k} {v:.1e}" for k, v in identity_full.items())
                 + "; sections " + ", ".join(f"{k} {v:.1e}" for k, v in identity_sections.items()))
    record(3, f"balance, as an algorithm check: (a) the offset arrives as the same number of kelvin at every latitude, bound {CLOSURE_K} K "
              "to 1 mbar; (b) the section's gradient against the wind's balance, reported; (c) the pressure identity, reported beside "
              "the full-resolution runs' own",
           bool(np.nanmax(spread[band]) < CLOSURE_K), "\n".join(lines))
    summary["balance"] = {"spread_to_1mbar_K": float(np.nanmax(spread[band])), "spread_K": float(np.nanmax(spread)),
                          "gradient_ratio": worst_rel, "identity": identity}

    # ---- 4. the reference does not matter -------------------------------------------------------------------
    swap_runs = {} if args.no_swap else {name: run_profile(f"{SWAP}_{PROFILES[name][0]}") for name in names}
    lines, worst_swap = [], 0.0
    summary["swap"] = {}
    for name in swap_runs:
        a, layers_a = layer_means(product_runs[name]["p"], product_runs[name]["T"], edges)
        b, layers_b = layer_means(swap_runs[name]["p"], swap_runs[name]["T"], edges)
        both = np.intersect1d(layers_a, layers_b)
        d = b[np.searchsorted(layers_b, both)] - a[np.searchsorted(layers_a, both)]
        pc = np.sqrt(node_p[both] * node_p[both + 1])
        band_l = pc >= 100.0
        worst_swap = max(worst_swap, float(np.max(np.abs(d[band_l]))))
        summary["swap"][name] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band_l]))), "rms_to_1mbar_K": float(np.sqrt(np.mean(d[band_l] ** 2))),
                                 "largest_above_K": float(np.max(np.abs(d[~band_l]))) if (~band_l).any() else float("nan")}
        lines.append(f"{PROFILES[name][2]}: the 31.2 S-referenced product minus the 36.3 N-referenced, layer means: largest "
                     f"{np.max(np.abs(d[band_l])):.2f} K, RMS {np.sqrt(np.mean(d[band_l] ** 2)):.2f} K to 1 mbar; above 1 mbar largest "
                     f"{summary['swap'][name]['largest_above_K']:.2f} K; at 730, 290, 110, 30, 10, 1, 0.3 mbar " + row(at_standard(pc, d)))
        k_ = int(np.argmax(np.abs(np.where(band_l, d, 0.0))))
        lines.append(f"    the largest to 1 mbar is at {pc[k_] / 100:.2f} mbar; RMS (largest) per decade "
                     + "; ".join(f"{k} {r:.2f} ({g:.2f})" for k, (r, g) in by_decade(pc, d).items())
                     + f"; layers over {MATERIAL_K:g} K to 1 mbar: {int(np.sum(np.abs(d[band_l]) > MATERIAL_K))} of {int(band_l.sum())}")
        summary["swap"][name]["largest_at_mbar"] = float(pc[k_] / 100)
    swap_wind = xr.open_dataset("fits/voyager_fit_2/voyager_fit_2_reference_31s_wind.nc" if not args.no_swap else problem.output).load()
    own = (rerun["pressure_Pa"].values >= 20.0) & (rerun["pressure_Pa"].values <= 1.3e5)
    du = swap_wind["u_total_ms"].values[:, own] - rerun["u_total_ms"].values[:, own]
    i_, j_ = np.unravel_index(np.argmax(np.abs(du)), du.shape)
    lines.append(f"the two fits' winds, 0.2 mbar to 1.3 bar: largest |difference| {np.max(np.abs(du)):.1f} m/s at "
                 f"{rerun['latitude_planetocentric_deg'].values[i_]:.1f} deg planetocentric, {rerun['pressure_Pa'].values[own][j_] / 100:.2f} mbar, "
                 f"RMS {np.sqrt(np.mean(du ** 2)):.1f} m/s; "
                 f"the swap fit made {swap_wind.attrs['created_at']}, passes: {swap_wind.attrs['passes']}")
    record(4, f"the reference does not matter: the product with the Voyager 2 egress as reference against the product with Lindal's, on "
              f"layer means to 1 mbar, bound {MATERIAL_K} K by materiality", worst_swap < MATERIAL_K, "\n".join(lines))

    # ---- 5. the smoothing and the heights -------------------------------------------------------------------
    derived = {suffix: xr.open_dataset(problem.directory / f"{problem.name}_{suffix}_thermo.nc").load() for suffix in ("reference", "smoothed")}
    own_thermo = xr.open_dataset(radio.reference.thermo).load()
    lines = []
    means_ref, layers_ref = layer_means(rp, rT, edges)
    for suffix, with_offset in (("smoothed", False), ("reference", True)):
        d = derived[suffix]
        m, layers = layer_means(d["pressure_Pa"].values, d["temperature_K"].values, edges)
        both = np.intersect1d(layers, layers_ref)
        expected = means_ref[np.searchsorted(layers_ref, both)] + (np.array([offset_of[k] for k in both]) if with_offset else 0.0)
        lines.append(f"the derived kind T ({suffix}): {d.sizes['level']} levels; its layer means minus the reference's"
                     + (" plus the offset" if with_offset else "") + f", largest {np.max(np.abs(m[np.searchsorted(layers, both)] - expected)):.2e} K")
    d = closure[reference_name]
    lines.append(f"in the run at the reference's own latitude: layer means minus the reference's plus the offset, largest "
                 f"{np.max(np.abs(d['d'][d['p'] >= 100.0])):.3f} K to 1 mbar, {np.max(np.abs(d['d'])):.3f} K to 0.2 mbar")
    hp = np.array([1.0e5, 1.0e4, 1.0e3, 1.0e2, 2.0e1])
    h = {k: np.interp(np.log(hp), np.log(v["pressure_Pa"].values), v["height_m"].values) for k, v in derived.items()}
    o = np.argsort(own_thermo["pressure_Pa"].values)
    h_own = np.interp(np.log(hp), np.log(own_thermo["pressure_Pa"].values[o]), own_thermo["height_m"].values[o])
    h_own = h_own - h_own[1]
    lines.append("heights above 100 mbar, m, at 1000, 100, 10, 1, 0.2 mbar:")
    lines.append("    the reference's own                 " + row(h_own, "{:12.1f}"))
    lines.append("    smoothed, hydrostatic               " + row(h["smoothed"], "{:12.1f}"))
    lines.append("    smoothed with the offset            " + row(h["reference"], "{:12.1f}"))
    lines.append("    smoothed minus the reference's own  " + row(h["smoothed"] - h_own, "{:+12.1f}"))
    lines.append("    the change the offset makes         " + row(h["reference"] - h["smoothed"], "{:+12.1f}"))
    built = reference.stability(derived["reference"]["pressure_Pa"].values, derived["reference"]["temperature_K"].values,
                                np.concatenate([level_file["pressure_top_Pa"].values, level_file["pressure_bottom_Pa"].values[-1:]]),
                                problem.composition, float(radio.reference.latitude_deg))
    k = int(np.argmin(built["margin"]))
    lines.append(f"stability of the smoothed reference with the offset (SPEC_22 section 1 item 8): {int((built['margin'] < 0).sum())} "
                 f"superadiabatic layers; the smallest margin kappa - d ln T / d ln p {built['margin'][k]:.4f}, "
                 f"{built['pressure_top_Pa'][k] / 100:.0f} to {built['pressure_bottom_Pa'][k] / 100:.0f} mbar")
    record(5, "the smoothing and the heights: layer means conserved in the derived reference and in the run; the heights of the derived "
              "reference against the reference's own, and the change the offset makes; reported", None, "\n".join(lines))
    summary["heights"] = {"pressure_Pa": hp.tolist(), "own": h_own.tolist(), "smoothed": h["smoothed"].tolist(), "with_offset": h["reference"].tolist()}
    summary["stability_margin"] = float(built["margin"][k])

    # ---- 6. reported ----------------------------------------------------------------------------------------
    rho = lambda a, b: correlation(a, b, radio.correlation_x, radio.correlation_form)
    rho_rep = lambda a, b: correlation(a, b, radio.rep.length, radio.rep.form)
    innovation = solution.innovation
    start = 0
    rows, residual = {}, {}
    for target in radio.targets:
        s = next(a for a, t in zip(term.sets, radio.targets) if t.name == target.name)
        n = s["W"].shape[0]
        rows[target.name] = np.arange(start, start + n)
        start += n
    lines = ["(i) misfit ratios: the product minus the observed profile on layer means, chi-square per layer against the profile's "
             "measurement error alone (stated, and the 0.3 K floor for a target) and with sigma_rep added; then the fit's own ratio, "
             "misfit over expected"]
    y, h_rows = weighted.y, weighted.h
    for name in names:
        if name == reference_name:
            W, index = term.layers()
            p_rows = term.pressure_Pa
            T_rows = term.temperature_K
            layers = index
            res = -np.array([offset_of[k] for k in layers]) / T_ref_layer[np.searchsorted(layer_index, layers)]
            floor = np.zeros(layers.size)
            T_layer = T_ref_layer[np.searchsorted(layer_index, layers)]
        else:
            p_rows = kept["delivered"][name][0]
            pp, TT, _ = radio.profiles[name]
            T_rows = np.interp(np.log(p_rows), np.log(pp), TT)
            W_all, cov_del = layer_mean(np.log(p_rows), edges)
            W_obs, cov_obs = layer_mean(np.log(pp), edges)
            keep = cov_obs & cov_del
            W, layers = W_all[keep], np.flatnonzero(keep)
            g = rows[name]
            T_layer = np.exp(y[g])
            lam = np.array([offset_of.get(k, np.nan) for k in layers])
            res = y[g] - h_rows[g] - lam / T_layer
            floor = (radio.floor_K / T_layer) ** 2
        own = radio.stated(name, p_rows) / T_rows
        rep = radio.rep.sigma(p_rows) / T_rows
        cov_meas = W @ (np.outer(own, own) * rho(p_rows, p_rows)) @ W.T + np.diag(floor)
        cov_rep = cov_meas + W @ (np.outer(rep, rep) * rho_rep(p_rows, p_rows)) @ W.T
        good = np.isfinite(res)
        # The reference's layer covariance has the rank of its own levels, fewer than the layers above 100 mbar: the
        # chi-square is taken in its range, per degree of freedom there.
        chi = []
        for c in (cov_meas, cov_rep):
            c = c[np.ix_(good, good)]
            rank = int(np.linalg.matrix_rank(c, tol=1e-10 * np.max(np.diag(c))))
            chi.append(float(res[good] @ np.linalg.pinv(c, rcond=1e-10, hermitian=True) @ res[good] / rank))
        pc = np.sqrt(node_p[layers] * node_p[layers + 1])
        residual[name] = {"p": pc[good], "K": (res * T_layer)[good]}
        lines.append(f"    {PROFILES[name][2]}: {int(good.sum())} layers; without sigma_rep {chi[0]:.2f}, with {chi[1]:.2f}"
                     + (f"; the fit's ratio {ratios[name]['ratio']:.2f}" if name in ratios else "; the reference has no group of its own in the fit")
                     + f"; the residual's RMS {np.sqrt(np.mean(residual[name]['K'][residual[name]['p'] >= 100.0] ** 2)):.2f} K to 1 mbar")
        summary.setdefault("misfit", {})[name] = {"without_rep": chi[0], "with_rep": chi[1]}
    lines.append("    the chi-square per layer of a correlated residual in a few broad modes is not the fit's ratio, which is against the "
                 "expected posterior misfit; both are given")

    lines.append("(ii) linear leave-one-out, the reference included: the withheld profile's miss, data minus prediction, on layer means, K, "
                 "at 730, 290, 110, 30, 10, 1, 0.3 mbar; then against the prediction's posterior sd")
    leave, summary["leave_one_out"] = {}, {}
    for name in names:
        out = driver.level_offset(problem, fit, withheld=name)
        leave[name] = out
        if name == reference_name:
            miss = -out["level_offset_K"]
            sd = np.sqrt(np.diag(out["covariance_K2"]))
            pc = centers
        else:
            lo = solver.leave_out(problem.prior, weighted, innovation, name)
            g = weighted.groups == name
            T_layer = np.exp(weighted.y[g])
            miss = lo["error"] * T_layer
            # The prediction's own variance: `leave_out`'s, less the withheld rows' own errors (not the reference's
            # part, which the prediction carries).
            own_rows = np.diag(weighted.R).copy()
            own_rows[:kept["shared"].shape[0]] -= np.diag(kept["shared"])
            sd = np.sqrt(np.maximum(lo["variance"] - own_rows[g], 0.0)) * T_layer
            layers = next(np.flatnonzero(layer_mean(np.log(radio.profiles[name][0]), edges)[1] & layer_mean(np.log(kept["delivered"][name][0]), edges)[1])
                          for _ in (0,))
            pc = np.sqrt(node_p[layers] * node_p[layers + 1])
        band_l = pc >= 100.0
        ratio = float(np.sqrt(np.mean((miss[band_l] / sd[band_l]) ** 2)))
        leave[name].update({"miss": miss, "sd": sd, "pc": pc})
        summary["leave_one_out"][name] = {"rms_miss_K": float(np.sqrt(np.mean(miss[band_l] ** 2))), "largest_K": float(np.max(np.abs(miss[band_l]))),
                                          "over_posterior_sd": ratio}
        lines.append(f"    {PROFILES[name][2]}: miss " + row(at_standard(pc, miss)) + "   posterior sd " + row(at_standard(pc, sd), "{:8.2f}")
                     + f"   to 1 mbar: RMS {np.sqrt(np.mean(miss[band_l] ** 2)):.2f} K, largest {np.max(np.abs(miss[band_l])):.2f} K, RMS of miss "
                       f"over posterior sd {ratio:.2f}")

    lines.append("(iii) which profile sets the level offset: the offset with each profile left out, K, at 730, 290, 110, 30, 10, 1, 0.3 mbar")
    lines.append(f"    {'every profile':46s}" + row(at_standard(centers, offset)) + "   sd " + row(at_standard(centers, offset_sd), "{:7.2f}"))
    summary["offset_without"] = {}
    for name in names:
        o_ = leave[name]["level_offset_K"]
        k = int(np.argmax(np.abs(o_ - offset)))
        summary["offset_without"][name] = o_.tolist()
        lines.append(f"    without {PROFILES[name][2]:38s}" + row(at_standard(centers, o_)) + f"   largest change {o_[k] - offset[k]:+.2f} K at "
                     f"{centers[k] / 100:.2f} mbar; between 30 and 5 mbar {np.max(np.abs((o_ - offset)[(centers >= 500) & (centers <= 3000)])):.2f} K")

    lines.append("(iv) the resolved spectrum of the spread: each anchor's residual from the product on layer means. By pressure, the "
                 "residual's RMS per decade (K), with sigma_rep's RMS over the same layers; by vertical scale, the correlation of the residual "
                 "over sigma_rep between layers 1, 2, 4 and 8 apart (0.115, 0.23, 0.46, 0.92 in ln p), with sigma_rep's own Matern 3/2 over 0.5")
    lags = (1, 2, 4, 8)
    model = [float(correlation(np.array([1.0]), np.array([np.exp(0.1151 * lag)]), radio.rep.length, radio.rep.form)[0, 0]) for lag in lags]
    summary["spectrum"] = {}
    pooled = {lag: [] for lag in lags}
    for name in names:
        r = residual[name]
        sig = radio.rep.sigma(r["p"])
        z = r["K"] / sig
        dec = by_decade(r["p"], r["K"])
        dec_sig = by_decade(r["p"], sig)
        corr = []
        for lag in lags:
            a, b = z[:-lag], z[lag:]
            corr.append(float(np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b))))
            pooled[lag].append((float(np.sum(a * b)), float(np.sum(a * a)), float(np.sum(b * b))))
        summary["spectrum"][name] = {"by_decade": dec, "correlation": corr}
        lines.append(f"    {PROFILES[name][2]}: " + "; ".join(f"{k} {dec[k][0]:.2f} (sigma_rep {dec_sig[k][0]:.2f})" for k in DECADES)
                     + "; correlation " + " ".join(f"{c:+.2f}" for c in corr) + f"; RMS of residual over sigma_rep {np.sqrt(np.mean(z ** 2)):.2f}")
    lines.append("    the four together, correlation " + " ".join(
        f"{sum(v[0] for v in pooled[lag]) / np.sqrt(sum(v[1] for v in pooled[lag]) * sum(v[2] for v in pooled[lag])):+.2f}" for lag in lags)
        + "; sigma_rep's " + " ".join(f"{m:+.2f}" for m in model))

    lines.append("(v) the sub-grid departure, each profile on its own levels minus the conserving reconstruction of its layer means, K, RMS "
                 "(largest) per decade. This part of the spread holds real waves of short vertical wavelength as well as tracing and "
                 "interpolation noise; the Voyager data cannot separate them, so it is an assumption for the Monte Carlo until Cassini "
                 "(SPEC_22 section 1 item 5)")
    summary["subgrid"] = {}
    for name in names:
        pp, TT, _ = radio.profiles[name]
        W, covered = layer_mean(np.log(pp), edges)
        k = np.flatnonzero(covered)
        e = edges[k[0]:k[-1] + 2]
        profile = reference.conserving(e, W[k] @ TT)
        fine = (e[:-1, None] + (np.arange(16) + 0.5)[None, :] / 16 * np.diff(e)[:, None]).ravel()
        d = np.interp(fine, np.log(pp), TT) - profile(fine)
        dec = by_decade(np.exp(fine), d)
        summary["subgrid"][name] = dec
        lines.append(f"    {PROFILES[name][2]}: " + "; ".join(f"{k_} {r:.2f} ({g:.2f})" for k_, (r, g) in dec.items()))

    lines.append(f"(vi) the density spread aloft, percent (1 sigma), at fixed pressure, d rho / rho = -dT / T, and at fixed altitude, where the "
                 f"column below, from {BASE_PA / 100:.0f} mbar, also moves the level: d rho / rho = (1 / T) int dT d ln p - dT / T. From sigma_rep "
                 "with its vertical correlation (near an upper bound, the budget being generous) and from the four residuals (a lower bound, "
                 "the fit having taken some real structure into shear)")
    xf = np.linspace(np.log(20.0), np.log(BASE_PA), 600)
    pf = np.exp(xf)
    Tf = np.interp(xf, np.log(rp), rT)
    K = np.outer(radio.rep.sigma(pf), radio.rep.sigma(pf)) * rho_rep(pf, pf)
    dx = xf[1] - xf[0]
    A = np.triu(np.ones((pf.size, pf.size))) * dx          # row i: the integral from p_i down to the base
    A[np.arange(pf.size), np.arange(pf.size)] *= 0.5
    A[:, -1] *= 0.5
    F_alt = (A - np.eye(pf.size)) / Tf[:, None]
    F_p = -np.eye(pf.size) / Tf[:, None]
    targets_p = np.array([1.0e4, 1.0e3, 1.0e2, 3.0e1])
    idx = [int(np.argmin(np.abs(pf - q))) for q in targets_p]
    model_p = 100 * np.sqrt(np.diag(F_p @ K @ F_p.T))[idx]
    model_alt = 100 * np.sqrt(np.diag(F_alt @ K @ F_alt.T))[idx]
    sample_p, sample_alt = [], []
    for name in names:
        r = residual[name]
        o = np.argsort(r["p"])
        dT = np.interp(xf, np.log(r["p"][o]), r["K"][o], left=np.nan, right=0.0)
        covered = np.isfinite(dT)
        dT0 = np.where(covered, dT, 0.0)
        sp, sa = 100 * (F_p @ dT0), 100 * (F_alt @ dT0)
        sp[~covered], sa[~covered] = np.nan, np.nan
        sample_p.append(sp[idx])
        sample_alt.append(sa[idx])
    sample_p, sample_alt = np.array(sample_p), np.array(sample_alt)
    rms = lambda a: np.sqrt(np.nanmean(a ** 2, axis=0))
    lines.append("    level (mbar)                           " + row(targets_p / 100, "{:9.1f}"))
    lines.append("    fixed pressure, from sigma_rep         " + row(model_p, "{:9.2f}"))
    lines.append("    fixed pressure, from the residuals     " + row(rms(sample_p), "{:9.2f}"))
    lines.append("    fixed altitude, from sigma_rep         " + row(model_alt, "{:9.2f}"))
    lines.append("    fixed altitude, from the residuals     " + row(rms(sample_alt), "{:9.2f}"))
    lines.append("    the residuals' values are the RMS of four samples (three at 0.3 mbar, where the 3.0 S profile ends); sigma_T at the "
                 "levels " + row(radio.rep.sigma(targets_p), "{:6.2f}") + " K")
    summary["density_spread_percent"] = {"level_mbar": (targets_p / 100).tolist(), "fixed_p_model": model_p.tolist(),
                                         "fixed_p_residuals": rms(sample_p).tolist(), "fixed_alt_model": model_alt.tolist(),
                                         "fixed_alt_residuals": rms(sample_alt).tolist()}
    record(6, "reported, not bounded: misfit ratios; the linear leave-one-out; which profile sets the level offset; the resolved spectrum "
              "of the spread; the sub-grid departure; the density spread aloft", None, "\n".join(lines))

    # ---- 7. for the author, absolute first -----------------------------------------------------------------
    lines = ["delivered minus observed, K, at 730, 290, 110, 30, 10, 1, 0.3 mbar (the profiles at full resolution):"]
    fig, axes = plt.subplots(2, 4, figsize=(20, 13), sharey=True, gridspec_kw={"height_ratios": [3, 2]})
    summary["delivered_minus_observed"] = {}
    for column, name in enumerate(names):
        pp, TT, ss = radio.profiles[name]
        rep = radio.rep.sigma(pp)
        product = product_runs[name]
        ax = axes[0, column]
        total = np.hypot(ss, rep)
        ax.fill_betweenx(pp / 100, TT - total, TT + total, color="0.88", label="with sigma_rep added")
        ax.fill_betweenx(pp / 100, TT - ss, TT + ss, color="0.70", label="measurement error")
        ax.plot(TT, pp / 100, "k-", linewidth=0.9, label="observed")
        ax.plot(full[name]["T"], full[name]["p"] / 100, color="C0", linewidth=1.0,
                label="hypothesis 4 from Lindal, full resolution" if name != reference_name else "Lindal himself (the reference)")
        ax.plot(product["T"], product["p"] / 100, color="C3", linewidth=1.3, label="the product")
        deepest = int(np.argmax(pp))
        for mode, style in (("normal", "--"), ("equilibrium", ":")):
            pa, ta = hc.adiabat(float(TT[deepest]), float(pp[deepest]), 1.0e4, problem.composition,
                                float(radio.reference.latitude_deg if name == reference_name else next(t.latitude_deg for t in radio.targets if t.name == name)), mode)
            ax.plot(ta, pa / 100.0, color="0.35", linestyle=style, linewidth=1.1, label=f"dry adiabat, {mode} H2")
        ax.set_title(PROFILES[name][2], fontsize=10)
        ax.set_xlabel("temperature (K)")
        ax.set_xlim(60, 190)
        if column == 0:
            ax.legend(fontsize=7, loc="lower left")
        ax = axes[1, column]
        d_product = np.interp(np.log(pp), np.log(product["p"]), product["T"], left=np.nan, right=np.nan) - TT
        d_full = np.interp(np.log(pp), np.log(full[name]["p"]), full[name]["T"], left=np.nan, right=np.nan) - TT
        ax.fill_betweenx(pp / 100, -total, total, color="0.88")
        ax.fill_betweenx(pp / 100, -ss, ss, color="0.70")
        ax.plot(d_full, pp / 100, color="C0", linewidth=0.9)
        ax.plot(d_product, pp / 100, color="C3", linewidth=1.2)
        ax.axvline(0.0, color="k", linewidth=0.5)
        ax.set_xlim(-20, 20)
        ax.set_xlabel("delivered minus observed (K)")
        lines.append(f"    {PROFILES[name][2]}: the product " + row(at_standard(pp, d_product)) + "   hypothesis 4 at full resolution "
                     + row(at_standard(pp, d_full)))
        inside = (pp >= 100.0) & np.isfinite(d_product)
        summary["delivered_minus_observed"][name] = {"product": at_standard(pp, d_product).tolist(), "full": at_standard(pp, d_full).tolist(),
                                                     "product_rms_to_1mbar_K": float(np.sqrt(np.mean(d_product[inside] ** 2))),
                                                     "full_rms_to_1mbar_K": float(np.sqrt(np.nanmean(d_full[inside] ** 2)))}
        lines.append(f"        RMS to 1 mbar: the product {summary['delivered_minus_observed'][name]['product_rms_to_1mbar_K']:.2f} K, "
                     f"hypothesis 4 at full resolution {summary['delivered_minus_observed'][name]['full_rms_to_1mbar_K']:.2f} K")
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_22 Step 1: the product at the four Voyager latitudes (planetographic, planetocentric in parentheses). "
                 "Above, absolute; below, delivered minus observed.", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step22_1_profiles.png", dpi=110)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 8), sharey=True)
    ax = axes[0]
    prior_sd = np.asarray(level_file["level_offset_prior_sd_K"].values)
    ax.fill_betweenx(centers / 100, -prior_sd, prior_sd, color="0.90", label="the reference's own error (prior sd)")
    ax.fill_betweenx(centers / 100, offset - offset_sd, offset + offset_sd, color="C3", alpha=0.25, label="posterior sd")
    ax.plot(offset, centers / 100, color="C3", linewidth=1.6, label="the level offset, every profile")
    ax.axvline(0.0, color="k", linewidth=0.5)
    ax.set_xlabel("K")
    ax.set_ylabel("pressure (mbar)")
    ax.set_title("the level offset with its posterior sd")
    ax.legend(fontsize=8)
    ax = axes[1]
    ax.plot(offset, centers / 100, color="k", linewidth=2.0, label="every profile")
    for name, color in zip(names, ("C0", "C3", "C2", "C4")):
        ax.plot(leave[name]["level_offset_K"], centers / 100, color=color, linewidth=1.1, label=f"without {PROFILES[name][2]}")
    ax.axvline(0.0, color="k", linewidth=0.5)
    ax.set_xlabel("K")
    ax.set_title("which profile sets it: each profile left out in turn")
    ax.legend(fontsize=8)
    axes[0].set_yscale("log")
    axes[0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_22 Step 1: the level offset of voyager_fit_2 at its reference, 36.3 N (30.8 N)")
    fig.tight_layout()
    fig.savefig(FIG / "step22_1_level_offset.png", dpi=120)
    plt.close(fig)

    # The section: labeled temperature contours over the zonal wind shaded; then its difference from the Lindal-only section.
    marks = {name: (radio.reference.latitude_deg if name == reference_name else next(t.latitude_deg for t in radio.targets if t.name == name))
             for name in names}
    plot_grid = np.geomspace(1.25e5, 21.0, 160)
    fig, axes = plt.subplots(1, 2, figsize=(20, 9), sharey=True)
    ds = sections["product"]
    T = on_isobars(ds, plot_grid)
    u = on_isobars(ds, plot_grid, "u_ms")
    levels_wind = np.concatenate([np.arange(-25, 0, 5), np.arange(0, 551, 25)])
    norm = matplotlib.colors.TwoSlopeNorm(vmin=-25, vcenter=0, vmax=550)
    ax = axes[0]
    cs = ax.contourf(lat_s, plot_grid / 100, u.T, levels=levels_wind, cmap="RdBu_r", norm=norm, extend="both")
    ct = ax.contour(lat_s, plot_grid / 100, T.T, levels=np.arange(60, 181, 5), colors="k", linewidths=0.6)
    ax.clabel(ct, levels=np.arange(60, 181, 10), fmt="%d K", fontsize=7, inline_spacing=2)
    fig.colorbar(cs, ax=ax, label="zonal wind (m/s); blue and red on separate scales", shrink=0.8,
                 ticks=[-25, -20, -15, -10, -5, 0, 100, 200, 300, 400, 500])
    ax.set_title("the product: temperature in contours every 5 K over the zonal wind", fontsize=10)
    ax = axes[1]
    D = T - on_isobars(sections["lindal"], plot_grid)
    limit = float(np.ceil(np.nanmax(np.abs(D))))
    cd = ax.contourf(lat_s, plot_grid / 100, D.T, levels=np.linspace(-limit, limit, 25), cmap="RdBu_r")
    fig.colorbar(cd, ax=ax, label="the product minus the Lindal-only section of hypothesis 4 (K)", shrink=0.8)
    ax.set_title("its difference from the Lindal-only section of hypothesis 4", fontsize=10)
    for ax in axes:
        for value in marks.values():
            ax.axvline(value, color="k", linewidth=0.7, linestyle="--")
        ax.axvline(PIONEER_DEG, color="k", linewidth=0.7, linestyle=":")
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1250, 0.21)
    fig.suptitle("SPEC_22 Step 1: the product's section. Vertical lines: the four Voyager profiles (dashed), Pioneer 11 (dotted).", fontsize=11)
    fig.savefig(FIG / "step22_1_section.png", dpi=110)
    plt.close(fig)

    # The lapse rate against both adiabats.
    x = np.log(plot_grid)
    slope = np.gradient(np.log(T), x, axis=1)
    kappa = {mode: np.array([MOLAR_GAS_CONSTANT / hc.mixture_cp(problem.composition, plot_grid, float(phi), np.where(np.isfinite(T[i]), T[i], 100.0), mode)
                             for i, phi in enumerate(lat_s)]) for mode in ("normal", "equilibrium")}
    margin = {mode: kappa[mode] - slope for mode in kappa}
    flagged = {mode: int(np.sum(margin[mode] < 0)) for mode in margin}
    fig, axes = plt.subplots(1, 2, figsize=(20, 8), sharey=True)
    for ax, mode in zip(axes, ("normal", "equilibrium")):
        cm = ax.contourf(lat_s, plot_grid / 100, margin[mode].T, levels=np.linspace(-0.1, 0.5, 25), cmap="viridis", extend="both")
        if flagged[mode]:
            ax.contourf(lat_s, plot_grid / 100, (margin[mode] < 0).T.astype(float), levels=[0.5, 1.5], colors=["red"])
        ax.contour(lat_s, plot_grid / 100, margin[mode].T, levels=[0.0], colors="red", linewidths=1.2)
        fig.colorbar(cm, ax=ax, label="kappa - d ln T / d ln p", shrink=0.8)
        ax.set_title(f"against the dry adiabat for {mode} hydrogen; superadiabatic in red ({flagged[mode]} points of {margin[mode].size})", fontsize=10)
        ax.set_xlabel("planetocentric latitude (deg)")
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].set_yscale("log")
    axes[0].set_ylim(1250, 0.21)
    fig.suptitle("SPEC_22 Step 1: the lapse rate of the product's section against both hydrogen adiabats", fontsize=11)
    fig.savefig(FIG / "step22_1_lapse_rate.png", dpi=110)
    plt.close(fig)
    worst_margin = {mode: (float(np.nanmin(margin[mode])),) + tuple(
        (float(lat_s[i]), float(plot_grid[j] / 100)) for i, j in [np.unravel_index(np.nanargmin(margin[mode]), margin[mode].shape)])[0] for mode in margin}
    lines.append("the lapse rate of the product's section, d ln T / d ln p on 160 levels against kappa: " + "; ".join(
        f"{mode} hydrogen, {flagged[mode]} superadiabatic points of {margin[mode].size}, the smallest margin {worst_margin[mode][0]:+.4f} at "
        f"{worst_margin[mode][1]:.1f} deg, {worst_margin[mode][2]:.0f} mbar" for mode in margin))
    summary["lapse"] = {mode: {"superadiabatic_points": flagged[mode], "smallest_margin": worst_margin[mode][0]} for mode in margin}
    T_l = on_isobars(sections["lindal"], plot_grid)
    slope_l = np.gradient(np.log(T_l), x, axis=1)
    for mode in ("normal", "equilibrium"):
        m_l = kappa[mode] - slope_l
        both_flag = int(np.sum((m_l < 0) & (margin[mode] < 0)))
        where = np.argwhere(margin[mode] < 0)
        lines.append(f"    {mode} hydrogen: the Lindal-only section of hypothesis 4 has {int(np.sum(m_l < 0))} such points, smallest margin "
                     f"{np.nanmin(m_l):+.4f}; {both_flag} are common to both"
                     + (f"; the product's lie between {lat_s[where[:, 0]].min():.1f} and {lat_s[where[:, 0]].max():.1f} deg, "
                        f"{plot_grid[where[:, 1]].min() / 100:.0f} and {plot_grid[where[:, 1]].max() / 100:.0f} mbar" if where.size else ""))
        summary["lapse"][mode]["lindal_only_points"] = int(np.sum(m_l < 0))

    # Density at 1 bar, 100 mbar and 10 mbar against latitude.
    at_d = np.array([1.0e5, 1.0e4, 1.0e3])
    fig, axes = plt.subplots(2, 3, figsize=(18, 9), sharex=True)
    dens = {k: on_isobars(sections[k], at_d, "density_kg_m3") for k in ("product", "lindal")}
    for j, level_p in enumerate(at_d):
        ax = axes[0, j]
        ax.plot(lat_s, dens["lindal"][:, j], color="C0", label="Lindal-only, hypothesis 4")
        ax.plot(lat_s, dens["product"][:, j], color="C3", label="the product")
        ax.set_title(f"{level_p / 100:.0f} mbar", fontsize=10)
        ax.set_ylabel("density (kg m-3)")
        ax = axes[1, j]
        ax.plot(lat_s, 100 * (dens["product"][:, j] / dens["lindal"][:, j] - 1), color="C3")
        ax.axhline(0.0, color="k", linewidth=0.5)
        ax.set_ylabel("the product over Lindal-only, minus 1 (percent)")
        ax.set_xlabel("planetocentric latitude (deg)")
        change = 100 * (dens["product"][:, j] / dens["lindal"][:, j] - 1)
        lines.append(f"density at {level_p / 100:.0f} mbar: the product {np.nanmin(dens['product'][:, j]):.4g} to {np.nanmax(dens['product'][:, j]):.4g} kg m-3 "
                     f"over latitude; against Lindal-only {np.nanmin(change):+.2f} to {np.nanmax(change):+.2f} percent")
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("SPEC_22 Step 1: density on isobars against latitude, the product and the Lindal-only section of hypothesis 4", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "step22_1_density.png", dpi=110)
    plt.close(fig)
    # The delivered wind at the four profile latitudes against the wind hypotheses (author, 12 November; not in SPEC_22).
    def wind_at(dataset, latitude_deg, name="u_total_ms"):
        lat_w = np.asarray(dataset["latitude_planetocentric_deg"].values, dtype="float64")
        values = np.asarray(dataset[name].values, dtype="float64")
        p_w = np.asarray(dataset["pressure_Pa"].values, dtype="float64")
        column = np.array([np.interp(latitude_deg, lat_w, values[:, j]) for j in range(p_w.size)])
        o = np.argsort(p_w)
        return p_w[o], column[o]

    hypotheses = {"the initial hypothesis (hypothesis 1, the IRIS shear on the cloud wind)": (xr.open_dataset("forward/lindal_iris_v_sl_ii_110/inputs/lindal_iris_v_sl_ii_110_wind.nc").load(), "C2", "-"),
                  "the fitted wind voyager_fit_1 (hypothesis 3)": (xr.open_dataset("fits/voyager_fit_1/voyager_fit_1_wind.nc").load(), "C1", "-"),
                  "the fitted wind voyager_fit_2 (hypothesis 4)": (rerun, "C0", "-")}
    if not args.no_swap:
        hypotheses["voyager_fit_2 refitted with 31.2 S as reference"] = (swap_wind, "C4", "--")
    lines.append("the delivered wind (the product's run, along the target's column) against the initial hypothesis and the fitted winds, m/s, at 730, 290, 110, 30, 10, "
                 "1, 0.3 mbar:")
    fig, axes = plt.subplots(2, 4, figsize=(20, 13), sharey=True, gridspec_kw={"height_ratios": [3, 2]})
    summary["wind"] = {}
    for column, name in enumerate(names):
        latitude_deg = float(marks[name])
        tree = xr.open_datatree(Path("forward") / f"{PRODUCT}_{PROFILES[name][0]}" / "output" / f"{PRODUCT}_{PROFILES[name][0]}_profile.nc")
        root = tree.to_dataset(inherit=False).load()
        tree.close()
        p_run = np.asarray(root["pressure_Pa"].values, dtype="float64")
        o = np.argsort(p_run)
        p_run, u_run = p_run[o], np.asarray(root["u_column_ms"].values, dtype="float64")[o]
        p4, u4 = wind_at(rerun, latitude_deg)
        _, sd4 = wind_at(rerun, latitude_deg, "u_total_uncertainty_ms")
        inside = (p4 >= 20.0) & (p4 <= 1.3e5)
        ax = axes[0, column]
        ax.fill_betweenx(p4[inside] / 100, (u4 - sd4)[inside], (u4 + sd4)[inside], color="C0", alpha=0.18, label="voyager_fit_2, posterior sd")
        curves = {}
        for label, (dataset, color, style) in hypotheses.items():
            pw, uw = wind_at(dataset, latitude_deg)
            keep_w = (pw >= 20.0) & (pw <= 1.3e5)
            curves[label] = np.interp(np.log(p_run), np.log(pw), uw)
            ax.plot(uw[keep_w], pw[keep_w] / 100, color=color, linestyle=style, linewidth=3.0 if color == "C0" else 1.2, label=label)
        ax.plot(u_run[::3], p_run[::3] / 100, "k.", markersize=3, label="delivered: the product's run (every third level)")
        ax.axvline(0.0, color="k", linewidth=0.4)
        # The axis follows the winds; the posterior sd, hundreds of m/s aloft, runs off it and is in the table.
        every = np.concatenate([u_run] + list(curves.values()))
        span = max(float(np.ptp(every)), 20.0)
        ax.set_xlim(float(every.min()) - 0.6 * span, float(every.max()) + 0.6 * span)
        ax.set_title(PROFILES[name][2], fontsize=10)
        ax.set_xlabel("zonal wind (m/s)")
        if column == 0:
            ax.legend(fontsize=7, loc="lower right")
        ax = axes[1, column]
        h4 = curves["the fitted wind voyager_fit_2 (hypothesis 4)"]
        sd_run = np.interp(np.log(p_run), np.log(p4), sd4)
        ax.fill_betweenx(p_run / 100, -sd_run, sd_run, color="C0", alpha=0.18)
        for label, (dataset, color, style) in hypotheses.items():
            if label != "the fitted wind voyager_fit_2 (hypothesis 4)":
                ax.plot(curves[label] - h4, p_run / 100, color=color, linestyle=style, linewidth=1.1)
        ax.plot(u_run[::3] - h4[::3], p_run[::3] / 100, "k.", markersize=3)
        ax.axvline(0.0, color="k", linewidth=0.4)
        differences = np.concatenate([values - h4 for values in curves.values()])
        reach = max(1.6 * float(np.max(np.abs(differences))), 10.0)
        ax.set_xlim(-reach, reach)
        ax.set_xlabel("minus the fitted wind voyager_fit_2 (m/s)")
        worst_wind = float(np.nanmax(np.abs(u_run - h4)))
        summary["wind"][name] = {"delivered": at_standard(p_run, u_run).tolist(), "delivered_minus_hypothesis_4_largest_ms": worst_wind,
                                 **{label: at_standard(p_run, values).tolist() for label, values in curves.items()},
                                 "posterior_sd": at_standard(p_run, sd_run).tolist()}
        lines.append(f"    {PROFILES[name][2]}: delivered " + row(at_standard(p_run, u_run), "{:+8.1f}") + f"   posterior sd of voyager_fit_2 "
                     + row(at_standard(p_run, sd_run), "{:7.1f}") + f"   delivered minus voyager_fit_2's file, largest {worst_wind:.2e} m/s")
        for label, values in curves.items():
            if label != "the fitted wind voyager_fit_2 (hypothesis 4)":
                lines.append(f"        {label:72s}" + row(at_standard(p_run, values), "{:+8.1f}") + "   minus voyager_fit_2 "
                             + row(at_standard(p_run, values - h4), "{:+8.1f}"))
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_22 Step 1: the delivered wind at the four Voyager latitudes (planetographic, planetocentric in parentheses) against "
                 "the initial hypothesis and the fitted winds. Above, absolute; below, minus voyager_fit_2 (band: its posterior sd).", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step22_1_wind.png", dpi=110)
    plt.close(fig)
    lines.append("figures: step22_1_profiles.png, step22_1_level_offset.png, step22_1_section.png, step22_1_lapse_rate.png, "
                 "step22_1_density.png, step22_1_wind.png, under reports/figures/")
    record(7, "for the author, absolute first: the four profiles, the level offset, the section and its difference, the lapse rate, "
              "the density", None, "\n".join(lines))

    bounded = [p for _, p in results if p is not None]
    say(f"{sum(bounded)} of {len(bounded)} bounded checks pass")
    (HERE / "acceptance.log").write_bytes(("\n".join(LINES) + "\n").encode("utf-8"))
    (HERE / "summary.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
