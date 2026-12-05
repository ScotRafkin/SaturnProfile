"""Acceptance for SPEC_24 Step 2: the three Cassini radio profiles reduced, and the runs.

Reads the chain under `occul_data/schinder2011/` and the runs `tests/step24_2/build_runs.py` built under
`forward/`, and rebuilds Lindal's, Kliore's and the Voyager profiles' files in a copy (`unchanged.py`). Writes
under `reports/step24_2/`, and the figures under `reports/figures/`.

Latitudes are planetographic, with planetocentric in parentheses.

Run from the repository root: `python tests/step24_2/accept_step24_2.py [--skip-rebuild]`. `--skip-rebuild`
reads check 1 from the last `unchanged.json` instead of rebuilding (about three minutes).
"""

import json
import sys
import time
import tomllib
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).parent))
import unchanged  # noqa: E402

warnings.filterwarnings("ignore")

HERE = Path("reports/step24_2")
FIGURES = Path("reports/figures")
DATA = Path("occul_data/schinder2011")
PROFILES = {"rev123e": "Rev 123E", "rev125i": "Rev 125I", "rev125e": "Rev 125E"}
#: The reading error of the traced profiles (REPORT_24_step0), the round trip's bound.
READING_K = 0.10
#: SPEC_03 Step 4's bins, in Pa.
BINS = {"above 2 mbar": (0.0, 10.0 ** 2.3), "2 to 10 mbar": (10.0 ** 2.3, 1e3), "10 to 100 mbar": (1e3, 1e4),
        "below 100 mbar": (1e4, np.inf)}
#: Each case against the closure run. The control, a transfer to the profile's own latitude under the paper's
#: assumptions, comes first; the cases under the model's composition are transfers too.
CASES = {"own": "none (the transfer's control)", "own_gravity": "gravity", "composition": "composition",
         "model": "composition and gravity", "gravity_null": "gravity, in closure mode",
         "gravity_iess": "Iess et al. (2019), for size"}
#: The base and target runs, and the same transfers under the paper's composition for comparison.
TRANSFERS = {"cassini_base": ("rev125i", "the model's composition"), "cassini_base_125e": ("rev125e", "the model's composition"),
             "rev123e_to_rev125i": ("rev125i", "the paper's composition"), "rev123e_to_rev125e": ("rev125e", "the paper's composition")}
PAIRS = (("rev125i", ("cassini_base", "rev123e_to_rev125i")), ("rev125e", ("cassini_base_125e", "rev123e_to_rev125e")))
#: The two mixtures as (set, hydrogen share by number): the paper's and the model's without its ammonia.
MIXTURES = {"paper": ("schinder2011", 1 / 1.11), "model": ("lindal1985", 0.94)}
MODEL_COMPOSITION = Path("data_static/composition/model_composition.nc")
LINDAL_COMPOSITION = Path("occul_data/lindal/lindal_composition.nc")
#: Sayanagi's own table and the table made from it (SPEC_24 section 11d), with the paper's ellipsoid (km).
SAYANAGI_SOURCE = Path("docs/Cassini Epoch/Kunio Response/u_maxcorr_prof-vs-lat_1662cb2cl2.dat.pac")
SAYANAGI_TABLE = Path("data_static/winds/sayanagi2013_cb2_20100907.csv")
SAYANAGI_ELLIPSOID_KM = (60268.0, 54364.0)
SAYANAGI_NAVIGATION_MS = 3.8
results = []
summary = {}


def record(number, description, passed, detail):
    results.append((number, description, passed, detail))
    print(f"[{'PASS' if passed else 'FAIL'}] {number}. {description}")
    for line in str(detail).splitlines():
        print(f"        {line}")


def tree(path):
    handle = xr.open_datatree(path, engine="netcdf4").load()
    handle.close()
    return handle


def product(run):
    return tree(Path("forward") / run / "output" / f"{run}_profile.nc")


def labels(root):
    """Planetographic and planetocentric latitude of a run's product, in degrees."""
    centric = float(root["latitude_planetocentric_deg"])
    return centric + float(root["psi_deg"]), centric


def side(value):
    return f"{abs(value):.1f} {'N' if value >= 0 else 'S'}"


def at_pressure(p_from, value, p_to):
    """`value` on `p_from`, linear in ln p onto `p_to`; NaN outside."""
    order = np.argsort(p_from)
    out = np.interp(np.log(p_to), np.log(p_from[order]), value[order])
    out[(p_to < p_from.min()) | (p_to > p_from.max())] = np.nan
    return out


def main():
    HERE.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    started = time.time()

    # ---- 1. Lindal's and Kliore's answers unchanged ------------------------------------------------
    saved = HERE / "unchanged.json"
    if "--skip-rebuild" in sys.argv and saved.exists():
        kept = json.loads(saved.read_text(encoding="utf-8"))
        passed, lines = kept["passed"], kept["lines"] + [f"(read from {saved}, not rebuilt in this run)"]
    else:
        t0 = time.time()
        passed, lines = unchanged.run()
        lines = list(lines) + [f"rebuild and comparison: {time.time() - t0:.0f} s"]
        saved.write_bytes(json.dumps({"passed": bool(passed), "lines": lines}, indent=1).encode("utf-8"))
    record(1, "Lindal's and Kliore's answers unchanged: no registered file differs, and the changed shared tools "
              "rebuild their files equal in value", passed, "\n".join(lines))

    # ---- 2. the round trip, and 4. the closure ------------------------------------------------------
    closure, where = {}, {}
    lines2, lines4, ok2, ok4 = [f"delivered minus traced on the profile's own levels, under the paper's own composition, "
                                f"gravity, rotation and wind; bound {READING_K} K, the reading error"], [], True, True
    summary["round_trip"], summary["closure"] = {}, {}
    for profile, name in PROFILES.items():
        root = product(f"{profile}_closure").to_dataset(inherit=False)
        thermo = tree(DATA / f"{profile}_thermo.nc").to_dataset(inherit=False)
        closure[profile] = root
        where[profile] = labels(root)
        p_tab, T_tab = root["pressure_tabulated_Pa"].values, root["temperature_tabulated_K"].values
        dT = root["temperature_K"].values - T_tab
        r = root["pressure_Pa"].values / p_tab - 1.0
        sigma = at_pressure(thermo["pressure_Pa"].values, thermo["temperature_uncertainty_K"].values, p_tab)
        worst = float(np.nanmax(np.abs(dT)))
        ok2 &= worst <= READING_K
        summary["round_trip"][profile] = {"levels": int(dT.size), "max_abs_dT_K": worst,
                                          "rms_dT_K": float(np.sqrt(np.nanmean(dT ** 2))),
                                          "max_abs_r": float(np.nanmax(np.abs(r)))}
        lines2.append(f"  {name}, {side(where[profile][0])} ({side(where[profile][1])}): {dT.size} levels, largest |dT| "
                      f"{worst:.4f} K, RMS {np.sqrt(np.nanmean(dT ** 2)):.4f} K, largest |p / p_traced - 1| "
                      f"{np.nanmax(np.abs(r)):.2e}")
        identity = float(np.nanmax(np.abs((root["temperature_K"].values / T_tab - 1.0) - r)))
        inside = np.abs(dT) <= sigma
        ok4 &= bool(inside.all()) and float(root["boundary_pressure_Pa"]) == float(p_tab.min())
        lines4.append(f"  {name}, {side(where[profile][0])} ({side(where[profile][1])}); boundary at "
                      f"{float(root['boundary_pressure_Pa']) / 100:.4g} mbar, the profile's top; T and p residuals agree to "
                      f"{identity:.1e}")
        summary["closure"][profile] = {}
        for label, (lo, hi) in BINS.items():
            m = (p_tab >= lo) & (p_tab < hi)
            if not m.any():
                continue
            entry = {"levels": int(m.sum()), "max_abs_r": float(np.abs(r[m]).max()), "mean_r": float(r[m].mean()),
                     "max_abs_dT_K": float(np.abs(dT[m]).max()), "min_sigma_K": float(sigma[m].min()),
                     "max_dT_over_sigma": float((np.abs(dT[m]) / sigma[m]).max()), "inside": int(inside[m].sum())}
            summary["closure"][profile][label] = entry
            lines4.append(f"    {label:15s} {entry['levels']:3d} levels: max |r| {entry['max_abs_r']:.2e}, mean r "
                          f"{entry['mean_r']:+.2e}, max |dT| {entry['max_abs_dT_K']:.4f} K; smallest sigma_T "
                          f"{entry['min_sigma_K']:.3f} K, largest |dT| / sigma_T {entry['max_dT_over_sigma']:.3f}, "
                          f"{entry['inside']} inside")
    lines4.insert(0, "r = p / p_traced - 1 and dT = T - T_traced, in SPEC_03 Step 4's bins, against the profile's own "
                     "sigma_T of kind T (the drawn bars and the boundary term); pass: every level inside its sigma_T")
    record(2, "the round trip: each kind N reduced again under Schinder's own assumptions returns the traced profile "
              "within the reading error", ok2, "\n".join(lines2))

    # ---- 3. the change from their assumptions to the model's --------------------------------------
    lines3 = ["delivered under the changed assumption minus delivered under the paper's (the closure run), at the same "
              "pressure, as a percentage of temperature, median (smallest to largest) over the profile's levels; the "
              "change of pressure at the same radius, median; and for a transfer the smallest stability margin"]
    summary["change"] = {}
    changes = {}
    for profile, name in PROFILES.items():
        base = closure[profile]
        p0, T0 = base["pressure_Pa"].values, base["temperature_K"].values
        rows = {"pressure_mbar": p0 / 100.0, "temperature_paper_K": T0}
        summary["change"][profile] = {}
        lines3.append(f"  {name}:")
        for case, words in CASES.items():
            run = product(f"{profile}_{case}").to_dataset(inherit=False)
            p1, T1 = run["pressure_Pa"].values, run["temperature_K"].values
            pct = 100.0 * (at_pressure(p1, T1, p0) / T0 - 1.0)
            r1 = run["radius_m"].values
            dp = 100.0 * (np.exp(np.interp(base["radius_m"].values, r1[np.argsort(r1)], np.log(p1)[np.argsort(r1)])) / p0 - 1.0)
            rows[f"dT_{case}_percent"] = pct
            # The levels are the anchor's in every run, so the change at the same level is index by index.
            level = 100.0 * (T1 / T0 - 1.0)
            rows[f"dT_level_{case}_percent"] = level
            deep = p0 >= 1.0e4
            rows[f"dp_{case}_percent"] = dp
            rows[f"temperature_{case}_K"] = at_pressure(p1, T1, p0)
            summary["change"][profile][case] = {"median_percent": float(np.nanmedian(pct)), "min_percent": float(np.nanmin(pct)),
                                                "max_percent": float(np.nanmax(pct)), "median_dp_percent": float(np.nanmedian(dp)),
                                                "at_100_mbar_percent": float(pct[np.argmin(np.abs(p0 - 1e4))]),
                                                "at_1_mbar_percent": float(pct[np.argmin(np.abs(p0 - 1e2))]),
                                                "level_top_percent": float(level[np.argmin(p0)]),
                                                "level_1_mbar_percent": float(level[np.argmin(np.abs(p0 - 1e2))]),
                                                "level_10_mbar_percent": float(level[np.argmin(np.abs(p0 - 1e3))]),
                                                "level_deep_min_percent": float(level[deep].min()),
                                                "level_deep_max_percent": float(level[deep].max())}
            s = summary["change"][profile][case]
            margin = float(np.nanmin(run["stability_margin"].values)) if "datum_isobar_Pa" in run else None
            s["stability_margin_min"] = margin
            lines3.append(f"    {words:30s} dT/T {s['median_percent']:+.3f} ({s['min_percent']:+.3f} to {s['max_percent']:+.3f}) "
                          f"percent; at 1 mbar {s['at_1_mbar_percent']:+.3f}, at 100 mbar {s['at_100_mbar_percent']:+.3f}; "
                          f"dp/p at the same radius {s['median_dp_percent']:+.3f} percent"
                          + ("" if margin is None else f"; margin {margin:+.4f}"))
            lines3.append(f"    {'':30s} at the same level: top {s['level_top_percent']:+.3f}, 1 mbar {s['level_1_mbar_percent']:+.3f}, "
                          f"10 mbar {s['level_10_mbar_percent']:+.3f}, 100 mbar and deeper {s['level_deep_min_percent']:+.3f} to "
                          f"{s['level_deep_max_percent']:+.3f} percent")
        changes[profile] = rows
        names = list(rows)
        table = np.column_stack([rows[n] for n in names])
        text = ",".join(names) + "\n" + "\n".join(",".join(f"{v:.6g}" for v in row) for row in table) + "\n"
        (HERE / f"change_{profile}.csv").write_bytes(text.encode("utf-8"))
    lines3.append(f"every level in {HERE}/change_<profile>.csv")
    with open("data_static/species_master.toml", "rb") as handle:
        master = tomllib.load(handle)
    mean = {}
    for name, (species_set, h2) in MIXTURES.items():
        m_bar = h2 * master["molar_mass"]["H2"]["value"] + (1 - h2) * master["molar_mass"]["He"]["value"]
        R_bar = (h2 * master["refractivity"][species_set]["H2"]["refractivity_stp_e6"]
                 + (1 - h2) * master["refractivity"][species_set]["He"]["refractivity_stp_e6"])
        mean[name] = (m_bar, R_bar)
    dT_c = 100.0 * (mean["model"][0] / mean["paper"][0] - 1.0)
    dp_c = 100.0 * ((mean["model"][0] / mean["model"][1]) / (mean["paper"][0] / mean["paper"][1]) - 1.0)
    summary["change"]["composition_arithmetic"] = {"dT_percent": dT_c, "dp_percent": dp_c,
                                                   "m_bar_paper": mean["paper"][0], "m_bar_model": mean["model"][0],
                                                   "R_bar_stp_e6_paper": mean["paper"][1], "R_bar_stp_e6_model": mean["model"][1]}
    lines3 += ["by arithmetic from species_master.toml, for uniform mixtures without ammonia, T scales with m_bar and p "
               "with m_bar / R_bar at every level:",
               f"  m_bar {mean['paper'][0] * 1e3:.5f} to {mean['model'][0] * 1e3:.5f} g/mol, R_bar (STP, e6) "
               f"{mean['paper'][1]:.4f} to {mean['model'][1]:.4f}: dT/T {dT_c:+.3f} percent, dp/p {dp_c:+.3f} percent"]
    lines3.append("pass: at the same level, at 100 mbar and deeper, the composition cases within 0.05 of the arithmetic, "
                  "the gravity's 0.01 allowed for; and the top level's temperature held under the model's composition (rule "
                  "source_boundary_temperature, REVIEW_24_step2 item 1), within 0.001 percent")
    ok3 = all(abs(summary["change"][q][c][k] - dT_c) < 0.05 for q in PROFILES for c in ("composition", "model")
              for k in ("level_deep_min_percent", "level_deep_max_percent"))
    ok3 = ok3 and all(abs(summary["change"][q][c]["level_top_percent"]) < 1e-3 for q in PROFILES for c in ("composition", "model"))
    record(3, "the change from their assumptions to the model's, per profile against pressure: composition, gravity "
              "and the two together, from runs (composition expected near -3.5 percent, at the same level)", ok3, "\n".join(lines3))
    record(4, "the closure at each profile's latitude, SPEC_03's measures and bins, against the traced profile's errors",
           ok4, "\n".join(lines4))

    # ---- 5. the base and target runs ---------------------------------------------------------------
    lines5, ok5 = ["transfers of Rev 123E's refractivity under the cloud wind with no shear and the model's gravity; the "
                   "pressure identity is the run's own pressure_identity_residual, times T, in kelvins; the stability "
                   "margin is the run's own, its smallest value and where"], True
    summary["runs"] = {}
    delivered = {}
    for run, (target, mixture) in TRANSFERS.items():
        root = product(run).to_dataset(inherit=False)
        p, T = root["pressure_Pa"].values, root["temperature_K"].values
        finite = all(bool(np.isfinite(root[v].values).all()) for v in ("pressure_Pa", "temperature_K", "radius_m",
                                                                         "geopotential_m2s2"))
        e = T * root["pressure_identity_residual"].values
        # Like with like: the target under the same composition, its own anchor at its own latitude.
        own = product(f"{target}_model").to_dataset(inherit=False) if run.startswith("cassini") else closure[target]
        p_t = own["pressure_Pa"].values
        d = at_pressure(p, T, p_t) - own["temperature_K"].values
        delivered[run] = (p, T)
        if run.startswith("cassini"):
            ok5 = ok5 and finite and float(np.nanmax(np.abs(e))) < READING_K
        margin = root["stability_margin"].values
        worst = int(np.nanargmin(margin))
        entry = {"levels": int(p.size), "finite": finite, "identity_max_K": float(np.nanmax(np.abs(e))),
                 "target_latitude_planetocentric_deg": float(root["latitude_planetocentric_deg"]),
                 "p_top_Pa": float(np.nanmin(p)), "p_bottom_Pa": float(np.nanmax(p)),
                 "boundary_pressure_Pa": float(root["boundary_pressure_Pa"]), "top_temperature_K": float(T[np.argmin(p)]),
                 "identity_levels_above_1e-6_K": int(np.sum(np.abs(e) > 1e-6)),
                 "stability_margin_min": float(margin[worst]), "stability_margin_min_at_Pa": float(p[worst]),
                 "stability_margin_negative_levels": int(np.sum(margin < 0)),
                 "u_column_ms": [float(np.nanmin(root["u_column_ms"].values)), float(np.nanmax(root["u_column_ms"].values))],
                 "minus_traced_rms_K": float(np.sqrt(np.nanmean(d ** 2))), "minus_traced_max_K": float(np.nanmax(np.abs(d)))}
        summary["runs"][run] = entry
        lines5.append(f"  {run:20s} to {PROFILES[target]}, {mixture}: {entry['levels']} levels, "
                      f"{entry['p_top_Pa'] / 100:.3g} to {entry['p_bottom_Pa'] / 100:.4g} mbar, every value finite: {finite}; "
                      f"boundary {entry['boundary_pressure_Pa']:.5f} Pa, top level {entry['top_temperature_K']:.3f} K; "
                      f"largest identity {entry['identity_max_K']:.2e} K, {entry['identity_levels_above_1e-6_K']} levels above "
                      f"1e-6 K; stability margin smallest "
                      f"{entry['stability_margin_min']:+.4f} at {entry['stability_margin_min_at_Pa'] / 100:.3g} mbar, "
                      f"{entry['stability_margin_negative_levels']} levels negative, column wind "
                      f"{entry['u_column_ms'][0]:.1f} m/s; delivered minus {PROFILES[target]}'s own anchor under the same composition RMS "
                      f"{entry['minus_traced_rms_K']:.2f} K, largest {entry['minus_traced_max_K']:.2f} K (reported)")
    for target, pair in PAIRS:
        (p_a, T_a), (p_b, T_b) = delivered[pair[0]], delivered[pair[1]]
        d = 100.0 * (at_pressure(p_a, T_a, p_b) / T_b - 1.0)
        summary["runs"][f"model_minus_paper_composition_{target}"] = {"median_percent": float(np.nanmedian(d)),
                                                                      "min_percent": float(np.nanmin(d)), "max_percent": float(np.nanmax(d))}
        lines5.append(f"  the model's composition minus the paper's, to {PROFILES[target]}, at the same pressure: median "
                      f"{np.nanmedian(d):+.3f} percent ({np.nanmin(d):+.3f} to {np.nanmax(d):+.3f})")
    record(5, "the base run and the two target runs under the model's composition complete with their pressure identity; "
              "nothing singular at the equatorial anchor", ok5, "\n".join(lines5))

    # ---- 6. every existing transfer run under the changed transfer.place ----------------------------
    saved = HERE / "transfers_unchanged.json"
    kept = json.loads(saved.read_text(encoding="utf-8")) if saved.exists() else {"passed": False, "lines": [f"{saved} is missing"]}
    record(6, "every existing transfer run made again under the changed transfer.place, equal in every value (SPEC_24 "
              "section 11b item 1; made by transfers_unchanged.py)", kept["passed"], "\n".join(kept["lines"]))

    # ---- 7. the model's composition at Lindal's levels ---------------------------------------------
    model, lindal = unchanged.nodes(MODEL_COMPOSITION), unchanged.nodes(LINDAL_COMPOSITION)
    p_m, p_l = model["/"]["pressure_Pa"].values, lindal["/"]["pressure_Pa"].values
    at = np.searchsorted(p_m, p_l)
    count, differ = 0, []
    for group in lindal:
        for variable in lindal[group].variables:
            x, y = model[group][variable].values, lindal[group][variable].values
            x = x[at] if "level" in lindal[group][variable].dims else x
            count += 1
            if not (np.array_equal(x, y, equal_nan=True) if y.dtype.kind == "f" else np.array_equal(x, y)):
                differ.append(f"{group} {variable}")
    added = np.setdiff1d(p_m, p_l)
    ammonia = model["/"]["x_NH3"].values[:, 0]
    record(7, "the model's composition at Lindal's 66 levels equal in every value to his composition file", not differ and p_l.size == 66,
           f"{p_m.size} levels, {p_l.size} of them his; {count} variables compared at his levels, {len(differ)} differ"
           + (": " + ", ".join(differ) if differ else "") + f"\nadded levels {', '.join(f'{v:g}' for v in added)} Pa, ammonia there "
           + ", ".join(f"{ammonia[np.searchsorted(p_m, v)] * 1e6:.1f} ppm" for v in added)
           + f"; hydrogen and helium the same split at every level")

    # ---- 8. Sayanagi's table against his file -------------------------------------------------------
    source = np.loadtxt(SAYANAGI_SOURCE)
    made = np.loadtxt(SAYANAGI_TABLE, delimiter=",", comments="#", skiprows=sum(
        1 for line in SAYANAGI_TABLE.read_text(encoding="utf-8").splitlines() if line.startswith("#")) + 1)
    a, b = SAYANAGI_ELLIPSOID_KM
    centric = np.degrees(np.arctan(np.tan(np.radians(made[:, 0])) * (b / a) ** 2))
    grid = np.arange(30, 141) * 0.5
    nearest = np.array([np.abs(source[:, 0] - g).min() for g in grid])
    in_file = grid[nearest < 0.02]
    row = np.array([int(np.argmin(np.abs(source[:, 0] - c))) for c in centric])
    on_grid = np.abs(centric - np.round(centric * 2) / 2).max()
    off = np.abs(source[row, 0] - centric).max()
    equal = bool(np.array_equal(source[row, 1], made[:, 1]))
    dropped = np.setdiff1d(in_file, np.round(centric * 2) / 2)
    error = made[:, 2]
    near = (centric >= 39.4) & (centric <= 42.1)
    ok8 = (equal and on_grid < 1e-3 and off < 0.02 and np.isin(np.round(centric * 2) / 2, in_file).all()
           and bool((error > SAYANAGI_NAVIGATION_MS).all()) and np.unique(row).size == row.size)
    summary["sayanagi"] = {"grid_points": int(grid.size), "in_file": int(in_file.size), "no_width": dropped.tolist(),
                           "rows": int(made.shape[0]), "error_median_ms": float(np.median(error)),
                           "error_min_ms": float(error.min()), "error_max_ms": float(error.max())}
    record(8, "Sayanagi's table against his file: every row's wind equal in value to the file's at that latitude, rows "
              "only where the file has one and a width was found (SPEC_24 section 11d item 5)", ok8,
           f"{grid.size} latitudes from 15 to 70 N every 0.5 deg (planetocentric); {in_file.size} have a row in his file, "
           f"{grid.size - in_file.size} fall in its gaps; {dropped.size} dropped for no width ("
           + ", ".join(f"{v:.1f} N" for v in dropped) + f"); {made.shape[0]} rows written\n"
           f"wind equal in value at every row: {equal}; latitude back to planetocentric within {on_grid:.1e} deg of the grid "
           f"(three decimals written) and {off:.3f} deg of his row\n"
           f"error, FWHM / 2.355 with {SAYANAGI_NAVIGATION_MS} m/s in quadrature: median {np.median(error):.1f} m/s, "
           f"{error.min():.1f} to {error.max():.1f}; from 39.5 to 42 N: " + ", ".join(f"{v:.1f}" for v in error[near])
           + " m/s (his own estimate near 40 N: 20 to 30)\n"
           f"the widths over Fig. 14b, for the author: {FIGURES}/step24_2_sayanagi2013_fig14b_widths.png")

    # ---- figures: absolute profiles first, then the differences ------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(13, 10), sharey=True)
    for column, (profile, name) in enumerate(PROFILES.items()):
        rows = changes[profile]
        p = rows["pressure_mbar"]
        top, bottom = axes[0, column], axes[1, column]
        tab = closure[profile]
        top.plot(tab["temperature_tabulated_K"].values, tab["pressure_tabulated_Pa"].values / 100, color="black", linewidth=2.2,
                 label="traced (Schinder et al. 2011)")
        top.plot(rows["temperature_paper_K"], p, color="tab:orange", linewidth=0.9, label="reduced again, the paper's assumptions")
        top.plot(rows["temperature_model_K"], p, color="tab:blue", linewidth=1.1, label="the model's composition and gravity")
        top.set_title(f"{name}, {side(where[profile][0])} ({side(where[profile][1])} planetocentric)")
        top.set_xlabel("temperature (K)")
        for case, color in (("composition", "tab:blue"), ("own_gravity", "tab:green"), ("model", "black")):
            bottom.plot(rows[f"dT_{case}_percent"], p, color=color, linewidth=1.1, label=CASES[case])
        bottom.axvline(0, color="gray", linewidth=0.6)
        bottom.set_xlabel("change of temperature at the same pressure (percent)")
        for ax in (top, bottom):
            ax.set_yscale("log")
            ax.grid(alpha=0.3)
    axes[0, 0].invert_yaxis()
    axes[0, 0].set_ylabel("pressure (mbar)")
    axes[1, 0].set_ylabel("pressure (mbar)")
    axes[0, 0].legend(fontsize=8)
    axes[1, 0].legend(fontsize=8)
    fig.suptitle("SPEC_24 Step 2: the Cassini radio profiles under the paper's assumptions and the model's")
    fig.tight_layout()
    fig.savefig(FIGURES / "step24_2_assumptions.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 10), sharey=True)
    reference = product("rev123e_model").to_dataset(inherit=False)
    for column, (target, pair) in enumerate(PAIRS):
        top, bottom = axes[0, column], axes[1, column]
        own = product(f"{target}_model").to_dataset(inherit=False)
        p_t, T_t = own["pressure_Pa"].values, own["temperature_K"].values
        top.plot(reference["temperature_K"].values, reference["pressure_Pa"].values / 100, color="gray",
                 linewidth=1.0, label=f"Rev 123E at its own latitude, {side(where['rev123e'][0])}, the reference")
        top.plot(T_t, p_t / 100, color="black", linewidth=2.0, label=f"{PROFILES[target]} at its own latitude, {side(where[target][0])}")
        pair = pair[:1]
        for run, color in zip(pair, ("tab:blue", "tab:red")):
            p, T = delivered[run]
            top.plot(T, p / 100, color=color, linewidth=1.0, label=f"{run}, delivered")
            bottom.plot(at_pressure(p, T, p_t) - T_t, p_t / 100, color=color, linewidth=1.0, label=f"{run} minus {PROFILES[target]}'s own")
        top.set_title(f"to {PROFILES[target]}, {side(where[target][0])} ({side(where[target][1])} planetocentric)")
        top.set_xlabel("temperature (K)")
        bottom.axvline(0, color="gray", linewidth=0.6)
        bottom.set_xlabel("delivered at the target minus the target's own anchor (K)")
        for ax in (top, bottom):
            ax.set_yscale("log")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
    axes[0, 0].invert_yaxis()
    axes[0, 0].set_ylabel("pressure (mbar)")
    axes[1, 0].set_ylabel("pressure (mbar)")
    fig.suptitle("SPEC_24 Step 2: the base and target runs from Rev 123E, cloud wind with no shear, the model's composition and gravity")
    fig.tight_layout()
    fig.savefig(FIGURES / "step24_2_runs.png", dpi=150)
    plt.close(fig)

    # ---- the log -----------------------------------------------------------------------------------
    passed = sum(1 for _, _, ok, _ in results if ok)
    out = [f"SPEC_24 Step 2 acceptance: {passed} of {len(results)} passed", ""]
    for number, description, ok, detail in sorted(results):
        out.append(f"[{'PASS' if ok else 'FAIL'}] {number}. {description}")
        out += [f"        {line}" for line in str(detail).splitlines()]
        out.append("")
    out.append(f"figures: {FIGURES}/step24_2_assumptions.png, {FIGURES}/step24_2_runs.png")
    out.append(f"elapsed {time.time() - started:.0f} s")
    (HERE / "acceptance.log").write_bytes("\n".join(out).encode("utf-8"))
    (HERE / "summary.json").write_bytes(json.dumps(summary, indent=1).encode("utf-8"))
    print(f"{passed} of {len(results)} passed; log {HERE}/acceptance.log")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
