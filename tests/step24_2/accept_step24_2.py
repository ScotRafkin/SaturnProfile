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
#: The control, a transfer to the profile's own latitude under the paper's assumptions, comes first.
CASES = {"own": "none (the transfer's control)", "gravity_null": "gravity, Null et al. (1981)",
         "gravity_iess": "gravity, Iess et al. (2019)"}
TRANSFERS = {"rev123e_to_rev125i": ("rev125i", "null1981"), "rev123e_to_rev125e": ("rev125e", "null1981"),
             "rev123e_to_rev125i_iess": ("rev125i", "iess2019"), "rev123e_to_rev125e_iess": ("rev125e", "iess2019")}
#: The two mixtures as (set, hydrogen share by number): the paper's and the model's (voyager_fit_4's base run's).
MIXTURES = {"paper": ("schinder2011", 1 / 1.11), "model": ("lindal1985", 0.94)}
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
    lines3 = ["gravity: delivered under the changed harmonics minus delivered under the paper's (the closure run), at "
              "the same pressure, as a percentage of temperature, median (smallest to largest) over the profile's "
              "levels; and the change of pressure at the same radius, median. The first line of each profile is the "
              "transfer to its own latitude under the paper's assumptions, the control"]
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
            rows[f"dp_{case}_percent"] = dp
            rows[f"temperature_{case}_K"] = at_pressure(p1, T1, p0)
            summary["change"][profile][case] = {"median_percent": float(np.nanmedian(pct)), "min_percent": float(np.nanmin(pct)),
                                                "max_percent": float(np.nanmax(pct)), "median_dp_percent": float(np.nanmedian(dp)),
                                                "at_100_mbar_percent": float(pct[np.argmin(np.abs(p0 - 1e4))]),
                                                "at_1_mbar_percent": float(pct[np.argmin(np.abs(p0 - 1e2))])}
            s = summary["change"][profile][case]
            lines3.append(f"    {words:32s} dT/T {s['median_percent']:+.3f} ({s['min_percent']:+.3f} to {s['max_percent']:+.3f}) "
                          f"percent; at 1 mbar {s['at_1_mbar_percent']:+.3f}, at 100 mbar {s['at_100_mbar_percent']:+.3f}; "
                          f"dp/p at the same radius {s['median_dp_percent']:+.3f} percent")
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
    lines3 += ["composition: NOT A RUN. The model's composition cannot be built for these anchors with the tools as they "
               "are (REPORT_24_step2 section 5). By arithmetic from species_master.toml, for uniform mixtures without "
               "ammonia, T scales with m_bar and p with m_bar / R_bar at every level:",
               f"  m_bar {mean['paper'][0] * 1e3:.5f} to {mean['model'][0] * 1e3:.5f} g/mol, R_bar (STP, e6) "
               f"{mean['paper'][1]:.4f} to {mean['model'][1]:.4f}: dT/T {dT_c:+.3f} percent, dp/p {dp_c:+.3f} percent",
               "the two together: not shown, for the same reason"]
    record(3, "the change from their assumptions to the model's, per profile against pressure: gravity from runs; "
              "composition and the two together NOT MET by runs (the model's composition is refused), arithmetic only",
           False, "\n".join(lines3))
    record(4, "the closure at each profile's latitude, SPEC_03's measures and bins, against the traced profile's errors",
           ok4, "\n".join(lines4))

    # ---- 5. the base and target runs ---------------------------------------------------------------
    lines5, ok5 = ["transfers of Rev 123E's refractivity under the cloud wind with no shear and THE PAPER'S composition "
                   "(the model's is refused, as in check 3), so these are not yet the base and target runs; "
                   "the pressure identity is the run's own pressure_identity_residual, times T, in kelvins"], True
    summary["runs"] = {}
    delivered = {}
    for run, (target, harmonics) in TRANSFERS.items():
        root = product(run).to_dataset(inherit=False)
        p, T = root["pressure_Pa"].values, root["temperature_K"].values
        finite = all(bool(np.isfinite(root[v].values).all()) for v in ("pressure_Pa", "temperature_K", "radius_m",
                                                                         "geopotential_m2s2"))
        e = T * root["pressure_identity_residual"].values
        traced = closure[target]
        p_t = traced["pressure_tabulated_Pa"].values
        d = at_pressure(p, T, p_t) - traced["temperature_tabulated_K"].values
        delivered[run] = (p, T)
        ok5 = ok5 and finite and float(np.nanmax(np.abs(e))) < READING_K
        entry = {"levels": int(p.size), "finite": finite, "identity_max_K": float(np.nanmax(np.abs(e))),
                 "target_latitude_planetocentric_deg": float(root["latitude_planetocentric_deg"]),
                 "p_top_Pa": float(np.nanmin(p)), "p_bottom_Pa": float(np.nanmax(p)),
                 "minus_traced_rms_K": float(np.sqrt(np.nanmean(d ** 2))), "minus_traced_max_K": float(np.nanmax(np.abs(d)))}
        summary["runs"][run] = entry
        lines5.append(f"  {run:24s} to {PROFILES[target]} ({harmonics}): {entry['levels']} levels, "
                      f"{entry['p_top_Pa'] / 100:.3g} to {entry['p_bottom_Pa'] / 100:.4g} mbar, every value finite: {finite}; "
                      f"largest identity {entry['identity_max_K']:.2e} K; delivered minus {PROFILES[target]}'s traced "
                      f"profile RMS {entry['minus_traced_rms_K']:.2f} K, largest {entry['minus_traced_max_K']:.2f} K (reported)")
    for target, pair in (("rev125i", ("rev123e_to_rev125i", "rev123e_to_rev125i_iess")), ("rev125e", ("rev123e_to_rev125e", "rev123e_to_rev125e_iess"))):
        (p_a, T_a), (p_b, T_b) = delivered[pair[0]], delivered[pair[1]]
        d = at_pressure(p_b, T_b, p_a) - T_a
        summary["runs"][f"iess_minus_null_{target}"] = {"max_abs_K": float(np.nanmax(np.abs(d))), "median_K": float(np.nanmedian(d))}
        lines5.append(f"  Iess et al. (2019) minus Null et al. (1981) harmonics, to {PROFILES[target]}, at the same pressure: "
                      f"median {np.nanmedian(d):+.4f} K, largest {np.nanmax(np.abs(d)):.4f} K")
    lines5.append(f"the four transfers as run: complete, finite and the identity under {READING_K} K: {ok5}")
    record(5, "the transfers from the equatorial anchor complete with their pressure identity and nothing singular, "
              "under the paper's composition; the base and target runs under the model's composition NOT BUILT", False, "\n".join(lines5))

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
        top.plot(rows["temperature_gravity_null_K"], p, color="tab:green", linewidth=0.9, linestyle="--",
                 label="Null et al. (1981) harmonics")
        top.set_title(f"{name}, {side(where[profile][0])} ({side(where[profile][1])} planetocentric)")
        top.set_xlabel("temperature (K)")
        for case, color in (("gravity_null", "tab:green"), ("gravity_iess", "tab:red")):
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
    fig.suptitle("SPEC_24 Step 2: the Cassini radio profiles reduced again, and the change with the harmonics")
    fig.tight_layout()
    fig.savefig(FIGURES / "step24_2_assumptions.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 10), sharey=True)
    reference = closure["rev123e"]
    for column, (target, pair) in enumerate((("rev125i", ("rev123e_to_rev125i", "rev123e_to_rev125i_iess")),
                                             ("rev125e", ("rev123e_to_rev125e", "rev123e_to_rev125e_iess")))):
        top, bottom = axes[0, column], axes[1, column]
        traced = closure[target]
        p_t, T_t = traced["pressure_tabulated_Pa"].values, traced["temperature_tabulated_K"].values
        top.plot(reference["temperature_tabulated_K"].values, reference["pressure_tabulated_Pa"].values / 100, color="gray",
                 linewidth=1.0, label=f"Rev 123E traced, {side(where['rev123e'][0])}, the reference")
        top.plot(T_t, p_t / 100, color="black", linewidth=2.0, label=f"{PROFILES[target]} traced, {side(where[target][0])}")
        for run, color in zip(pair, ("tab:blue", "tab:red")):
            p, T = delivered[run]
            top.plot(T, p / 100, color=color, linewidth=1.0, label=f"{run}, delivered")
            bottom.plot(at_pressure(p, T, p_t) - T_t, p_t / 100, color=color, linewidth=1.0, label=f"{run} minus traced")
        top.set_title(f"to {PROFILES[target]}, {side(where[target][0])} ({side(where[target][1])} planetocentric)")
        top.set_xlabel("temperature (K)")
        bottom.axvline(0, color="gray", linewidth=0.6)
        bottom.set_xlabel("delivered minus traced (K)")
        for ax in (top, bottom):
            ax.set_yscale("log")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
    axes[0, 0].invert_yaxis()
    axes[0, 0].set_ylabel("pressure (mbar)")
    axes[1, 0].set_ylabel("pressure (mbar)")
    fig.suptitle("SPEC_24 Step 2: transfers from Rev 123E, cloud wind with no shear, the paper's composition")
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
