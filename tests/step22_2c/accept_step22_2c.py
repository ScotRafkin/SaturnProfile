"""SPEC_22 Step 2c acceptance (v0.10 section 3b): the product of `voyager_fit_3` made again with the wind read as a
spline in `ln p`. Run from the repository root after `first_run.py`, `fit_runs_at_half.py` and
`build_step22_2c.py`:

    python tests/step22_2c/accept_step22_2c.py

It builds nothing. It runs Step 2's acceptance (`tests/step22_2/accept_step22_2.py`) on the product as it now is,
with this step's comparison runs and with closure against the fit's prediction taken to its limit, then adds what
Step 2c asks beside it: item 3's checks as reworded by REVIEW_22_step2c_stop, acceptance 2 under the spline reading,
and the product against the one made with the linear reading (kept by `first_run.py` under
`reports/step22_2c/linear/`). Writes `reports/step22_2c/acceptance.log`, `summary.json` and the figures
`reports/figures/step22_2c_*.png`.
"""

import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_2"))
import accept_step22_2 as base  # noqa: E402

HERE = Path("reports/step22_2c")
FIT = Path("fits/voyager_fit_3")
TOLERANCE_K, STEP_K = 0.2, 0.05
TOP_Pa = 20.0


def profile(path):
    with xr.open_dataset(path) as run:
        p = np.asarray(run["pressure_Pa"].values, dtype="float64")
        order = np.argsort(p)
        return {"p": p[order], "T": np.asarray(run["temperature_K"].values, dtype="float64")[order],
                "label": np.asarray(run["pressure_label_Pa"].values, dtype="float64")[order]}


def run_file(name):
    return f"forward/{name}/output/{name}_profile.nc"


def steps(run, p_ref, T_ref):
    """Delivered minus reference at the run's levels: its largest second difference over the triples of levels
    that are equally spaced in `ln p` (to a fifth of the spacing), its largest over every triple, and the count of
    triples left out, from 0.2 mbar down."""
    D = run["T"] - np.interp(np.log(run["label"]), np.log(p_ref), T_ref)
    h = np.diff(np.log(run["label"]))
    equal = np.abs(h[1:] / h[:-1] - 1.0) < 0.2
    inside = run["p"][1:-1] >= TOP_Pa
    s2 = np.abs(np.diff(D, 2))
    return float(s2[equal & inside].max()), float(s2[inside].max()), int((~equal & inside).sum())


def main() -> int:
    half = np.load(HERE / "fit_final_half.npz")
    base.RUNS, base.OUT, base.FIGURES, base.LABEL = "step22_2c", HERE, "step22_2c", "Step 2c (the wind read as a spline in ln p)"
    with xr.open_dataset(FIT / "voyager_fit_3_level.nc") as level:
        points = int(level.attrs["points_per_layer"])
    base.COARSE = {key[len(f"p{points // 2}_"):]: half[key] for key in half.files if key.startswith(f"p{points // 2}_")}
    base.main()
    s = base.SHARED
    say, record = base.say, base.record
    product, edges, centers, names, targets, kept = s["product"], s["edges"], s["centers"], s["names"], s["targets"], s["kept"]
    with xr.open_dataset(FIT / "voyager_fit_3_level.nc") as level:
        offset = np.full(centers.size, np.nan)
        offset[np.searchsorted(np.exp(edges), level["pressure_top_Pa"].values * (1 - 1e-9))] = level["level_offset_K"].values
    say()
    say("SPEC_22 Step 2c, beside Step 2's checks above. Its checks 2 to 5 are those of section 3b item 5; its check 2 is the "
        "fit's own test, made with the linear reading; its check 4 is closure against the fit's prediction at its limit.")
    for line in (HERE / "fit_runs_at_half.log").read_text(encoding="utf-8").splitlines():
        say("    " + line)

    with xr.open_dataset(FIT / "voyager_fit_3_reference_thermo.nc") as ref:
        order = np.argsort(ref["pressure_Pa"].values)
        p_ref = np.asarray(ref["pressure_Pa"].values, dtype="float64")[order]
        T_ref = np.asarray(ref["temperature_K"].values, dtype="float64")[order]

    # Item 3 as reworded: the spline run at 3.0 S against the linear reading's extrapolated limit.
    M = {(kind, n): base.means_on(**{k: v for k, v in profile(run_file(f"step22_2c_{kind}_p{n}_03s")).items() if k in ("p", "T")},
                                  edges=edges) for kind in ("spline", "linear") for n in (points // 2, points)}
    limit = 2.0 * M[("linear", points)] - M[("linear", points // 2)]
    mine = base.means_on(product["3.0 S"]["p"], product["3.0 S"]["T"], edges)
    d = mine - limit
    good = np.isfinite(d)
    band = good & (centers >= 100.0)
    k = int(np.nanargmax(np.where(band, np.abs(d), np.nan)))
    again = float(np.nanmax(np.abs(mine - M[("spline", points)])))
    record("2c-3a", f"item 3: layer means of the 3.0 S product within {base.CLOSURE_K} K of the linear reading's extrapolated limit "
                    f"(twice the linear run at {points} points per layer less the one at {points // 2})",
           float(np.max(np.abs(d[band]))) <= base.CLOSURE_K,
           f"largest {np.max(np.abs(d[band])):.4f} K at {centers[k] / 100:.1f} mbar to 1 mbar ({int(band.sum())} layers), RMS "
           f"{np.sqrt(np.mean(d[band] ** 2)):.4f} K; over all {int(good.sum())} layers {np.max(np.abs(d[good])):.4f} K\n"
           f"the product's 3.0 S run against first_run.py's spline run at {points} points per layer: largest difference {again:.1e} K")
    base.summary["spline_against_linear_limit_K"] = float(np.max(np.abs(d[band])))

    lines, worst = [], 0.0
    base.summary["second_difference"] = {}
    for name in names:
        tag = base.PROFILES[name][0]
        new = steps(profile(run_file(f"voyager_fit_3_product_{tag}")), p_ref, T_ref)
        old = steps(profile(HERE / "linear" / f"voyager_fit_3_product_{tag}_profile.nc"), p_ref, T_ref)
        worst = max(worst, new[0])
        base.summary["second_difference"][name] = {"spline_K": new[0], "linear_K": old[0], "spline_every_triple_K": new[1]}
        lines.append(f"{base.PROFILES[name][1]}: where the three levels are equally spaced, largest {new[0]:.4f} K (the linear reading "
                     f"{old[0]:.4f} K); over every triple {new[1]:.4f} K, {new[2]} triple(s) of unequal spacing left out")
    record("2c-3b", f"item 3: the second difference of (delivered minus reference) between adjacent levels under {STEP_K} K where the "
                    "three levels are equally spaced, from 0.2 mbar down, at the four latitudes", worst < STEP_K, "\n".join(lines))

    # Acceptance 2 under the spline: the product at n against n / 2 points per layer, at the three targets.
    lines, worst = [], 0.0
    for name in targets:
        tag = base.PROFILES[name][0]
        coarse = profile(run_file(f"step22_2c_spline_p{points // 2}_{tag}"))
        d = base.means_on(product[name]["p"], product[name]["T"], edges) - base.means_on(coarse["p"], coarse["T"], edges)
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        worst = max(worst, float(np.max(np.abs(d[good]))))
        lines.append(f"{base.PROFILES[name][1]}: {points} against {points // 2} points per layer, largest {np.max(np.abs(d[band])):.4f} K to "
                     f"1 mbar, {np.max(np.abs(d[good])):.4f} K over all {int(good.sum())} layers")
    record("2c-2", f"acceptance 2 for the product as delivered: its estimated truncation within {TOLERANCE_K} K at every target",
           worst <= TOLERANCE_K, "\n".join(lines))
    base.summary["truncation_spline_K"] = worst

    # Reported: closure without the limit, and the product against the one made with the linear reading.
    lines = ["closure against the fit's final runs as they are (Step 2's form; the runs carry the linear reading's truncation), "
             "the product's run minus (the final run's layer mean plus the offset), largest to 1 mbar: " + ", ".join(
                 f"{name} {np.nanmax(np.abs((base.means_on(product[name]['p'], product[name]['T'], edges) - kept['final_layer_means'][name] - offset)[centers >= 100.0])):.3f} K"
                 for name in targets),
             "the product against the one made with the linear reading, layer means, spline minus linear:"]
    base.summary["against_linear_product"] = {}
    for name in names:
        tag = base.PROFILES[name][0]
        old = profile(HERE / "linear" / f"voyager_fit_3_product_{tag}_profile.nc")
        d = base.means_on(product[name]["p"], product[name]["T"], edges) - base.means_on(old["p"], old["T"], edges)
        good = np.isfinite(d)
        band = good & (centers >= 100.0)
        k = int(np.nanargmax(np.where(band, np.abs(d), np.nan)))
        base.summary["against_linear_product"][name] = float(np.max(np.abs(d[band])))
        lines.append(f"    {base.PROFILES[name][1]}: largest {np.max(np.abs(d[band])):.4f} K at {centers[k] / 100:.1f} mbar to 1 mbar, RMS "
                     f"{np.sqrt(np.mean(d[band] ** 2)):.4f} K; over all {np.max(np.abs(d[good])):.4f} K")
    first = (HERE / "first_run.log").read_text(encoding="utf-8").splitlines()
    lines.append("the reading on the wind file and the tabulation test at 3.0 S (tests/step22_2c/first_run.py):")
    lines += ["    " + line.strip() for line in first if line.startswith("    ") and (
        "at every node against" in line or "outside the range" in line or "against 1:" in line or "rule would" in line)]
    record("2c-6", "reported: closure in Step 2's form; the product against the linear one; the reading; the tabulation test", None,
           "\n".join(lines))

    say()
    bounded = [(n, p) for n, p in base.results if p is not None]
    say(f"{sum(1 for _, p in bounded if p)} of {len(bounded)} bounded checks pass" + (
        "" if all(p for _, p in bounded) else "; failed: " + ", ".join(str(n) for n, p in bounded if not p)))
    (HERE / "acceptance.log").write_bytes(("\n".join(base.LINES) + "\n").encode("utf-8"))
    (HERE / "summary.json").write_bytes((json.dumps(base.summary, indent=1, default=float) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
