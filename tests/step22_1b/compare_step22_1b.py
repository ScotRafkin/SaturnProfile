"""SPEC_22 Step 1b items 1 to 3 (REVIEW_22_step1 section 3): how a forward run depends on its anchor's tabulation.

Run from the repository root after `build_step22_1b.py`: `python tests/step22_1b/compare_step22_1b.py`.
Writes `reports/step22_1b/tabulation.log` and `tabulation.json`, and `reports/figures/step22_1b_tabulation.png`.
Everything is on layer means of `T` in `ln p` over the forward wind grid's layers, as Step 1's acceptance.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

from casspian.tools.wind.estimation.radio import layer_mean  # noqa: E402

HERE = Path("reports/step22_1b")
FIG = Path("reports/figures")
STANDARD_MBAR = np.array([730.0, 290.0, 110.0, 30.0, 10.0, 1.0, 0.3])
DECADES = {"1.3 bar to 100 mbar": (1.0e4, 1.3e5), "100 to 10 mbar": (1.0e3, 1.0e4), "10 to 1 mbar": (1.0e2, 1.0e3),
           "1 to 0.2 mbar": (2.0e1, 1.0e2)}
TAGS = {"03s": "3.0 S (2.4 S)", "74s": "74.2 S (71.1 S)"}
#: Points per layer -> run, for each family and target tag.
PRODUCT = {2: "voyager_fit_2_product_{tag}", 4: "step22_1b_lindal_reference_p4_{tag}", 8: "step22_1b_lindal_reference_p8_{tag}"}
SWAP = {2: "voyager_fit_2_reference_31s_product_{tag}", 4: "step22_1b_swap_reference_p4_{tag}", 8: "step22_1b_swap_reference_p8_{tag}"}
OWN = {4: "step22_1b_lindal_own_p4_{tag}", 8: "step22_1b_lindal_own_p8_{tag}"}
FULL = {"03s": "lindal_voyager_fit_2_03s", "74s": "lindal_voyager_fit_2_74s"}
SMOOTHED = "voyager_fit_2_product_smoothed_{tag}"
CLOSURE_K, MATERIAL_K = 0.1, 1.0
LINES, summary = [], {}


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def row(values, fmt="{:+8.3f}"):
    return "".join(fmt.format(v) for v in values)


def profile(run):
    tree = xr.open_datatree(Path("forward") / run / "output" / f"{run}_profile.nc")
    root = tree.to_dataset(inherit=False).load()
    tree.close()
    p = np.asarray(root["pressure_Pa"].values, dtype="float64")
    o = np.argsort(p)
    return {"p": p[o], "T": np.asarray(root["temperature_K"].values, dtype="float64")[o],
            "identity": float(np.nanmax(np.abs(root["pressure_identity_residual"].values))), "levels": int(p.size)}


def means(run, edges):
    r = profile(run)
    W, covered = layer_mean(np.log(r["p"]), edges)
    out = np.full(edges.size - 1, np.nan)
    out[covered] = W[covered] @ r["T"]
    return out, r


def describe(d, centers):
    good = np.isfinite(d)
    band = good & (centers >= 100.0)
    k = int(np.nanargmax(np.abs(np.where(band, d, np.nan))))
    per = "; ".join(f"{name} {np.sqrt(np.mean(d[good & (centers >= lo) & (centers <= hi)] ** 2)):.3f} "
                    f"({np.max(np.abs(d[good & (centers >= lo) & (centers <= hi)])):.3f})" for name, (lo, hi) in DECADES.items())
    text = (f"largest {np.max(np.abs(d[band])):.3f} K to 1 mbar at {centers[k] / 100:.2f} mbar, {np.max(np.abs(d[good])):.3f} K to 0.2 mbar; "
            f"RMS to 1 mbar {np.sqrt(np.mean(d[band] ** 2)):.3f} K; RMS (largest) per decade {per}; at 730, 290, 110, 30, 10, 1, 0.3 mbar "
            + row(np.interp(np.log(STANDARD_MBAR * 100), np.log(centers[good]), d[good])))
    return text, {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))), "largest_K": float(np.max(np.abs(d[good]))),
                  "rms_to_1mbar_K": float(np.sqrt(np.mean(d[band] ** 2))), "at_mbar": float(centers[k] / 100),
                  "layers_over_1K_to_1mbar": int(np.sum(np.abs(d[band]) > MATERIAL_K)), "layers_to_1mbar": int(band.sum())}


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    with xr.open_dataset("fits/voyager_fit_2/voyager_fit_2_level.nc") as level:
        edges_p = np.concatenate([level["pressure_top_Pa"].values, level["pressure_bottom_Pa"].values[-1:]])
        offset = np.asarray(level["level_offset_K"].values, dtype="float64")
    edges = np.log(edges_p)
    centers = np.sqrt(edges_p[:-1] * edges_p[1:])
    say("SPEC_22 Step 1b: how a forward run depends on its anchor's tabulation. Layer means of T, K; latitudes planetographic "
        "(planetocentric)")
    kept = {}

    say()
    say("1. The product's reference (smoothed, with the level offset) at 2, 4 and 8 points per layer of the wind grid")
    for label, family in (("voyager_fit_2, reference Lindal", PRODUCT), ("the swap, reference the Voyager 2 egress", SWAP)):
        for tag, where in TAGS.items():
            runs = {n: means(name.format(tag=tag), edges) for n, name in family.items()}
            kept[(label, tag)] = runs
            say(f"   {label}, to {where}: levels " + ", ".join(f"{n} per layer {r['levels']}" for n, (_, r) in runs.items())
                + "; the pressure identity, largest |p produced / p label - 1| " + ", ".join(f"{r['identity']:.2e}" for _, r in runs.values()))
            for a, b in ((4, 2), (8, 4), (8, 2)):
                text, numbers = describe(runs[a][0] - runs[b][0], centers)
                say(f"       {a} minus {b} per layer: {text}")
                summary[f"{label} | {tag} | {a}-{b}"] = numbers
            summary[f"{label} | {tag} | identity"] = {str(n): r["identity"] for n, (_, r) in runs.items()}

    say()
    say("2. Lindal's own profile, not smoothed and without the offset, tabulated more finely (linear in ln T against ln p "
        "between his rows, his own rows kept), against the run from his 66 levels")
    for tag, where in TAGS.items():
        full = means(FULL[tag], edges)
        own = {n: means(name.format(tag=tag), edges) for n, name in OWN.items()}
        kept[("own", tag)] = {66: full, **own}
        say(f"   to {where}: levels 66, " + ", ".join(f"{r['levels']}" for _, r in own.values()) + "; the pressure identity "
            + ", ".join(f"{r['identity']:.2e}" for _, r in (full, *own.values())))
        for name, d in ((f"4 per layer minus his 66 levels", own[4][0] - full[0]), ("8 minus 4 per layer", own[8][0] - own[4][0]),
                        ("8 per layer minus his 66 levels", own[8][0] - full[0])):
            text, numbers = describe(d, centers)
            say(f"       {name}: {text}")
            summary[f"own | {tag} | {name}"] = numbers
        point = np.interp(np.log(full[1]["p"]), np.log(own[8][1]["p"]), own[8][1]["T"]) - full[1]["T"]
        k = int(np.nanargmax(np.abs(point)))
        say(f"       at his own 66 levels, 8 per layer minus the 66-level run: largest {np.abs(point[k]):.3f} K at {full[1]['p'][k] / 100:.2f} mbar")
        summary[f"own | {tag} | at his levels"] = float(np.abs(point[k]))
        smoothed = means(SMOOTHED.format(tag=tag), edges)
        text, _ = describe(smoothed[0] - own[8][0], centers)
        say(f"       for the smoothing itself: the smoothed reference without the offset at 2 per layer (Step 1) minus his own at 8: {text}")

    say()
    say("3. Acceptance 2 and 4 again, with the product at 8 points per layer")
    for tag, where in TAGS.items():
        product = kept[("voyager_fit_2, reference Lindal", tag)]
        swap = kept[("the swap, reference the Voyager 2 egress", tag)]
        own = kept[("own", tag)]
        say(f"   {where}")
        for name, prediction in (("the 66-level run", own[66][0]), ("his own profile at 8 per layer", own[8][0])):
            for n in (2, 8):
                text, numbers = describe(product[n][0] - prediction - offset, centers)
                say(f"       closure, the product at {n} per layer minus ({name} plus the offset), bound {CLOSURE_K} K: {text}")
                summary[f"closure | {tag} | product {n} | {name}"] = numbers
        for n in (2, 4, 8):
            text, numbers = describe(swap[n][0] - product[n][0], centers)
            say(f"       the swap's product minus Lindal's, both at {n} per layer, bound {MATERIAL_K} K: {text}; layers over 1 K to 1 mbar "
                f"{numbers['layers_over_1K_to_1mbar']} of {numbers['layers_to_1mbar']}")
            summary[f"swap | {tag} | {n}"] = numbers

    say()
    say("4. The order of convergence, and the limit. If the error falls as 1 / (points per layer), 8 minus 4 is half of 4 minus 2 "
        "and the limit is 8 plus (8 minus 4)")

    def rms(d):
        good = np.isfinite(d) & (centers >= 100.0)
        return float(np.sqrt(np.mean(d[good] ** 2)))

    limits = {}
    for key, runs in kept.items():
        if 2 in runs:
            ratio = rms(runs[4][0] - runs[2][0]) / rms(runs[8][0] - runs[4][0])
            identity = runs[2][1]["identity"] / runs[8][1]["identity"]
        else:
            ratio, identity = float("nan"), runs[4][1]["identity"] / runs[8][1]["identity"]
        limit = 2.0 * runs[8][0] - runs[4][0]
        limits[key] = limit
        name = "Lindal's own profile" if key[0] == "own" else f"the product of {key[0]}"
        parts = []
        for n, (values, _) in runs.items():
            d = values - limit
            good = np.isfinite(d) & (centers >= 100.0)
            parts.append(f"{n if n != 66 else 'his 66 levels'}{' per layer' if n != 66 else ''} {np.max(np.abs(d[good])):.3f} K")
        say(f"   {name}, to {TAGS[key[1]]}: RMS of (4 minus 2) over RMS of (8 minus 4) {ratio:.2f}; the pressure identity falls by "
            f"{identity:.2f} from {'2' if 2 in runs else '4'} to 8 per layer; each run minus the limit, largest to 1 mbar: " + ", ".join(parts))
        summary[f"limit | {key[0]} | {key[1]}"] = {str(n): float(np.nanmax(np.abs((values - limit)[centers >= 100.0]))) for n, (values, _) in runs.items()}
    for tag, where in TAGS.items():
        product = limits[("voyager_fit_2, reference Lindal", tag)]
        text, numbers = describe(product - limits[("own", tag)] - offset, centers)
        say(f"   {where}, at the limit: closure, the product minus (his own profile plus the offset), bound {CLOSURE_K} K: {text}")
        summary[f"limit closure | {tag}"] = numbers
        text, numbers = describe(limits[("the swap, reference the Voyager 2 egress", tag)] - product, centers)
        say(f"   {where}, at the limit: the swap's product minus Lindal's, bound {MATERIAL_K} K: {text}; layers over 1 K to 1 mbar "
            f"{numbers['layers_over_1K_to_1mbar']} of {numbers['layers_to_1mbar']}")
        summary[f"limit swap | {tag}"] = numbers

    # The figure: absolute first, then the differences.
    fig, axes = plt.subplots(2, 4, figsize=(21, 13), sharey=True, gridspec_kw={"height_ratios": [1, 1]})
    for column, (tag, where) in enumerate(TAGS.items()):
        product = kept[("voyager_fit_2, reference Lindal", tag)]
        swap = kept[("the swap, reference the Voyager 2 egress", tag)]
        own = kept[("own", tag)]
        ax = axes[0, 2 * column]
        ax.plot(own[66][1]["T"], own[66][1]["p"] / 100, "k.-", linewidth=0.8, markersize=4, label="Lindal's 66 levels")
        ax.plot(own[8][1]["T"], own[8][1]["p"] / 100, color="C2", linewidth=1.0, label="his own profile, 8 per layer")
        ax.plot(product[2][1]["T"], product[2][1]["p"] / 100, color="C0", linewidth=1.0, label="the product, 2 per layer")
        ax.plot(product[8][1]["T"], product[8][1]["p"] / 100, color="C3", linewidth=1.0, label="the product, 8 per layer")
        ax.plot(swap[8][1]["T"], swap[8][1]["p"] / 100, color="C4", linewidth=1.0, linestyle="--", label="the swap's product, 8 per layer")
        ax.set_title(f"{where}: delivered temperature", fontsize=10)
        ax.set_xlabel("temperature (K)")
        ax.legend(fontsize=7)
        ax = axes[0, 2 * column + 1]
        ax.plot(product[4][0] - product[2][0], centers / 100, color="C0", label="the product, 4 minus 2 per layer")
        ax.plot(product[8][0] - product[4][0], centers / 100, color="C3", label="the product, 8 minus 4 per layer")
        ax.plot(own[4][0] - own[66][0], centers / 100, color="k", label="his own profile, 4 per layer minus 66 levels")
        ax.plot(own[8][0] - own[4][0], centers / 100, color="C2", label="his own profile, 8 minus 4 per layer")
        ax.set_title(f"{where}: successive tabulations, layer means", fontsize=10)
        ax.set_xlabel("K")
        ax.legend(fontsize=7)
        ax = axes[1, 2 * column]
        ax.plot(product[2][0] - own[66][0] - offset, centers / 100, color="C0", label="2 per layer, against the 66-level run (Step 1)")
        ax.plot(product[8][0] - own[66][0] - offset, centers / 100, color="C3", label="8 per layer, against the 66-level run")
        ax.plot(product[8][0] - own[8][0] - offset, centers / 100, color="C2", label="8 per layer, against his own profile at 8")
        for value in (-CLOSURE_K, CLOSURE_K):
            ax.axvline(value, color="0.5", linewidth=0.6, linestyle=":")
        ax.set_title(f"{where}: closure, the product minus the prediction", fontsize=10)
        ax.set_xlabel("K")
        ax.legend(fontsize=7)
        ax = axes[1, 2 * column + 1]
        ax.plot(swap[2][0] - product[2][0], centers / 100, color="C0", label="both at 2 per layer (Step 1)")
        ax.plot(swap[8][0] - product[8][0], centers / 100, color="C3", label="both at 8 per layer")
        for value in (-MATERIAL_K, MATERIAL_K):
            ax.axvline(value, color="0.5", linewidth=0.6, linestyle=":")
        ax.set_title(f"{where}: the swap's product minus Lindal's", fontsize=10)
        ax.set_xlabel("K")
        ax.legend(fontsize=7)
    for ax in (*axes[1], axes[0, 1], axes[0, 3]):
        ax.axvline(0.0, color="k", linewidth=0.4)
    for ax in (axes[0, 0], axes[0, 2]):
        ax.set_xlim(70, 150)
    for ax in axes[:, 0]:
        ax.set_ylabel("pressure (mbar)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_22 Step 1b: a forward run against its anchor's tabulation (latitudes planetographic, planetocentric in parentheses). "
                 "Above, absolute and successive tabulations; below, closure and the reference swap.", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIG / "step22_1b_tabulation.png", dpi=110)
    plt.close(fig)
    say()
    say("figure: reports/figures/step22_1b_tabulation.png")
    (HERE / "tabulation.log").write_bytes(("\n".join(LINES) + "\n").encode("utf-8"))
    (HERE / "tabulation.json").write_bytes((json.dumps(summary, indent=1) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
