"""SPEC_24 Step 2, REVIEW_24_step2 item 4, report only: Rev 123E's traced points and bars from 0.9 to 1.38 bar
against the normal hydrogen adiabat.

The traced profile is the paper's, at the paper's pressures, so the adiabat is formed with the paper's composition
(`occul_data/schinder2011/rev123e_composition.nc`), the mixture `c_p` that `stability_margins` uses; the model's
composition and pure normal hydrogen are given beside it. The adiabat starts at the first traced level at or below
`TOP_MBAR` and runs down. Run from the repository root; writes `reports/step24_2/adiabat_rev123e.csv` and `.log`
and `reports/figures/step24_2_adiabat_rev123e.png`.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from casspian.lib import heat_capacity as hc

TOP_MBAR = 900.0
TRACE = Path("occul_data/schinder2011/rev123e.csv")
COMPOSITIONS = {"paper": Path("occul_data/schinder2011/rev123e_composition.nc"),
                "model": Path("data_static/composition/model_composition.nc")}
LATITUDE_DEG = 1.5
#: The reading error of the tracing, Step 1's report (K).
READING_K = 0.10
OUT = Path("reports/step24_2")
FIGURE = Path("reports/figures/step24_2_adiabat_rev123e.png")


def pure_h2_adiabat(T0, p0, p):
    """The adiabat of pure normal hydrogen through `(p0, T0)` at the pressures `p`, RK4 in ln p."""
    x = np.log(np.concatenate([[p0], p]))
    T = np.empty(x.size)
    T[0] = T0

    def rate(Ti):
        return Ti / hc.species_cp("H2", Ti, "normal")[0]

    for i in range(x.size - 1):
        h = x[i + 1] - x[i]
        k1 = rate(T[i])
        k2 = rate(T[i] + h * k1 / 2)
        k3 = rate(T[i] + h * k2 / 2)
        k4 = rate(T[i] + h * k3)
        T[i + 1] = T[i] + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return T[1:]


def main():
    body = [line for line in TRACE.read_text(encoding="utf-8").splitlines() if line and not line.startswith("#")]
    values = np.array([[float(v) if v else np.nan for v in line.split(",")] for line in body[1:]])
    table = {name: values[:, k] for k, name in enumerate(body[0].split(","))}
    keep = table["pressure_mbar"] >= TOP_MBAR
    p_mbar, T, bar = table["pressure_mbar"][keep], table["temperature_K"][keep], table["temperature_uncertainty_K"][keep]
    p = p_mbar * 100.0
    curves, kappas = {}, {}
    for name, path in COMPOSITIONS.items():
        tree = xr.open_datatree(path, engine="netcdf4").load()
        tree.close()
        curves[name] = np.array([T[0]] + [hc.adiabat(T[0], p[0], pi, tree, LATITUDE_DEG, "normal")[1][-1] for pi in p[1:]])
        kappas[name] = hc.MOLAR_GAS_CONSTANT / np.array([hc.mixture_cp(tree, pi, LATITUDE_DEG, Ti, "normal")[0] for pi, Ti in zip(p, T)])
    curves["pure_h2"] = np.concatenate([[T[0]], pure_h2_adiabat(T[0], p[0], p[1:])])
    kappas["pure_h2"] = 1.0 / hc.species_cp("H2", T, "normal")
    slope = np.diff(np.log(T)) / np.diff(np.log(p))
    rows = ["pressure_mbar,temperature_K,half_bar_K,adiabat_paper_K,adiabat_model_K,adiabat_pure_h2_K,"
            "traced_minus_adiabat_paper_K,kappa_paper,kappa_model,kappa_pure_h2,slope_to_next_level"]
    for i in range(p.size):
        rows.append(f"{p_mbar[i]:.2f},{T[i]:.2f},{bar[i]:.3f},{curves['paper'][i]:.3f},{curves['model'][i]:.3f},"
                    f"{curves['pure_h2'][i]:.3f},{T[i] - curves['paper'][i]:.3f},{kappas['paper'][i]:.4f},"
                    f"{kappas['model'][i]:.4f},{kappas['pure_h2'][i]:.4f},{slope[i] if i < slope.size else np.nan:.4f}")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "adiabat_rev123e.csv").write_bytes("\n".join(rows).encode("utf-8"))

    excess = T - curves["paper"]
    margin = 0.5 * (kappas["paper"][:-1] + kappas["paper"][1:]) - slope
    step = 0.5 * (T[:-1] + T[1:]) * np.diff(np.log(p))
    whole = np.log(T[-1] / T[0]) / np.log(p[-1] / p[0])
    drawn = np.isfinite(bar)
    lines = [f"Rev 123E traced, {p.size} levels from {p_mbar[0]:.1f} to {p_mbar[-1]:.1f} mbar, {T[0]:.2f} to {T[-1]:.2f} K",
             f"kappa = R / c_p at these levels: paper's mixture {kappas['paper'].min():.4f} to {kappas['paper'].max():.4f}; "
             f"model's {kappas['model'].min():.4f} to {kappas['model'].max():.4f}; pure normal hydrogen "
             f"{kappas['pure_h2'].min():.4f} to {kappas['pure_h2'].max():.4f}",
             f"d ln T / d ln p over the whole span {whole:.4f}; adjacent levels {slope.min():.4f} to {slope.max():.4f}, "
             f"median {np.median(slope):.4f}",
             f"margin of adjacent levels (paper's mixture): {margin.min():+.4f} to {margin.max():+.4f}, median "
             f"{np.median(margin):+.4f}; {int((margin < 0).sum())} of {margin.size} negative",
             f"a margin of 0.01 across one layer is {0.01 * np.median(step):.3f} K; the reading error of two levels in "
             f"quadrature, {READING_K * np.sqrt(2):.2f} K, is a margin of {READING_K * np.sqrt(2) / np.median(step):.3f}",
             f"traced minus adiabat (paper's mixture) from {p_mbar[0]:.0f} mbar: {excess.min():+.3f} to {excess.max():+.3f} K, "
             f"at the deepest level {excess[-1]:+.3f} K; against the model's {(T - curves['model'])[-1]:+.3f} K; against pure "
             f"normal hydrogen {(T - curves['pure_h2'])[-1]:+.3f} K",
             "drawn bars in the span (half a bar, K): " + ", ".join(f"{b:.3f} at {q:.0f} mbar" for q, b in zip(p_mbar[drawn], bar[drawn])),
             "negative layers: " + ", ".join(f"{np.sqrt(p_mbar[i] * p_mbar[i + 1]):.0f} mbar {margin[i]:+.4f} "
                                             f"({-margin[i] * step[i]:.3f} K)" for i in np.flatnonzero(margin < 0))]
    (OUT / "adiabat_rev123e.log").write_bytes("\n".join(lines).encode("utf-8"))
    print("\n".join(lines))

    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 6), sharey=True)
    left.plot(T, p_mbar, "k.", label="Rev 123E, traced")
    left.errorbar(T[drawn], p_mbar[drawn], xerr=bar[drawn], fmt="none", ecolor="k", capsize=4, label="drawn bar (half)")
    for name, style, label in (("paper", "C0-", "adiabat, the paper's mixture"), ("model", "C1--", "adiabat, the model's mixture"),
                               ("pure_h2", "C2:", "adiabat, pure normal hydrogen")):
        left.plot(curves[name], p_mbar, style, label=label)
        right.plot(T - curves[name], p_mbar, style, label=label)
    right.axvspan(-READING_K, READING_K, color="0.85", label="reading error")
    right.axvline(0.0, color="k", lw=0.5)
    left.set_yscale("log")
    left.invert_yaxis()
    left.set_xlabel("temperature (K)")
    left.set_ylabel("pressure (mbar)")
    right.set_xlabel("traced minus adiabat (K)")
    left.legend(fontsize=8)
    right.legend(fontsize=8)
    figure.suptitle(f"Rev 123E below {TOP_MBAR:.0f} mbar against the normal hydrogen adiabat from its {p_mbar[0]:.0f} mbar level")
    figure.tight_layout()
    figure.savefig(FIGURE, dpi=150)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
