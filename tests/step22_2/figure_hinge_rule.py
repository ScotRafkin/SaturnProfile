"""SPEC_22 Step 2: the figure of the hinge rule's test, from `reports/step22_2/hinge_rule.npz`
(`tests/step22_2/check_hinge_rule.py`). Run from the repository root; writes
`reports/figures/step22_2_hinge_rule.png`.

Left, one column, the latitude of the largest excess: each layer's excess over the dry adiabat for normal hydrogen,
`d ln T / d ln p - kappa`, at the linearization, in the solve without the rows, and settled with the rows at two
hinge widths, with the band the outcome allows (no more than the tolerance past the adiabat). Right, the same excess
on latitude and pressure where the layers near the adiabat are: without the rows, settled, and the difference.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path("reports/step22_2")
TOLERANCE = 0.002


def main():
    k = np.load(HERE / "hinge_rule.npz")
    lat, nodes = k["latitudes_deg"], k["nodes_Pa"]
    centers = np.sqrt(nodes[:-1] * nodes[1:]) / 100.0
    z0, free, a, b = k["at_linearization_4"], k["without_rows_4"], k["settled_4"], k["settled_64"]
    i, _ = np.unravel_index(int(np.nanargmax(free)), free.shape)
    deep = (centers >= 300.0) & (centers <= 1300.0)
    north = lat >= 35.0

    fig = plt.figure(figsize=(17, 7.6))
    grid = fig.add_gridspec(1, 4, width_ratios=[1.25, 1, 1, 1], wspace=0.38, top=0.80)
    ax = fig.add_subplot(grid[0])
    ax.axvspan(-TOLERANCE, 0.0, color="0.85", label=f"within the tolerance, {TOLERANCE}")
    ax.axvline(0.0, color="k", lw=0.8)
    ax.plot(z0[i][deep], centers[deep], "o-", color="0.45", ms=3, lw=1, label="at the linearization (voyager_fit_2, final)")
    ax.plot(free[i][deep], centers[deep], "s-", color="tab:red", ms=3, lw=1, label="the solve without the rows")
    ax.plot(a[i][deep], centers[deep], "^-", color="tab:blue", ms=3, lw=1.2, label="settled, sigma = width = tolerance / 4")
    ax.plot(b[i][deep], centers[deep], "v--", color="tab:green", ms=3, lw=1, label="settled, tolerance / 64")
    ax.set_yscale("log")
    ax.set_ylim(1300, 300)
    ax.set_xlim(-0.045, 0.03)
    ax.set_xlabel("excess over the adiabat, d ln T / d ln p - kappa")
    ax.set_ylabel("pressure, mbar (layers of the wind grid)")
    ax.set_title(f"{lat[i]:.1f} deg planetocentric, the largest excess", fontsize=10)
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    ax.grid(alpha=0.3)

    edges_lat = np.concatenate([[lat[0] - 1.25], 0.5 * (lat[:-1] + lat[1:]), [lat[-1] + 1.25]])
    panels = (("the solve without the rows", free, 0.025), ("settled, tolerance / 4", a, 0.025),
              ("settled minus without:\nthe change the rows make", a - free, 0.025))
    for n, (title, values, limit) in enumerate(panels, start=1):
        ax = fig.add_subplot(grid[n])
        j = np.flatnonzero(north)
        kk = np.flatnonzero(deep)
        mesh = ax.pcolormesh(edges_lat[j[0]:j[-1] + 2], nodes[kk[0]:kk[-1] + 2] / 100.0, values[np.ix_(north, deep)].T,
                             cmap="RdBu_r", vmin=-limit, vmax=limit, shading="flat")
        if n < 3:
            over = values[np.ix_(north, deep)] > 0.0
            xs, ys = np.meshgrid(lat[north], centers[deep], indexing="ij")
            ax.plot(xs[over], ys[over], "k.", ms=3)
            ax.set_title(f"{title}\n{int(np.nansum(values > 0))} layers over (dots),\nlargest {np.nanmax(values):+.4f}", fontsize=9)
        else:
            ax.set_title(title, fontsize=9)
        ax.set_yscale("log")
        ax.set_ylim(1300, 300)
        ax.set_xlabel("latitude, deg planetocentric")
        fig.colorbar(mesh, ax=ax, orientation="horizontal", pad=0.13, label="d ln T / d ln p - kappa")
    fig.suptitle("SPEC_22 Step 2: the stability rows at every delivered latitude, tried on voyager_fit_2's final linearization "
                 "(linear prediction, no forward run). No layer is left over the adiabat;\nthe layers that were over come to rest "
                 "up to 0.015 past it at any hinge width, because the layers near the few that bind move with them.", fontsize=10, y=0.97)
    out = Path("reports/figures/step22_2_hinge_rule.png")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
