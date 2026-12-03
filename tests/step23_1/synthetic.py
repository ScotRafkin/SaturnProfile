"""SPEC_23 Step 1, acceptance 2: the synthetic test, before real data.

Run from the repository root: `python tests/step23_1/synthetic.py`. A known reference wind and shear, sampled as the
cloud bins and the radio targets are, with their errors; the reference wind recovered and compared with the truth.

- **The truth.** The shear is `voyager_fit_3`'s final state. The reference wind is the wind the fits have held
  until now, the source's curve with its gaps bridged and its poles filled, on the reference wind's basis: a wind
  with the real jets that is known in the gaps too.
- **The sampling.** One linearization at the truth, as a pass makes it (the spline reading, 2 points per layer),
  with the wind rows at the table's own 260 latitudes and errors (the table is read directly: the test needs no
  observation file). Every observation is the model's own value at the truth plus a draw of its error, the wind
  rows' level error among them. `DRAWS` draws, each solved by the solver as a pass solves it, without the one-sided
  rows, which are not observations.
- **The checks.** At the bins, the recovered reference wind against the truth in units of its posterior sd. Across
  the gaps (every node of the wind's latitude grid more than half a degree from a row), as REVIEW_23_step1 section 2
  item 1 words it: over the gap nodes and the draws, the RMS of (recovered minus truth) over the posterior sd no
  more than 1, and no more than 5 percent of values beyond two sd; the same in each of the three named gaps.

The control file is `voyager_fit_4`'s with its `[[wind]]` table left out, written beside the logs. Writes
`reports/step23_1/synthetic.log`, `synthetic.json`, `synthetic.npz` and `reports/figures/step23_1_synthetic.png`.
"""

import json
import pickle
import re
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from casspian.tools.voyager_clouds.curve import read_table
from casspian.tools.estimation import driver, solver
from casspian.tools.estimation.wind import WindData, WindsAtLevels

HERE = Path("reports/step23_1")
CONTROL = Path("fits/voyager_fit_4/voyager_fit_4.toml")
TABLE = Path("data_static/winds/vasavada_saturn_winds.txt")
RANGE_Pa = (5.0e4, 1.0e5)
POINTS, DRAWS, SEED = 2, 20, 2301


def main() -> int:
    out, summary = [], {}

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    HERE.mkdir(parents=True, exist_ok=True)
    text = CONTROL.read_text(encoding="utf-8")
    text, count = re.subn(r"(?ms)^\[\[wind\]\].*?(?=^\[)", "", text)
    assert count == 1
    control = HERE / "synthetic.toml"
    control.write_bytes(text.replace('name   = "voyager_fit_4"', 'name   = "step23_1_synthetic"').encode("utf-8"))
    problem = driver.read_control(control)
    basis = problem.basis
    lat_c = problem.lat
    lat_g = np.asarray(problem.wind["latitude_planetographic_deg"].values, dtype="float64")
    both = lambda c: f"{np.interp(c, lat_c, lat_g):+.1f} ({c:+.1f})"
    table = read_table(TABLE)
    rows_c = np.interp(table.latitude_deg, lat_g, lat_c)
    problem.winds = WindsAtLevels([WindData("synthetic cloud winds", rows_c, np.zeros(rows_c.size), table.u_rms_ms, RANGE_Pa)])
    kept = pickle.load(open("reports/step22_2/fit.pkl", "rb"))
    held = np.asarray(problem.wind["u_reference_ms"].values, dtype="float64")
    truth = np.concatenate([kept["state"], basis.project_reference(held, lat_c)])
    truth_wind = basis.reference_wind(truth, lat_c)
    say("SPEC_23 Step 1, acceptance 2: the synthetic test")
    say(f"  the state: {basis.size} shear coefficients and {basis.n_ref} of the reference wind (step "
        f"{180.0 / (basis.n_ref + 1):.2f} deg); the truth's reference wind against the held wind it is made from: within "
        f"{np.max(np.abs(truth_wind - held)):.1f} m/s, RMS {np.sqrt(np.mean((truth_wind - held) ** 2)):.2f} m/s")
    problem.tabulation.points = POINTS
    began = time.time()
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        driver.ensure_anchors(problem, pool, (POINTS,))
        current = driver.linearize(problem, truth, (HERE / "work_synthetic").resolve(), pool)
    linear = current.observed
    say(f"  one linearization at the truth, {POINTS} points per layer, the spline reading: {time.time() - began:.0f} s; "
        + ", ".join(f"{g} {int((linear.groups == g).sum())}" for g in dict.fromkeys(linear.groups.tolist())) + " rows")
    wind_rows = linear.groups == "synthetic cloud winds"
    assert np.allclose(linear.h[wind_rows] - linear.H[wind_rows] @ truth, 0.0, atol=1e-9), "the wind rows are not linear in the state"

    near = np.min(np.abs(lat_c[:, None] - rows_c[None, :]), axis=1)
    gap = (near > 0.5) & (np.abs(lat_c) < 90.0)
    E = np.hstack([np.zeros((lat_c.size, basis.size)), basis.ref_matrix(lat_c)])
    at_rows = np.hstack([np.zeros((rows_c.size, basis.size)), basis.ref_matrix(rows_c)])
    truth_rows = at_rows @ truth
    L = np.linalg.cholesky(linear.R)
    z_bins, z_gaps, ratios, kept_draws = [], [], {}, []
    for i in range(DRAWS):
        rng = np.random.default_rng([SEED, i])
        y = linear.h + L @ rng.standard_normal(linear.h.size)
        blocks = solver.Blocks(y, linear.h, linear.H, linear.R, linear.groups)
        sol = solver.linearized(problem.prior, truth, blocks)
        sd_rows = np.sqrt(np.maximum(solver.posterior_variance(problem.prior, sol, at_rows), 0.0))
        sd_grid = np.sqrt(np.maximum(solver.posterior_variance(problem.prior, sol, E), 0.0))
        est = E @ sol.state
        z_bins.append((at_rows @ sol.state - truth_rows) / sd_rows)
        z_gaps.append((est[gap] - truth_wind[gap]) / sd_grid[gap])
        kept_draws.append(est)
        for g, v in solver.consistency(blocks, sol).items():
            ratios.setdefault(g, []).append(v["ratio"])
    z_bins, z_gaps = np.array(z_bins), np.array(z_gaps)
    rms_bins = float(np.sqrt(np.mean(z_bins ** 2)))
    inside = float(np.mean(np.abs(z_gaps) <= 2.0))
    worst = np.unravel_index(int(np.argmax(np.abs(z_gaps))), z_gaps.shape)
    say(f"  {DRAWS} draws of every observation's error; {rows_c.size} bins, {int(gap.sum())} gap nodes of the wind's grid")
    say(f"  at the bins: (recovered - truth) / posterior sd, RMS over bins and draws {rms_bins:.3f}; within 1 sd "
        f"{np.mean(np.abs(z_bins) <= 1.0):.1%}, within 2 sd {np.mean(np.abs(z_bins) <= 2.0):.1%}; the posterior sd at the bins "
        f"median {np.median(sd_rows):.1f} m/s; the worst draw's RMS {np.sqrt(np.mean(z_bins ** 2, axis=1)).max():.3f}")
    say(f"  across the gaps: the truth inside 2 posterior sd at {inside:.1%} of the gap nodes over the draws; the largest "
        f"{np.abs(z_gaps).max():.2f} sd at {both(lat_c[gap][worst[1]])} in draw {worst[0]}; RMS {np.sqrt(np.mean(z_gaps ** 2)):.3f}; "
        f"draws with every gap node inside 2 sd: {int(np.all(np.abs(z_gaps) <= 2.0, axis=1).sum())} of {DRAWS}")
    named = {"all the gaps": (float(np.sqrt(np.mean(z_gaps ** 2))), 1.0 - inside)}
    for name, band in (("the ring shadow", gap & (lat_c > -9.0) & (lat_c < -1.5)), ("north of the last row", gap & (lat_c > rows_c.max())),
                       ("south of the first row", gap & (lat_c < rows_c.min()))):
        zz = z_gaps[:, band[gap]]
        named[name] = (float(np.sqrt(np.mean(zz ** 2))), float(np.mean(np.abs(zz) > 2.0)))
        say(f"    {name} ({int(band.sum())} nodes, posterior sd up to {sd_grid[band].max():.0f} m/s): largest {np.abs(zz).max():.2f} sd, "
            f"RMS {np.sqrt(np.mean(zz ** 2)):.2f}; recovered minus truth RMS "
            f"{np.sqrt(np.mean((np.array(kept_draws)[:, band] - truth_wind[band]) ** 2)):.1f} m/s")
    say("  each group's misfit over expected, mean over the draws: "
        + ", ".join(f"{g} {np.mean(v):.2f}" for g, v in ratios.items()))
    passed_bins, passed_gaps = rms_bins <= 1.0, all(rms <= 1.0 and beyond <= 0.05 for rms, beyond in named.values())
    say(f"  [{'PASS' if passed_bins else 'FAIL'}] the recovered reference wind within its posterior sd at the bins: RMS {rms_bins:.3f} against 1")
    say(f"  [{'PASS' if passed_gaps else 'FAIL'}] across the gaps, RMS of the normalized error against 1 and the share beyond two sd against 5 percent: "
        + "; ".join(f"{name} {rms:.3f}, {beyond:.1%}" for name, (rms, beyond) in named.items()))
    summary = {"rms_bins": rms_bins, "within_1sd_bins": float(np.mean(np.abs(z_bins) <= 1.0)), "gaps_inside_2sd": inside,
               "gaps_largest_sd": float(np.abs(z_gaps).max()), "gaps": {name: {"rms": rms, "beyond_2sd": beyond} for name, (rms, beyond) in named.items()}, "passed_bins": passed_bins, "passed_gaps": passed_gaps,
               "ratios": {g: float(np.mean(v)) for g, v in ratios.items()}, "draws": DRAWS, "gap_nodes": int(gap.sum())}

    fig, axes = plt.subplots(2, 1, figsize=(13, 9), sharex=True)
    for est in kept_draws:
        axes[0].plot(lat_g, est, color="C0", linewidth=0.4, alpha=0.5)
    axes[0].plot([], [], color="C0", linewidth=0.8, label=f"recovered, {DRAWS} draws")
    axes[0].plot(lat_g, truth_wind, color="k", linewidth=1.1, label="the truth")
    axes[0].fill_between(lat_g, truth_wind - 2 * sd_grid, truth_wind + 2 * sd_grid, color="0.6", alpha=0.3, linewidth=0,
                         label="the truth and 2 posterior sd (last draw's)")
    axes[0].set_ylabel("reference wind (m/s)")
    axes[0].set_title("SPEC_23 Step 1, the synthetic test: a known reference wind recovered from rows sampled as the cloud bins are")
    axes[0].legend(fontsize=8)
    for est in kept_draws:
        axes[1].plot(lat_g, est - truth_wind, color="C0", linewidth=0.4, alpha=0.5)
    axes[1].plot(lat_g, 2 * sd_grid, color="k", linewidth=0.9)
    axes[1].plot(lat_g, -2 * sd_grid, color="k", linewidth=0.9, label="2 posterior sd")
    axes[1].plot(np.interp(rows_c, lat_c, lat_g), np.zeros(rows_c.size), "|", color="C3", markersize=5, label="the bins' latitudes")
    axes[1].set_ylabel("recovered minus truth (m/s)")
    axes[1].set_xlabel("planetographic latitude (deg)")
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.3)
        ax.set_xlim(-90, 90)
    fig.tight_layout()
    fig.savefig("reports/figures/step23_1_synthetic.png", dpi=150)
    plt.close(fig)
    (HERE / "synthetic.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    (HERE / "synthetic.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    np.savez(HERE / "synthetic.npz", z_bins=z_bins, z_gaps=z_gaps, truth=truth_wind, recovered=np.array(kept_draws), sd=sd_grid)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
