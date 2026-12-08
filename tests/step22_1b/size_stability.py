"""SPEC_22 Step 1b item 4 (REVIEW_22_step1 section 6 item 3, section 7): the stability change sized, not built.

Run from the repository root after Step 1's acceptance script (it reads `reports/step22_1/final.pkl`):
`python tests/step22_1b/size_stability.py`. No change to the forward model or the fit.

The ruled change: the fit's one-sided stability rows at every latitude the product delivers, strict against the
dry adiabat for normal hydrogen, acting on the shear only, the level offset read off afterwards. Here:
* the rows are formed at the 71 latitudes of the product's section (`sections/voyager_fit_2_product`), one per
  layer of the forward wind grid, with the softened hinge and the sigma and width of the fit's control file;
* `z = d ln T / d ln p - kappa`, with no allowance for the reference's own excess;
* each row's operator is the fit's own, `int w Delta s dphi` along the isobar from the reference with the shear
  as the forward run sees it, the temperature on the path the section's;
* a linear estimate: from the final linearization of `voyager_fit_2`, the solve is repeated with these rows
  added, the hinge relinearized each time on the linear prediction, until no layer's state changes.
Also: the cost of a solve of that size; how well the fit's basis holds a wind built by hand (hypothesis 1); and
the same strict count for hypothesis 1's own section, where it exists.
"""

from __future__ import annotations

import json
import pickle
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr
from scipy.linalg import cho_solve
from scipy.special import expit

from casspian.lib import heat_capacity as hc
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.tools.estimation import driver, solver
from casspian.tools.estimation.gradient import Systematic
from casspian.tools.estimation.radio import path_integral
from casspian.tools.estimation.stability import GROUP as STABILITY, _at_nodes

HERE = Path("reports/step22_1b")
CONTROL = Path("fits/voyager_fit_2/voyager_fit_2.toml")
SECTION = Path("sections/voyager_fit_2_product/voyager_fit_2_product_section.nc")
FIELD = "stability, every latitude"
LINES = []


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def strict_margins(section, edges_Pa, composition):
    """`z = d ln T / d ln p - kappa` (normal hydrogen) for every latitude and layer of `edges_Pa` the section's
    levels span: `(z, lnT at nodes, weights)` with NaN where a layer is not covered."""
    lat = np.asarray(section["latitude_planetocentric_deg"].values, dtype="float64")
    x = np.log(edges_Pa)
    z = np.full((lat.size, edges_Pa.size - 1), np.nan)
    kept = []
    for i in range(lat.size):
        p = np.asarray(section["pressure_Pa"].values[i], dtype="float64")
        T = np.asarray(section["temperature_K"].values[i], dtype="float64")
        order = np.argsort(p)
        p, T = p[order], T[order]
        inside = (edges_Pa >= p[0]) & (edges_Pa <= p[-1])
        nodes = edges_Pa[inside]
        lnT, W = _at_nodes(p, np.log(T), nodes)
        slope = np.diff(lnT) / np.diff(np.log(nodes))
        mid_p, mid_T = np.sqrt(nodes[:-1] * nodes[1:]), np.exp(0.5 * (lnT[:-1] + lnT[1:]))
        kappa = MOLAR_GAS_CONSTANT / hc.mixture_cp(composition, mid_p, float(lat[i]), mid_T, "normal")
        first = int(np.flatnonzero(inside)[0])
        z[i, first:first + slope.size] = slope - kappa
        kept.append((order, W, first, slope.size))
    return z, kept


def main():
    HERE.mkdir(parents=True, exist_ok=True)
    kept = pickle.load(open("reports/step22_1/final.pkl", "rb"))
    start = time.time()
    problem = driver.read_control(CONTROL)
    say(f"SPEC_22 Step 1b item 4: the stability rows at every latitude, sized from voyager_fit_2's final linearization")
    say(f"reading the control file and building the prior: {time.time() - start:.0f} s")
    # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
    # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
    problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], kept["sizes"].values())))
    problem.radio.layer_block(kept["delivered"], problem.pressure)
    fit = SimpleNamespace(state=kept["state"], final=SimpleNamespace(blocks=kept["blocks"], shared=kept["shared"],
                                                                     reference_term=problem.radio.reference_term))
    level = driver.level_offset(problem, fit)
    weighted, base = level["weighted"], level["solution"]
    state = np.asarray(kept["state"], dtype="float64")
    sigma, width = problem.stability.sigma, problem.stability.width

    with xr.open_dataset(SECTION) as handle:
        section = handle.load()
    lat_s = np.asarray(section["latitude_planetocentric_deg"].values, dtype="float64")
    labels = np.asarray(section["pressure_label_Pa"].values, dtype="float64")
    with xr.open_dataset(problem.directory / f"{problem.name}_level.nc") as handle:
        edges = np.concatenate([handle["pressure_top_Pa"].values, handle["pressure_bottom_Pa"].values[-1:]])
    z0, rows_of = strict_margins(section, edges, problem.composition)
    covered = np.isfinite(z0)
    centers = np.sqrt(edges[:-1] * edges[1:])
    over = covered & (z0 > 0)
    say()
    say(f"1. The rows. {lat_s.size} latitudes of the section by {edges.size - 1} layers of the wind grid: {int(covered.sum())} rows "
        f"(the fit has {int(np.sum(weighted.groups == STABILITY))} stability rows now, at its three targets, of {weighted.y.size} rows in all)")
    say(f"   strict against the normal adiabat at the final state: {int(over.sum())} layers are superadiabatic, at "
        f"{int(over.any(axis=1).sum())} latitudes; the largest excess {np.nanmax(z0):.4f}")
    if over.any():
        i, k = np.nonzero(over)
        say(f"   they lie between {lat_s[i].min():.1f} and {lat_s[i].max():.1f} deg planetocentric, {edges[k].min() / 100:.0f} and "
            f"{edges[k + 1].max() / 100:.0f} mbar; by latitude: "
            + ", ".join(f"{lat_s[j]:.1f} deg {int(over[j].sum())} (to {np.nanmax(z0[j]):+.4f})" for j in np.flatnonzero(over.any(axis=1))))
    near = covered & (z0 > -width) & ~over
    say(f"   within one width ({width}) of the adiabat and not over it: {int(near.sum())} layers more")

    # The rows' operator, as the fit forms a target's.
    start = time.time()
    wind = driver.wind_dataset(problem, state)
    chunks = np.array_split(np.arange(labels.size), driver.WORKERS)
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        unit = np.vstack(list(pool.map(driver._weight_job, [(wind, problem.composition, problem.gravity, problem.rotation,
                                                              labels[c], problem.lat.size) for c in chunks if c.size])))
    say(f"   the balance weights on the section's {labels.size} labels: {time.time() - start:.0f} s")
    T_labels = np.asarray(section["temperature_K"].values, dtype="float64")            # (latitude, level), on the labels' isobars
    T_wind = np.stack([np.interp(problem.lat, lat_s, T_labels[:, j]) for j in range(labels.size)])
    weight = unit / T_wind
    x_forward = problem.basis.x_matrix_forward(labels, problem.pressure)
    anchor = float(problem.radio.reference.latitude_deg)
    D = np.zeros((int(covered.sum()), problem.basis.size))
    T_rows = np.zeros(int(covered.sum()))
    index = np.full(z0.shape, -1)
    count = 0
    dx_layers = np.diff(np.log(edges))
    for i, latitude in enumerate(lat_s):
        order, W, first, n = rows_of[i]
        H = problem.basis.row(path_integral(problem.lat, weight, problem.basis, anchor, float(latitude)), x_forward)[order]
        H_nodes = W @ H
        D[count:count + n] = (H_nodes[1:] - H_nodes[:-1]) / dx_layers[first:first + n, None]
        p = np.asarray(section["pressure_Pa"].values[i], dtype="float64")[order]
        T_rows[count:count + n] = np.exp(np.interp(np.log(centers[first:first + n]), np.log(p), np.log(T_labels[i][order])))
        index[i, first:first + n] = np.arange(count, count + n)
        count += n
    z_rows = z0[covered]
    order_rows = index[covered]
    assert np.array_equal(order_rows, np.arange(count))

    # The linear estimate: the final linearization with these rows added, the hinge relinearized on the linear prediction.
    say()
    say("2. The linear estimate. The final linearization with the rows added (sigma and width of the control file, "
        f"{sigma} and {width}); the fit's present rows at its targets kept; Huber's weights as they stand")
    n0 = weighted.y.size
    R = np.zeros((n0 + count, n0 + count))
    R[:n0, :n0] = weighted.R
    R[n0:, n0:] = np.eye(count) * sigma ** 2
    groups = np.concatenate([weighted.groups, np.array([FIELD] * count)])
    x = state.copy()
    timings = []
    for sweep in range(1, 21):
        z = z_rows + D @ (x - state)
        u = z / width
        s, ds = width * np.logaddexp(0.0, u), expit(u)
        blocks = solver.Blocks(np.concatenate([weighted.y, np.zeros(count)]),
                               np.concatenate([weighted.h + weighted.H @ (x - state), s]),
                               np.vstack([weighted.H, ds[:, None] * D]), R, groups)
        start = time.time()
        solution = solver.linearized(problem.prior, x, blocks)
        timings.append(time.time() - start)
        step = solution.state - x
        moved = float(np.max(np.abs(D @ step)))
        x = solution.state
        z_new = z_rows + D @ (x - state)
        say(f"   sweep {sweep}: the solve {timings[-1]:.1f} s; superadiabatic layers by the linear prediction {int(np.sum(z_new > 0))}, "
            f"largest excess {z_new.max():+.4f}; the sweep's largest change in a layer's slope {moved:.5f}")
        if moved < 0.1 * sigma:
            break
    dx = x - state
    z_final = z_rows + D @ dx
    own = problem.pressure_out >= problem.pressure.min() * (1 - 1e-12)
    p_own = problem.pressure_out[own]
    du = problem.basis.wind_change(dx, problem.lat, p_own)
    i, j = np.unravel_index(np.argmax(np.abs(du)), du.shape)
    band = (p_own >= 100.0) & (p_own <= 1.3e5)
    deep = (p_own >= 5.0e4) & (p_own <= 1.3e5)
    say()
    data = (p_own >= 20.0) & (p_own <= 1.3e5)
    i2, j2 = np.unravel_index(np.argmax(np.abs(du[:, data])), du[:, data].shape)
    say(f"   the wind, 0.2 mbar to 1.3 bar: largest change {np.abs(du[:, data]).max():.2f} m/s at {problem.lat[i2]:.1f} deg, "
        f"{p_own[data][j2] / 100:.2f} mbar")
    say(f"   the wind: largest change anywhere on the file's grid {np.abs(du).max():.2f} m/s at {problem.lat[i]:.1f} deg, {p_own[j] / 100:.2f} mbar; to 1 mbar "
        f"{np.abs(du[:, band]).max():.2f} m/s; between 500 mbar and 1.3 bar {np.abs(du[:, deep]).max():.2f} m/s, RMS {np.sqrt(np.mean(du[:, deep] ** 2)):.2f} m/s")
    north = problem.lat >= 40.0
    say(f"   north of 40 deg, 500 mbar to 1.3 bar: largest {np.abs(du[np.ix_(north, deep)]).max():.2f} m/s; elsewhere "
        f"{np.abs(du[np.ix_(~north, deep)]).max():.2f} m/s; the fitted wind itself there is "
        f"{np.abs(wind['u_total_ms'].values[np.ix_(north, np.isin(problem.pressure_out, p_own[deep]))]).max():.0f} m/s at most")
    sd = xr.open_dataset(problem.output)["u_total_uncertainty_ms"].values[:, own]
    ratio = np.abs(du) / np.maximum(sd, 1e-9)
    say(f"   against the wind's posterior sd: the change is at most {np.nanmax(ratio[:, band]):.2f} of it to 1 mbar")
    # Temperature: the shear's part of delivered T at each section latitude and layer (the slope rows integrate to it).
    dT_targets = {t.name: float(np.max(np.abs((weighted.H[weighted.groups == t.name] @ dx) * np.exp(weighted.y[weighted.groups == t.name]))))
                  for t in problem.radio.targets}
    say("   delivered layer-mean T at the three targets, the shear's part, largest change: "
        + ", ".join(f"{k} {v:.2f} K" for k, v in dT_targets.items()))
    dslope = D @ dx
    say(f"   the layers' slopes d ln T / d ln p: largest change {np.abs(dslope).max():.4f}; over the layers that were superadiabatic, "
        f"mean change {dslope[z_rows > 0].mean():+.4f} against a mean excess of {z_rows[z_rows > 0].mean():.4f}")
    # The temperature change over a layer, and accumulated from the top of the superadiabatic region down.
    dT_layer = dslope * dx_layers[np.nonzero(covered)[1]] * T_rows
    say(f"   as temperature across one layer: largest {np.abs(dT_layer).max():.2f} K; accumulated down a column through the layers "
        "that were superadiabatic, largest "
        f"{max(abs(float(np.sum(dT_layer[index[r][over[r]]]))) for r in np.flatnonzero(over.any(axis=1))) if over.any() else 0.0:.2f} K")
    after = solver.consistency(solver.Blocks(blocks.y[:n0], blocks.h[:n0], blocks.H[:n0], weighted.R, weighted.groups),
                               solver.solve(problem.prior, weighted.H, weighted.R, base.innovation), exclude=(STABILITY,))
    r0 = weighted.y - weighted.h
    r1 = weighted.y - (weighted.h + weighted.H @ dx)
    data = weighted.groups != STABILITY
    lines = []
    for group in dict.fromkeys(weighted.groups[data].tolist()):
        g = weighted.groups == group
        Rg = weighted.R[np.ix_(g, g)]
        lines.append(f"{group} {float(r0[g] @ np.linalg.solve(Rg, r0[g])):.2f} -> {float(r1[g] @ np.linalg.solve(Rg, r1[g])):.2f}")
    say("   each observation group's own misfit, r^T R_gg^-1 r, before -> after: " + "; ".join(lines))
    # The level offset read off after this solve.
    term = problem.radio.reference_term
    q = term.pressure_Pa
    cross = np.zeros((q.size, n0 + count))
    cross[:, :term.rows] = term.cross(q)
    mean = cross @ cho_solve(solution.factor, solution.innovation)
    W_ref, _ = term.layers()
    offset_new = (W_ref * term.temperature_K[None, :]) @ mean
    change = offset_new - level["level_offset_K"]
    say(f"   the level offset read off after it: largest change {np.abs(change).max():.2f} K at "
        f"{centers[int(np.argmax(np.abs(change)))] / 100:.1f} mbar; below 500 mbar {np.abs(change[centers >= 5.0e4]).max():.2f} K")
    say(f"   left superadiabatic by the linear prediction: {int(np.sum(z_final > 0))} layers, largest excess {z_final.max():+.4f} "
        f"(a softened hinge of width {width} holds a layer to about its sigma, {sigma}, not to zero)")

    say()
    say(f"3. The cost per pass. A solve with {n0 + count} rows takes {np.median(timings):.1f} s here (now, {n0} rows: "
        f"{_time(lambda: solver.linearized(problem.prior, state, weighted)):.2f} s); Huber's rule repeats it up to 30 times, "
        "though the constraint's rows are exempt and their weights do not change")
    # Timed on a copy of the section's control file, so the product's own section is not written over.
    scratch = Path("sections/step22_1b_timing")
    scratch.mkdir(parents=True, exist_ok=True)
    text = SECTION.with_name("voyager_fit_2_product.toml").read_bytes().decode("utf-8")
    text = text.replace('name              = "voyager_fit_2_product"', 'name              = "step22_1b_timing"')
    text = text.replace('output            = "voyager_fit_2_product_section.nc"', 'output            = "step22_1b_timing_section.nc"')
    (scratch / "step22_1b_timing.toml").write_bytes(text.encode("utf-8"))
    start = time.time()
    done = subprocess.run(["casspian-section", str(scratch / "step22_1b_timing.toml")], capture_output=True, text=True)
    elapsed = time.time() - start
    if done.returncode == 0:
        with xr.open_dataset(scratch / "step22_1b_timing_section.nc") as handle:
            again = float(np.nanmax(np.abs(handle["temperature_K"].values - section["temperature_K"].values)))
    shutil.rmtree(scratch, ignore_errors=True)
    say(f"   the delivered profiles at the 71 latitudes are one section, two marches: {elapsed:.0f} s here "
        + (f"(the section made again equals the product's to {again:.1e} K)" if done.returncode == 0 else f"(failed: {done.stderr[-300:]})")
        + ", beside the pass's three runs to the targets")

    # A wind built by hand: how well the basis holds it, and its own strict count.
    say()
    say("4. A wind built by hand, stabilized by the same solver with no observations: the prior mean is the given wind")
    start_state = problem.basis.project(driver.base_shear(problem), problem.lat, problem.pressure)
    rebuilt = driver.wind_dataset(problem, start_state)
    base_u = np.asarray(problem.wind["u_total_ms"].values, dtype="float64")
    mine = np.asarray(rebuilt["u_total_ms"].values, dtype="float64")[:, np.isin(problem.pressure_out, problem.pressure)]
    inside = (problem.pressure >= 20.0) & (problem.pressure <= 1.3e5)
    d = (mine - base_u)[:, inside]
    i, j = np.unravel_index(np.argmax(np.abs(d)), d.shape)
    say(f"   hypothesis 1 (the fit's base wind) on the fit's basis, as the fit starts from it: the wind rebuilt from the projected "
        f"shear minus the given wind, 0.2 mbar to 1.3 bar, largest {np.abs(d).max():.2f} m/s at {problem.lat[i]:.1f} deg, "
        f"{problem.pressure[inside][j] / 100:.2f} mbar, RMS {np.sqrt(np.mean(d ** 2)):.2f} m/s; 1 mbar to 1.3 bar largest "
        f"{np.abs(d[:, problem.pressure[inside] >= 100.0]).max():.2f} m/s; 100 mbar to 1.3 bar largest "
        f"{np.abs(d[:, problem.pressure[inside] >= 1.0e4]).max():.2f} m/s")
    for name, path in (("hypothesis 1, Lindal's anchor", Path("sections/lindal_iris_v_sl_ii_110/lindal_iris_v_sl_ii_110_section.nc")),
                       ("the fitted wind voyager_fit_2, Lindal's anchor at full resolution", Path("sections/lindal_voyager_fit_2/lindal_voyager_fit_2_section.nc")),
                       ("the fitted wind voyager_fit_2, the product", SECTION)):
        if not path.exists():
            say(f"   {name}: no section on disk ({path})")
            continue
        with xr.open_dataset(path) as handle:
            other = handle.load()
        z_other, _ = strict_margins(other, edges, problem.composition)
        bad = np.isfinite(z_other) & (z_other > 0)
        where = ""
        if bad.any():
            a, b = np.nonzero(bad)
            lat_o = other["latitude_planetocentric_deg"].values
            where = (f", between {lat_o[a].min():.1f} and {lat_o[a].max():.1f} deg, {edges[b].min() / 100:.0f} and {edges[b + 1].max() / 100:.0f} mbar, "
                     f"largest excess {np.nanmax(z_other):.4f}")
        say(f"   {name}: {int(bad.sum())} superadiabatic layers of {int(np.isfinite(z_other).sum())}{where}; section made {other.attrs.get('created_at', 'not recorded')}")

    (HERE / "stability.log").write_bytes(("\n".join(LINES) + "\n").encode("utf-8"))
    (HERE / "stability.json").write_bytes((json.dumps({
        "rows": count, "superadiabatic_layers": int(over.sum()), "largest_excess": float(np.nanmax(z0)),
        "wind_change_ms": float(np.abs(du).max()), "wind_change_to_1mbar_ms": float(np.abs(du[:, band]).max()),
        "target_dT_K": dT_targets, "left_superadiabatic": int(np.sum(z_final > 0)), "solve_s": float(np.median(timings)),
        "offset_change_K": float(np.abs(change).max())}, indent=1) + "\n").encode("utf-8"))
    return 0


def _time(call):
    start = time.time()
    call()
    return time.time() - start


if __name__ == "__main__":
    sys.exit(main())
