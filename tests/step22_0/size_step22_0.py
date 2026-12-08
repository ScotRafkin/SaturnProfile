"""SPEC_22 Step 0, part B: the sizes, from hypothesis 4's linearization at its final state.

Run from the repository root after `linearize_h4.py`: `python tests/step22_0/size_step22_0.py`
(`--linear-range` also runs the three targets forward at the state with 3.0 S left out, about 5 minutes).
No module of the model or the fit is changed. Writes `reports/step22_0/sizing.log`, `sizing.json` and the figures
`reports/figures/step22_0_*.png`.

Notation. The fit's radio rows are `y - h = eps - W e`, with `e(p)` the reference's error in `ln T` (stated error
plus representativeness) on the isobars' labels and `W` the layer means. The common level is `C = -e`, the offset
in `ln T` on isobars that takes the reference to the zonal mean. Its posterior mean given the final residuals is
`C(q) = Sigma(q, labels) W^T S^-1 d`, its variance `Sigma(q, q) - G S^-1 G^T`, with `S` and `d` the final solve's.
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve

from casspian.lib import heat_capacity as hc
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.tools.estimation import driver, solver
from casspian.tools.estimation.gradient import Systematic
from casspian.tools.estimation.radio import correlation, layer_mean
from casspian.tools.estimation.stability import GROUP as STABILITY

CONTROL = Path("fits/voyager_fit_2/voyager_fit_2.toml")
OUT = Path("reports/step22_0")
FIGURES = Path("reports/figures")
WORK = Path("fits/voyager_fit_2/work_step22_0")
STANDARD_MBAR = np.array([730.0, 290.0, 110.0, 30.0, 10.0, 1.0, 0.3])
DECADES_PA = [(1.0e4, 1.3e5), (1.0e3, 1.0e4), (1.0e2, 1.0e3), (2.0e1, 1.0e2)]
DECADE_NAMES = ["1.3 bar to 100 mbar", "100 to 10 mbar", "10 to 1 mbar", "1 to 0.2 mbar"]
PLANETOGRAPHIC = {"36.3 N": "36.3 N (30.8 N)", "31.2 S": "31.2 S (26.1 S)", "74.2 S": "74.2 S (71.1 S)",
                  "3.0 S": "3.0 S (2.4 S)"}
SUB = 16     #: points per layer of the fine grid
FLAT = 25.6  #: the breadth (ln T) standing for a flat prior on C in the leave-one-out

LINES = []


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def row(values, fmt="{:+8.2f}"):
    return "".join(fmt.format(v) for v in values)


def at_standard(x, values):
    """`values` on increasing `x = ln p` at the standard levels, NaN outside."""
    return np.interp(np.log(STANDARD_MBAR * 100.0), x, values, left=np.nan, right=np.nan)


def by_decade(p, values):
    """RMS and largest |value| in each decade of pressure: `[(rms, max), ...]`."""
    out = []
    for lo, hi in DECADES_PA:
        inside = (p >= lo) & (p <= hi) & np.isfinite(values)
        out.append((float(np.sqrt(np.mean(values[inside] ** 2))), float(np.max(np.abs(values[inside]))))
                   if inside.any() else (np.nan, np.nan))
    return out


# ---- the smoothing ------------------------------------------------------------------------------------------

def smooth(p, T, edges, operator="conserving"):
    """A profile's layer means of `T` in `ln p` on the layers `edges` it covers, reconstructed as a continuous
    profile. `conserving`: the cubic spline through the cumulative integral of `T` at the layers' edges,
    differentiated, so every layer's mean is the original's and the profile and its slope are continuous.
    `linear`: straight lines through the layer means at the layers' centers, which does not conserve them.
    Returns `(x_fine, original, reconstructed, means, edges_covered)`, the fine grid `SUB` midpoints per layer."""
    x = np.log(p)
    W, covered = layer_mean(x, edges)
    k = np.flatnonzero(covered)
    if not np.all(np.diff(k) == 1):
        raise ValueError("the covered layers are not contiguous")
    e = edges[k[0]:k[-1] + 2]
    means = W[k] @ T
    fine = (e[:-1, None] + (np.arange(SUB) + 0.5)[None, :] / SUB * np.diff(e)[:, None]).ravel()
    original = np.interp(fine, x, T)
    if operator == "conserving":
        F = np.concatenate([[0.0], np.cumsum(means * np.diff(e))])
        rebuilt = CubicSpline(e, F, bc_type="not-a-knot").derivative()(fine)
    elif operator == "linear":
        centers = 0.5 * (e[:-1] + e[1:])
        rebuilt = np.interp(fine, centers, means)
    else:
        raise ValueError(operator)
    return fine, original, rebuilt, means, e


def fine_means(values):
    return values.reshape(-1, SUB).mean(axis=1)


# ---- the linear algebra -------------------------------------------------------------------------------------

class Radio:
    """The radio rows' pieces, rebuilt as `RadioTargets.layer_block` builds them, to split the shared term."""

    def __init__(self, problem, delivered):
        radio = problem.radio
        self.edges = np.log(np.sort(problem.pressure))
        self.ap, self.aT, _ = radio.profiles[radio.reference.name]
        self.rho = lambda a, b: correlation(a, b, radio.correlation_x, radio.correlation_form)
        self.rho_rep = lambda a, b: correlation(a, b, radio.rep.length, radio.rep.form)
        self.radio = radio
        held = lambda pp, vv, at: np.interp(np.log(at), np.log(pp), vv)
        self.sets = {}
        for target in radio.targets:
            p, lnT, H, labels = delivered[target.name][:4]
            pp, TT, _ = radio.profiles[target.name]
            W_obs, cov_obs = layer_mean(np.log(pp), self.edges)
            W, cov_del = layer_mean(np.log(p), self.edges)
            keep = cov_obs & cov_del
            T_a = held(self.ap, self.aT, labels)
            self.sets[target.name] = {"W": W[keep], "layers": np.flatnonzero(keep), "p": p, "labels": labels,
                                      "lnT": lnT, "anchor": radio.stated(radio.reference.name, labels) / T_a,
                                      "anchor_rep": radio.rep.sigma(labels) / T_a,
                                      "y": W_obs[keep] @ np.log(TT), "h": W[keep] @ lnT}
        self.m = sum(s["W"].shape[0] for s in self.sets.values())

    def sigma(self, q):
        """The reference's error amplitudes in `ln T` at the pressures `q`: stated and representativeness."""
        T = np.interp(np.log(q), np.log(self.ap), self.aT)
        return self.radio.stated(self.radio.reference.name, q) / T, self.radio.rep.sigma(q) / T

    def covariance(self, q, r):
        (a, b), (c, d) = self.sigma(q), self.sigma(r)
        return np.outer(a, c) * self.rho(q, r) + np.outer(b, d) * self.rho_rep(q, r)

    def cross(self, q):
        """`G(q) = Sigma(q, labels) W^T` over the radio rows, `(q, m)`."""
        a, b = self.sigma(q)
        parts = [(np.outer(a, s["anchor"]) * self.rho(q, s["labels"])
                  + np.outer(b, s["anchor_rep"]) * self.rho_rep(q, s["labels"])) @ s["W"].T for s in self.sets.values()]
        return np.hstack(parts)

    def shared(self):
        names = list(self.sets)
        blocks = [[self.sets[i]["W"] @ (np.outer(self.sets[i]["anchor"], self.sets[j]["anchor"])
                                         * self.rho(self.sets[i]["labels"], self.sets[j]["labels"])
                                         + np.outer(self.sets[i]["anchor_rep"], self.sets[j]["anchor_rep"])
                                         * self.rho_rep(self.sets[i]["labels"], self.sets[j]["labels"]))
                   @ self.sets[j]["W"].T for j in names] for i in names]
        return np.block(blocks)


class Augmented:
    """The same linearization with the common level in the state: `c`, one value per layer the reference covers,
    prior `breadth^2 I`; the target rows see `c` in their layer and keep only their own errors; the reference is
    one row per layer, `0 = c + e`, with the reference's own error, layer averaged."""

    def __init__(self, problem, radio: Radio, weighted, innovation, shared):
        self.problem, self.radio = problem, radio
        W_ref, covered = layer_mean(np.log(radio.ap), radio.edges)
        self.layers = np.flatnonzero(covered)
        self.W_ref = W_ref[covered]
        self.R_ref = self.W_ref @ radio.covariance(radio.ap, radio.ap) @ self.W_ref.T
        n, m = weighted.y.size, radio.m
        self.n, self.nc = n, self.layers.size
        P = np.zeros((n, self.nc))
        start = 0
        self.rows = {}
        for name, s in radio.sets.items():
            index = np.searchsorted(self.layers, s["layers"])
            if not np.array_equal(self.layers[index], s["layers"]):
                raise ValueError(f"{name}: a row's layer is outside the reference's")
            P[start + np.arange(index.size), index] = 1.0
            self.rows[name] = np.arange(start, start + index.size)
            start += index.size
        self.P = P
        own = weighted.R.copy()
        own[:m, :m] -= shared
        self.own = own
        self.H = weighted.H
        self.HBHt = self.H @ problem.prior.apply(self.H).T
        self.BHt = problem.prior.apply(self.H).T
        self.d = innovation
        self.groups = weighted.groups

    def solve(self, breadth, drop=None):
        """`drop`: a target's name, or the reference's (its rows withheld). Returns the shear state, `c`, the
        posterior covariance pieces needed for predictions, and the kept rows."""
        b2 = float(breadth) ** 2
        keep = np.ones(self.n, dtype=bool)
        use_ref = True
        if drop is not None:
            if drop in self.rows:
                keep[self.rows[drop]] = False
            else:
                use_ref = False
        H, P, d = self.H[keep], self.P[keep], self.d[keep]
        top = self.HBHt[np.ix_(keep, keep)] + b2 * P @ P.T + self.own[np.ix_(keep, keep)]
        if use_ref:
            S = np.block([[top, b2 * P], [b2 * P.T, b2 * np.eye(self.nc) + self.R_ref]])
            Hc = np.vstack([P, np.eye(self.nc)])
            rhs = np.concatenate([d, np.zeros(self.nc)])
            Hx_BHt = np.hstack([self.BHt[:, keep], np.zeros((self.BHt.shape[0], self.nc))])
        else:
            S, Hc, rhs, Hx_BHt = top, P, d, self.BHt[:, keep]
        factor = cho_factor(S, lower=True)
        v = cho_solve(factor, rhs)
        x = self.problem.prior.mean + Hx_BHt @ v
        c = b2 * Hc.T @ v
        return {"x": x, "c": c, "factor": factor, "Hc": Hc, "BHt": Hx_BHt, "b2": b2, "keep": keep, "use_ref": use_ref}

    def c_variance(self, s):
        return s["b2"] - s["b2"] ** 2 * np.einsum("ik,ki->i", s["Hc"].T, cho_solve(s["factor"], s["Hc"]))

    def predict(self, s, name):
        """The withheld group's miss (data minus prediction, `ln T`) and the prediction's posterior variance."""
        dx = s["x"] - self.problem.prior.mean
        if name in self.rows:
            g = self.rows[name]
            Hx, Pc = self.H[g], self.P[g]
            miss = self.d[g] - Hx @ dx - Pc @ s["c"]
            cross_x = Hx @ s["BHt"]                       # (g, kept rows): H_g B H_kept^T
            cross = cross_x + s["b2"] * Pc @ s["Hc"].T
            prior_part = np.einsum("gi,gi->g", self.problem.prior.apply(Hx), Hx) + s["b2"] * np.einsum("gi,gi->g", Pc, Pc)
            variance = prior_part - np.einsum("gk,kg->g", cross, cho_solve(s["factor"], cross.T))
            return miss, variance, np.diag(self.own)[g]
        miss = -s["c"]
        return miss, self.c_variance(s), np.diag(self.R_ref)


def wind_change(problem, dx):
    own = problem.pressure_out >= problem.pressure.min() * (1 - 1e-12)
    return problem.basis.wind_change(dx, problem.lat, problem.pressure_out[own])


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--linear-range", action="store_true")
    args = parser.parse_args(argv)
    FIGURES.mkdir(parents=True, exist_ok=True)
    with open(OUT / "linearization.pkl", "rb") as handle:
        kept = pickle.load(handle)
    problem = driver.read_control(CONTROL)
    # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
    # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
    problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], kept["iris_systematic"].values())))
    state, weighted, innovation = kept["state"], kept["weighted"], kept["innovation"]
    solution = solver.solve(problem.prior, weighted.H, weighted.R, innovation)
    radio = Radio(problem, kept["delivered"])
    m = radio.m
    results = {}
    reference = problem.radio.reference.name
    names = [reference] + [t.name for t in problem.radio.targets]

    say("SPEC_22 Step 0 sizing, from voyager_fit_2 (hypothesis 4) linearized at its final state")
    say(f"the forward wind grid: {problem.pressure.size} nodes, layer {np.diff(radio.edges).mean():.4f} in ln p")
    rebuilt = radio.shared()
    say(f"the shared anchor term rebuilt here against the fit's own: largest |difference| "
        f"{np.max(np.abs(rebuilt - kept['shared'])):.2e}, the term's largest entry {np.max(np.abs(kept['shared'])):.2e}")
    worst_label = max(float(np.max(np.abs(np.log(s["p"] / s["labels"])))) for s in radio.sets.values())
    say(f"delivered pressure against the isobars' labels, largest |d ln p| {worst_label:.2e}")
    v = cho_solve(solution.factor, innovation)

    # ---- 1. C(p) ------------------------------------------------------------------------------------------
    say()
    say("1. The common level C(p): the posterior mean of the reference's error, sign reversed (the offset that takes")
    say("   the reference to the zonal mean), K")
    aug = Augmented(problem, radio, weighted, innovation, kept["shared"])
    lay = aug.layers
    edges = radio.edges
    centers = np.exp(0.5 * (edges[lay] + edges[lay + 1]))
    T_layer = np.exp(aug.W_ref @ np.log(radio.aT))

    def level(q, average=None):
        G = np.zeros((q.size, weighted.y.size))
        G[:, :m] = radio.cross(q)
        cov = radio.covariance(q, q) - G @ cho_solve(solution.factor, G.T)
        prior = radio.covariance(q, q)
        mean = G @ v
        if average is not None:
            return average @ mean, np.sqrt(np.diag(average @ cov @ average.T)), np.sqrt(np.diag(average @ prior @ average.T))
        return mean, np.sqrt(np.diag(cov)), np.sqrt(np.diag(prior))

    C_layer, sd_layer, prior_layer = level(radio.ap, aug.W_ref)
    q_std = STANDARD_MBAR * 100.0
    C_std, sd_std, prior_std = level(q_std)
    T_std = np.interp(np.log(q_std), np.log(radio.ap), radio.aT)
    say("   level (mbar)      " + row(STANDARD_MBAR, "{:8.1f}"))
    say("   C                 " + row(C_std * T_std))
    say("   posterior sd      " + row(sd_std * T_std, "{:8.2f}"))
    say("   prior sd          " + row(prior_std * T_std, "{:8.2f}"))
    say("   by layer (the full table is in sizing.json):")
    CK, sdK, prK = C_layer * T_layer, sd_layer * T_layer, prior_layer * T_layer
    for name, (rms, big) in zip(DECADE_NAMES, by_decade(centers, CK)):
        inside = (centers >= dict(zip(DECADE_NAMES, DECADES_PA))[name][0]) & (centers <= dict(zip(DECADE_NAMES, DECADES_PA))[name][1])
        say(f"     {name:20s} RMS {rms:5.2f}, largest |C| {big:5.2f}; posterior sd {sdK[inside].min():5.2f} to "
            f"{sdK[inside].max():5.2f}; prior sd {prK[inside].min():5.2f} to {prK[inside].max():5.2f}")
    worst = int(np.argmax(np.abs(CK)))
    say(f"   largest |C| in any layer {abs(CK[worst]):.2f} K at {centers[worst] / 100:.2f} mbar (sd {sdK[worst]:.2f}); "
        f"inside 1 mbar to 1.3 bar {np.max(np.abs(CK[centers >= 100.0])):.2f} K")
    results["C"] = {"layer_center_mbar": (centers / 100).tolist(), "C_K": CK.tolist(), "posterior_sd_K": sdK.tolist(),
                    "prior_sd_K": prK.tolist(), "standard_mbar": STANDARD_MBAR.tolist(), "C_standard_K": (C_std * T_std).tolist(),
                    "sd_standard_K": (sd_std * T_std).tolist()}

    # The shared term's own prediction of the anchor's part on each target's rows: `shared S^-1 d`.
    part = kept["shared"] @ v[:m]
    C_rows, start_ = {}, 0
    for name_, s_ in radio.sets.items():
        C_rows[name_] = part[start_:start_ + s_["W"].shape[0]]
        start_ += s_["W"].shape[0]
    # The equivalence: C in the state, against the shared term.
    say()
    say("   The equivalence (SPEC_22 section 1 item 1): the same linearization solved with C in the state, one free value")
    say("   per layer, prior breadth b in ln T, the reference one row per layer with its own error")
    base = solution.state
    u_scale = float(np.max(np.abs(wind_change(problem, base))))
    breadths = [0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2, 102.4]
    solved = {}
    say("     b (ln T)  b at 130 K   wind, largest |change| (m/s)   C, largest |change from the shared term's| (K)"
        "   largest |C(b) - C(b/2)| (K)")
    before = None
    for b in breadths:
        s = aug.solve(b)
        solved[b] = s
        du = float(np.max(np.abs(wind_change(problem, s["x"] - base))))
        dc = float(np.max(np.abs((s["c"] - C_layer) * T_layer)))
        step = float("nan") if before is None else float(np.max(np.abs((s["c"] - before) * T_layer)))
        say(f"     {b:7.3f}  {b * 130:8.1f} K   {du:12.3e}                 {dc:12.3e}                            {step:10.3e}")
        before = s["c"]
    say(f"     (the fitted wind change's largest value {u_scale:.1f} m/s; the solve's own step from the linearization's "
        f"state {np.max(np.abs(wind_change(problem, base - state))):.3f} m/s)")
    sd_aug = np.sqrt(aug.c_variance(solved[FLAT])) * T_layer
    flat = solved[FLAT]
    dC = (flat["c"] - C_layer) * T_layer
    say(f"     at b = {FLAT} (flat): C minus the shared term's, RMS (largest) per decade, K: "
        + "; ".join(f"{n} {r:.2f} ({g:.2f})" for n, (r, g) in zip(DECADE_NAMES, by_decade(centers, dC))))
    du_flat = wind_change(problem, flat["x"] - base)
    own_p = problem.pressure_out[problem.pressure_out >= problem.pressure.min() * (1 - 1e-12)]
    i_, j_ = np.unravel_index(np.argmax(np.abs(du_flat)), du_flat.shape)
    data = (own_p >= 20.0) & (own_p <= 1.3e5)
    say(f"     the wind's largest change {np.abs(du_flat).max():.2f} m/s at planetocentric {problem.lat[i_]:.1f} deg, {own_p[j_] / 100:.3f} mbar; "
        f"between 0.2 mbar and 1.3 bar {np.abs(du_flat[:, data]).max():.2f} m/s; between 1 mbar and 1.3 bar "
        f"{np.abs(du_flat[:, (own_p >= 100.0) & (own_p <= 1.3e5)]).max():.2f} m/s")
    say("     delivered layer-mean T, the shear's part and C's together, largest |change| from the fit's solve, K: "
        + ", ".join(f"{k} {np.max(np.abs((aug.H[r_] @ (flat['x'] - base) + aug.P[r_] @ flat['c'] - C_rows[k]) * np.exp(radio.sets[k]['y']))):.2f}"
                    for k, r_ in aug.rows.items()))
    eig = np.linalg.eigvalsh(aug.R_ref)
    say(f"     the reference's layer-averaged error covariance: {aug.nc} layers, rank {int(np.linalg.matrix_rank(aug.R_ref))}, largest "
        f"eigenvalue {eig[-1]:.3f} (ln T)^2, its root {np.sqrt(eig[-1]):.2f}; a breadth is broad only where b^2 is far above it")
    say(f"     C's posterior sd with C in the state (b = {FLAT}) against the shared term's, largest |difference| "
        f"{np.max(np.abs(sd_aug - sdK)):.2e} K")
    results["equivalence"] = {str(b): {"wind_ms": float(np.max(np.abs(wind_change(problem, solved[b]["x"] - base)))),
                                       "C_K": float(np.max(np.abs((solved[b]["c"] - C_layer) * T_layer)))} for b in breadths}

    # ---- 2, 3, 4. The smoothing ---------------------------------------------------------------------------
    say()
    say("2 to 4. The smoothing of the reference to the wind grid's layers, and each anchor's sub-grid departure")
    ap, aT = radio.ap, radio.aT
    spacing = np.diff(np.log(ap))
    say("   Lindal's sampling in ln p (his kind T, 66 levels) against the grid's 0.115:")
    for name, (lo, hi) in zip(DECADE_NAMES, DECADES_PA):
        mid = np.sqrt(ap[:-1] * ap[1:])
        inside = (mid >= lo) & (mid <= hi)
        say(f"     {name:20s} {int(inside.sum()):3d} intervals, {spacing[inside].min():.3f} to {spacing[inside].max():.3f}, "
            f"median {np.median(spacing[inside]):.3f}")
    smooths = {}
    for name in names:
        p, T, _ = problem.radio.profiles[name]
        smooths[name] = {op: smooth(p, T, edges, op) for op in ("conserving", "linear")}
    say("   Sub-grid departure, the profile on its own levels (linear in ln p between them) minus the conserving")
    say("   reconstruction of its layer means, K: RMS (largest) per decade")
    say("     " + " " * 18 + "".join(f"{n:>24s}" for n in DECADE_NAMES))
    results["subgrid"] = {}
    for name in names:
        fine, original, rebuilt_T, _, _ = smooths[name]["conserving"]
        stats = by_decade(np.exp(fine), original - rebuilt_T)
        results["subgrid"][name] = stats
        p_own = problem.radio.profiles[name][0]
        say(f"     {PLANETOGRAPHIC[name]:18s}" + "".join(f"{r:14.2f} ({b:5.2f})  " for r, b in stats)
            + f"  [{p_own.size} levels, median spacing {np.median(np.diff(np.log(p_own))):.3f}]")
    say("   The two operators on the reference (Lindal), reconstructed minus original:")
    fine, original, cons, means, e_cov = smooths[reference]["conserving"]
    _, _, lin, _, _ = smooths[reference]["linear"]
    with xr.open_dataset(problem.radio.reference.thermo) as th:
        zp = np.asarray(th["pressure_Pa"].values, dtype="float64")
        zz = np.asarray(th["height_m"].values, dtype="float64")
        zT = np.asarray(th["temperature_K"].values, dtype="float64")
    order = np.argsort(zp)
    zx, zz, zT = np.log(zp[order]), zz[order], zT[order]
    scale = -np.gradient(zz, zx) / zT                      # R_s / g, m per K per unit ln p
    width = np.repeat(np.diff(e_cov), SUB) / SUB
    for label, rebuilt_T in (("conserving", cons), ("linear", lin)):
        diff = rebuilt_T - original
        mean_error = fine_means(diff)
        thickness = np.interp(fine, zx, scale) * diff * width
        at_nodes = np.cumsum(thickness.reshape(-1, SUB).sum(axis=1)[::-1])      # each node's height above the bottom node
        say(f"     {label:10s}: T by level, RMS (largest) per decade " + "".join(f"{r:6.2f} ({b:5.2f})" for r, b in by_decade(np.exp(fine), diff))
            + f"; layer means off by at most {np.max(np.abs(mean_error)):.2e} K; a node's height above the bottom "
              f"node off by at most {np.max(np.abs(at_nodes)):.2f} m")
        results[f"smoothing_{label}"] = {"layer_mean_error_K": float(np.max(np.abs(mean_error))),
                                         "node_height_error_m": float(np.max(np.abs(at_nodes))),
                                         "by_decade": by_decade(np.exp(fine), diff)}
    say(f"     (the conserving operator's layer means are exact; the figure above is this check's quadrature. The run's gauge "
        f"and datum isobars, 100 mbar and 1 bar, are nodes of the wind grid: "
        f"{bool(np.any(np.isclose(problem.pressure, 1.0e4, rtol=1e-9)) and np.any(np.isclose(problem.pressure, 1.0e5, rtol=1e-9)))})")
    say("   The product against the full-resolution delivered profile, to first order (additive in ln T on the isobars'")
    say("   labels): the smoothing's part, C's part and their sum, K, at 730, 290, 110, 30, 10, 1, 0.3 mbar; then the largest")
    say("   |sum| and its RMS between 1 mbar and 1.3 bar on the delivered levels")
    smoothing_lnT = np.log(cons / original)
    results["product_minus_full"] = {}
    for name in names:
        if name == reference:
            q, T_full = ap, aT
        else:
            s = radio.sets[name]
            q, T_full = s["labels"], np.exp(s["lnT"])
        inside = (np.log(q) >= fine[0]) & (np.log(q) <= fine[-1])
        part_s = np.where(inside, np.interp(np.log(q), fine, smoothing_lnT), np.nan) * T_full
        Cq = level(q)[0]
        part_c = Cq * T_full
        total = part_s + part_c
        band = (q >= 100.0) & (q <= 1.3e5) & np.isfinite(total)
        x = np.log(q)
        say(f"     {PLANETOGRAPHIC[name]:18s} smoothing " + row(at_standard(x, part_s)) + "   C " + row(at_standard(x, part_c))
            + "   sum " + row(at_standard(x, total)) + f"   largest {np.max(np.abs(total[band])):.2f}, RMS "
            f"{np.sqrt(np.mean(total[band] ** 2)):.2f}; smoothing alone largest {np.nanmax(np.abs(part_s[band])):.2f}, "
            f"C alone largest {np.max(np.abs(part_c[band])):.2f}; to 0.2 mbar: sum largest {np.nanmax(np.abs(total)):.2f}, "
            f"smoothing alone {np.nanmax(np.abs(part_s)):.2f}, C alone {np.max(np.abs(part_c)):.2f}")
        results["product_minus_full"][name] = {"largest_K": float(np.max(np.abs(total[band]))),
                                               "rms_K": float(np.sqrt(np.mean(total[band] ** 2))),
                                               "smoothing_largest_K": float(np.nanmax(np.abs(part_s[band]))),
                                               "C_largest_K": float(np.max(np.abs(part_c[band])))}

    # ---- 7. Stability: the slopes C and the smoothing bring ------------------------------------------------
    say()
    say("7. The stability constraint's quantities, d ln T / d ln p per layer (the constraint's sigma 0.005)")
    slope_C = np.diff(C_layer) / np.diff(np.log(centers))
    say(f"   C's slope between neighboring layers: largest |value| {np.max(np.abs(slope_C)):.4f}, RMS "
        f"{np.sqrt(np.mean(slope_C ** 2)):.4f}; below 100 mbar largest {np.max(np.abs(slope_C[centers[1:] >= 1.0e4])):.4f}")
    node_x = e_cov
    full_nodes = np.interp(node_x, np.log(ap), np.log(aT))
    cons_nodes = np.log(CubicSpline(e_cov, np.concatenate([[0.0], np.cumsum(means * np.diff(e_cov))]),
                                    bc_type="not-a-knot").derivative()(node_x))
    slope_full = np.diff(full_nodes) / np.diff(node_x)
    slope_cons = np.diff(cons_nodes) / np.diff(node_x)
    mid_p = np.exp(0.5 * (node_x[:-1] + node_x[1:]))
    mid_T = np.exp(0.5 * (full_nodes[:-1] + full_nodes[1:]))
    kappa = MOLAR_GAS_CONSTANT / hc.mixture_cp(problem.composition, mid_p, float(problem.radio.reference.latitude_deg), mid_T, "normal")
    for label, slope in (("the reference at full resolution", slope_full), ("the reference smoothed", slope_cons)):
        excess = slope - kappa
        on = excess > 0
        say(f"   {label}: layers with excess over kappa (normal hydrogen): "
            + (", ".join(f"{np.exp(node_x[k]) / 100:.0f} to {np.exp(node_x[k + 1]) / 100:.0f} mbar {excess[k]:+.4f}" for k in np.flatnonzero(on)) or "none"))
    C_nodes = np.interp(node_x, np.log(centers), C_layer)
    slope_product = np.diff(cons_nodes + C_nodes) / np.diff(node_x)
    excess = slope_product - kappa
    say("   the reference smoothed, with C (linear between layer centers): layers with excess over kappa: "
        + (", ".join(f"{np.exp(node_x[k]) / 100:.2f} to {np.exp(node_x[k + 1]) / 100:.2f} mbar {excess[k]:+.4f}" for k in np.flatnonzero(excess > 0)) or "none")
        + f"; the smallest margin kappa - slope {np.min(-excess):.4f} at {mid_p[int(np.argmin(-excess))] / 100:.1f} mbar "
          f"(full resolution {np.min(kappa - slope_full):.4f}, smoothed {np.min(kappa - slope_cons):.4f})")
    say(f"   smoothed minus full, the layer slopes: largest |difference| {np.max(np.abs(slope_cons - slope_full)):.4f}, "
        f"below 100 mbar {np.max(np.abs((slope_cons - slope_full)[mid_p >= 1.0e4])):.4f}")

    # ---- 9. Additivity ------------------------------------------------------------------------------------
    say()
    say("9. Additivity in ln T: the balance moves T, not ln T, along an isobar, so an offset C in ln T at the reference")
    say("   arrives as C (T_reference / T_delivered); the departure from additive in ln T is C times the transfer's own")
    say("   change in T, K")
    for name, s in radio.sets.items():
        T_a = np.interp(np.log(s["labels"]), np.log(ap), aT)
        T_d = np.exp(s["lnT"])
        Cq = level(s["labels"])[0]
        second = Cq * (T_a - T_d)
        band = (s["labels"] >= 100.0) & (s["labels"] <= 1.3e5)
        say(f"     {PLANETOGRAPHIC[name]:18s} the transfer's largest |T_delivered - T_reference| {np.max(np.abs((T_d - T_a)[band])):5.1f} K; "
            f"the departure, largest {np.max(np.abs(second[band])):.3f} K; at the standard levels " + row(at_standard(np.log(s["labels"]), second), "{:+8.3f}"))

    # ---- 11. The measurement errors -----------------------------------------------------------------------
    say()
    say("11. Each anchor's stated measurement error as the fit reads it, and sigma_rep, K, at 730, 290, 110, 30, 10, 1, 0.3 mbar")
    for name in names:
        say(f"     {PLANETOGRAPHIC[name]:18s}" + row(problem.radio.stated(name, q_std), "{:8.2f}"))
    say(f"     {'sigma_rep':18s}" + row(problem.radio.rep.sigma(q_std), "{:8.2f}"))
    say(f"     sigma_rep's correlation: {problem.radio.rep.form} over {problem.radio.rep.length} in ln p; the radio's own: "
        f"{problem.radio.correlation_form} over {problem.radio.correlation_x}; the floor {problem.radio.floor_K} K per layer")

    # ---- 12. Leave-one-out --------------------------------------------------------------------------------
    say()
    say(f"12. Linear leave-one-out with C in the state (b = {FLAT}, flat): the withheld profile's miss, data minus prediction, on")
    say("    layer means, K, against the prediction's posterior sd and the withheld rows' own error")
    b = FLAT
    loo = {}
    results["leave_one_out"] = {}
    for name in names:
        s = aug.solve(b, drop=name)
        loo[name] = s
        miss, variance, own_var = aug.predict(s, name)
        if name == reference:
            T_rows, pc = T_layer, centers
        else:
            T_rows, pc = np.exp(radio.sets[name]["y"]), np.exp(0.5 * (edges[radio.sets[name]["layers"]] + edges[radio.sets[name]["layers"] + 1]))
        band = pc >= 100.0
        missK, sdK_p, ownK = miss * T_rows, np.sqrt(np.maximum(variance, 0.0)) * T_rows, np.sqrt(own_var) * T_rows
        x = np.log(pc)
        du = float(np.max(np.abs(wind_change(problem, s["x"] - solved[b]["x"]))))
        dT = {t: float(np.max(np.abs((aug.H[aug.rows[t]] @ (s["x"] - solved[b]["x"])) * np.exp(radio.sets[t]["y"])))) for t in aug.rows}
        ratio = float(np.sqrt(np.mean((missK[band] / sdK_p[band]) ** 2)))
        ratio_all = float(np.sqrt(np.mean((missK[band] ** 2) / (sdK_p[band] ** 2 + ownK[band] ** 2))))
        say(f"     {PLANETOGRAPHIC[name]:18s} miss " + row(at_standard(x, missK)) + "   posterior sd " + row(at_standard(x, sdK_p), "{:8.2f}")
            + f"   1 mbar to 1.3 bar: RMS miss {np.sqrt(np.mean(missK[band] ** 2)):.2f}, largest {np.max(np.abs(missK[band])):.2f}; "
              f"RMS of miss over posterior sd {ratio:.2f}, over posterior sd and the rows' own error {ratio_all:.2f}")
        say(f"     {'':18s} the wind moves by at most {du:.1f} m/s from the full fit; the shear's part of delivered T by at most "
            + ", ".join(f"{k} {v_:.2f} K" for k, v_ in dT.items()))
        results["leave_one_out"][name] = {"rms_miss_K": float(np.sqrt(np.mean(missK[band] ** 2))), "largest_miss_K": float(np.max(np.abs(missK[band]))),
                                          "miss_over_posterior_sd": ratio, "miss_over_total_sd": ratio_all, "wind_change_ms": du,
                                          "delivered_change_K": dT}
    # The fit's own leave-out, where it exists, for comparison.
    for target in problem.radio.targets:
        own = solver.leave_out(problem.prior, weighted, innovation, target.name)
        rows_ = aug.rows[target.name]
        miss_aug = aug.predict(loo[target.name], target.name)[0]
        say(f"     {target.name}: solver.leave_out (the shared term) against C in the state, the miss's largest |difference| "
            f"{np.max(np.abs((own['error'] - miss_aug) * np.exp(radio.sets[target.name]['y']))):.2e} K")

    if args.linear_range:
        say()
        say("    The linear range with 3.0 S left out: the three targets run forward at that state, the change in layer-mean")
        say("    delivered T from the final state against the linearization's H dx, K")
        x_loo = loo["3.0 S"]["x"]
        grab = {}
        method = problem.radio.delivered

        def keeping(*a, **k):
            grab["delivered"] = method(*a, **k)
            return grab["delivered"]

        problem.radio.delivered = keeping
        with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
            driver.linearize(problem, x_loo, WORK, pool)
        results["linear_range"] = {}
        for name, s in radio.sets.items():
            p2, lnT2 = grab["delivered"][name][:2]
            W2, cov2 = layer_mean(np.log(p2), edges)
            both = np.isin(s["layers"], np.flatnonzero(cov2))
            actual = (W2[s["layers"][both]] @ lnT2 - s["h"][both]) * np.exp(s["y"][both])
            linear = (aug.H[aug.rows[name]][both] @ (x_loo - state)) * np.exp(s["y"][both])
            pc = np.exp(0.5 * (edges[s["layers"][both]] + edges[s["layers"][both] + 1]))
            band = pc >= 100.0
            say(f"     {PLANETOGRAPHIC[name]:18s} forward change, largest {np.max(np.abs(actual[band])):.2f} K; linear minus forward, "
                f"largest {np.max(np.abs((linear - actual)[band])):.2f} K, RMS {np.sqrt(np.mean((linear - actual)[band] ** 2)):.2f} K; at the "
                f"standard levels " + row(at_standard(np.log(pc), linear - actual)))
            results["linear_range"][name] = {"forward_change_K": float(np.max(np.abs(actual[band]))),
                                             "linear_minus_forward_K": float(np.max(np.abs((linear - actual)[band])))}

    # ---- figures ------------------------------------------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 7), sharey=True)
    ax = axes[0]
    ax.plot(aT, ap / 100.0, "k.-", linewidth=0.8, markersize=4, label="Lindal, 36.3 N (30.8 N), his 66 levels")
    ax.plot(cons, np.exp(fine) / 100.0, color="C0", linewidth=1.2, label="smoothed to the wind grid (conserving)")
    ax.plot(cons * np.exp(np.interp(fine, np.log(centers), C_layer)), np.exp(fine) / 100.0, color="C3", linewidth=1.0,
            label="smoothed, with C")
    deepest = int(np.argmax(ap))
    for mode, style in (("normal", "--"), ("equilibrium", ":")):
        pa, ta = hc.adiabat(float(aT[deepest]), float(ap[deepest]), 1.0e4, problem.composition,
                            float(problem.radio.reference.latitude_deg), mode)
        ax.plot(ta, pa / 100.0, color="0.35", linestyle=style, linewidth=1.1, label=f"dry adiabat, {mode} H2")
    ax.set_xlabel("temperature (K)")
    ax.set_ylabel("pressure (mbar)")
    ax.set_title("the reference, absolute")
    ax.legend(fontsize=8)
    ax = axes[1]
    ax.plot(cons - original, np.exp(fine) / 100.0, color="C0", label="conserving minus original")
    ax.plot(lin - original, np.exp(fine) / 100.0, color="C2", linewidth=0.9, label="linear through layer means minus original")
    ax.axvline(0.0, color="0.6", linewidth=0.6)
    ax.set_xlabel("K")
    ax.set_title("the smoothing's effect on the reference")
    ax.legend(fontsize=8)
    ax = axes[2]
    ax.fill_betweenx(centers / 100.0, -prK, prK, color="0.88", label="prior sd (the reference's error)")
    ax.fill_betweenx(centers / 100.0, CK - sdK, CK + sdK, color="C3", alpha=0.3, label="posterior sd")
    ax.plot(CK, centers / 100.0, color="C3", label="C(p), by layer")
    ax.axvline(0.0, color="0.6", linewidth=0.6)
    for value in (-1.0, 1.0):
        ax.axvline(value, color="0.6", linewidth=0.6, linestyle=":")
    ax.set_xlabel("K")
    ax.set_title("the common level C(p)")
    ax.legend(fontsize=8)
    axes[0].set_yscale("log")
    axes[0].set_ylim(1400.0, 0.2)
    fig.suptitle("SPEC_22 Step 0: the reference smoothed to the wind grid and the common level, from voyager_fit_2")
    fig.tight_layout()
    fig.savefig(FIGURES / "step22_0_reference_and_C.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(16, 7), sharey=True)
    for ax, name in zip(axes, names):
        f_, o_, r_, _, _ = smooths[name]["conserving"]
        ax.plot(o_ - r_, np.exp(f_) / 100.0, color="C0", linewidth=0.8)
        ax.plot(problem.radio.rep.sigma(np.exp(f_)), np.exp(f_) / 100.0, color="0.5", linestyle="--", linewidth=0.8, label="sigma_rep")
        ax.plot(-problem.radio.rep.sigma(np.exp(f_)), np.exp(f_) / 100.0, color="0.5", linestyle="--", linewidth=0.8)
        ax.set_title(PLANETOGRAPHIC[name], fontsize=10)
        ax.set_xlabel("original minus smoothed (K)")
        ax.set_xlim(-6, 6)
    axes[0].set_yscale("log")
    axes[0].set_ylim(1400.0, 0.2)
    axes[0].set_ylabel("pressure (mbar)")
    axes[0].legend(fontsize=8)
    fig.suptitle("SPEC_22 Step 0: each anchor's departure below the wind grid's scale (latitudes planetographic, planetocentric in parentheses)")
    fig.tight_layout()
    fig.savefig(FIGURES / "step22_0_subgrid.png", dpi=150)
    plt.close(fig)

    (OUT / "sizing.log").write_bytes("\n".join(LINES).encode("utf-8") + b"\n")
    (OUT / "sizing.json").write_bytes(json.dumps(results, indent=1, default=float).encode("utf-8") + b"\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
