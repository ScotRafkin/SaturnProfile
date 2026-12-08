"""A constraint, not an observation: no delivered profile less stable than its source. SPEC_21 v0.5 section 1
item 1b.

**Layers at the forward run's resolution.** A layer is one interval of the wind grid's pressure nodes. The
forward run holds the wind linear in `ln p` between nodes (`lib.windfield`, decision L), so the shear is constant
across an interval and two levels inside one move together: a slope between close levels is one the fit cannot
change (REVIEW_21_step1_preliminary_v04). Each target's delivered `ln T` is taken at the nodes, linear in `ln p`
between its levels, and a layer's slope is the difference over the interval. Its row is formed the same way from
`H_forward`, the delivered rows with the shear as the forward run sees it (`Basis.x_matrix_forward`).

**Relative to the source.** The excess over the dry adiabat, `e = d ln T / d ln p - kappa` with `kappa = R / c_p`
for normal hydrogen, `c_p` from the run's composition at the layer's mean temperature (`lib.heat_capacity`), is
held to no more than the source anchor's own excess in the same layer: `z = e - max(e_anchor, 0)`. Excess already
in the anchor is part of the observation and no wind can remove it; it is reported, not penalized.

**A smooth one-sided penalty.** Every layer enters, always, as a row `y = 0`, `h = s(z)`, `H = s'(z) dz/dstate`,
with `s(z) = width * log(1 + exp(z / width))`, a softened hinge, and the control file's `sigma`: far below the
allowed excess a layer adds nothing, above it the penalty is `z / sigma`, and in between it turns on smoothly, so no
layer switches the iteration on or off. `kappa`'s own dependence on temperature is left out of the row.

Not a measurement, so Huber's rule and the consistency check leave it out (`GROUP`). A layer is reported active
where `z > 0`.

**Every delivered latitude, against the adiabat itself** (SPEC_22 section 1 item 8, section 3b item 2).
`FieldStability` forms the same rows on the product's own section: the fit's reference smoothed, with the level
offset, carried to every delivered latitude. There `z = d ln T / d ln p - kappa` with no allowance, since nothing
delivered may exceed the adiabat. The rows act on the shear only: the level offset is held at the value the section
was made with and read off again after the solve.

**The hinge's two keys follow from one tolerance.** The requirement is an outcome: no delivered layer over the
adiabat, and none that was over it moved more than the stability tolerance past it. With `sigma = width = w` a
layer `k` widths inside the adiabat is pulled with `exp(-2 k)` of the pull at the adiabat (the penalty is
`(s / sigma)^2` and `s` falls as `exp(-k)` there), so at four widths the pull is 3e-4 of it and nothing else in the
fit is that weak. Hence `w = tolerance / FRACTION` with `FRACTION = 4` (`hinge_keys`): a layer held by the
constraint comes to rest inside the adiabat by less than the tolerance, whatever the input.

**Settling.** Within one linearization of the forward model a one-sided row is still not linear. Repeating the
solve with the hinge taken at the solve's own prediction does not converge for a hinge this narrow (it diverges on
`voyager_fit_2`'s final linearization, `tests/step22_2/check_hinge_rule.py`), so the rows are settled by a convex
minimization (`settle`): with the observations and the prior a Gaussian in the state, mean `m` and covariance `C`,
a state `m + C D^T v` costs `v^T G v / 2 + sum (s(z) / sigma)^2 / 2` with `G = D C D^T` and `z = z_m + G v`,
which Newton's method with a line search brings to its one minimum. The solve is then made once with the hinge
taken there (`Constraint.block` with that state change), which reproduces the minimum and gives the factors every
later reading uses. A row whose hinge is zero to round-off contributes nothing and is left out.
"""

from __future__ import annotations

import numpy as np
from scipy.special import expit

from casspian.lib import heat_capacity as hc
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.tools.estimation.solver import Blocks

GROUP = "stability"
#: `sigma = width = tolerance / FRACTION`; see the module's note.
FRACTION = 4.0
#: A row this many widths inside its limit has a hinge and a slope of zero to round-off (exp(-36) = 2e-16).
DEAD = 36.0


def hinge_keys(tolerance) -> tuple:
    """`(sigma, width)` that hold a constrained layer within `tolerance` of its limit."""
    return float(tolerance) / FRACTION, float(tolerance) / FRACTION


class Constraint:
    """One linearization's one-sided rows before the hinge: each row's `z`, the amount over its limit, and
    `D = dz / dstate`, at the linearization's state."""

    def __init__(self, z, D, sigma, width):
        self.z = np.asarray(z, dtype="float64")
        self.D = np.asarray(D, dtype="float64")
        self.sigma, self.width = float(sigma), float(width)

    @classmethod
    def join(cls, parts):
        parts = [p for p in parts if p is not None]
        if not parts:
            return None
        if len({(p.sigma, p.width) for p in parts}) != 1:
            raise ValueError("the one-sided rows of one fit share their sigma and width")
        return cls(np.concatenate([p.z for p in parts]), np.vstack([p.D for p in parts]), parts[0].sigma, parts[0].width)

    def predicted(self, dx=None) -> np.ndarray:
        """`z` at the linearization's state plus `dx`, by the rows' own operator."""
        return self.z if dx is None else self.z + self.D @ dx

    def block(self, dx=None) -> Blocks:
        """The rows with the hinge taken at the state plus `dx`, written about the linearization's own state like
        every other row: `h + H d` is the hinge's tangent at `dx`, evaluated at `d`. Rows more than `DEAD` widths
        inside their limit are left out."""
        shift = np.zeros(self.z.size) if dx is None else self.D @ dx
        u = (self.z + shift) / self.width
        live = u > -DEAD
        s = self.width * np.logaddexp(0.0, u[live])
        ds = expit(u[live])
        H = ds[:, None] * self.D[live]
        n = int(live.sum())
        return Blocks(np.zeros(n), s - ds * shift[live], H, np.eye(n) * self.sigma ** 2, np.array([GROUP] * n))


def _at_nodes(p, values, nodes):
    """Linear in `ln p` from levels `p` (increasing) to `nodes` inside them: `(values at nodes, weights)`."""
    x, xn = np.log(p), np.log(nodes)
    k = np.clip(np.searchsorted(x, xn, side="right") - 1, 0, x.size - 2)
    a = (xn - x[k]) / (x[k + 1] - x[k])
    W = np.zeros((nodes.size, p.size))
    W[np.arange(nodes.size), k] = 1.0 - a
    W[np.arange(nodes.size), k + 1] = a
    return W @ values, W


def settle(G, z, sigma, width, moved=0.01, iterations=200) -> tuple:
    """The one-sided rows settled on one linearization (the module's note): the `v` that minimizes
    `v^T G v / 2 + sum (s(z + G v) / sigma)^2 / 2`, by Newton's method with the hinge's own curvature and a
    backtracking line search; the cost is convex, so the minimum is the only one. `G = D C D^T` is the rows'
    covariance under the observations and the prior, `z` their values at that Gaussian's mean. Ends when a step
    moves no row by `moved` widths. Returns `(v, iterations used)`."""
    G = np.asarray(G, dtype="float64")
    z = np.asarray(z, dtype="float64")
    v = np.zeros(z.size)

    def parts(at):
        u = (z + G @ at) / width
        s = width * np.logaddexp(0.0, u)
        ds = expit(u)
        return u, s, ds

    def cost(at, s):
        return 0.5 * float(at @ (G @ at)) + 0.5 * float(np.sum((s / sigma) ** 2))

    u, s, ds = parts(v)
    now = cost(v, s)
    for count in range(1, iterations + 1):
        live = u > -DEAD
        g = s * ds / sigma ** 2
        W = (ds ** 2 + s * ds * (1.0 - ds) / width) / sigma ** 2
        step = -v.copy()
        if live.any():
            n = int(live.sum())
            right = -(v + g)[live] - W[live] * (G[np.ix_(live, ~live)] @ step[~live])
            step[live] = np.linalg.solve(np.eye(n) + W[live, None] * G[np.ix_(live, live)], right)
        slope = float((v + g) @ (G @ step))
        size = 1.0
        while True:
            trial = v + size * step
            u_t, s_t, ds_t = parts(trial)
            value = cost(trial, s_t)
            if value <= now + 1.0e-4 * size * slope or size < 1.0e-12:
                break
            size *= 0.5
        change = float(np.max(np.abs(G @ (trial - v))))
        v, u, s, ds, now = trial, u_t, s_t, ds_t, value
        if change < moved * width:
            return v, count
    raise RuntimeError(f"the one-sided rows did not settle in {iterations} Newton steps; the last moved a row by {change:.3g}")


class Stability:
    def __init__(self, sigma, width, composition, latitudes_deg: dict, anchor, anchor_latitude_deg, nodes_Pa):
        self.sigma = float(sigma)
        self.width = float(width)
        self.composition = composition
        self.latitudes_deg = dict(latitudes_deg)
        self.anchor_p, self.anchor_lnT = np.asarray(anchor[0], dtype="float64"), np.log(np.asarray(anchor[1], dtype="float64"))
        self.anchor_latitude_deg = float(anchor_latitude_deg)
        self.nodes = np.sort(np.asarray(nodes_Pa, dtype="float64"))
        self.active = {}
        self.source = {}

    def kappa(self, p_lo, p_hi, lnT_lo, lnT_hi, latitude_deg):
        mid_p, mid_T = np.sqrt(p_lo * p_hi), np.exp(0.5 * (lnT_lo + lnT_hi))
        return MOLAR_GAS_CONSTANT / hc.mixture_cp(self.composition, mid_p, latitude_deg, mid_T, "normal")

    def layers(self, p, lnT):
        """The nodes inside both the delivered profile and the anchor, and each layer's `(slope, excess)` for the
        delivered profile and for the anchor."""
        nodes = self.nodes[(self.nodes >= max(p[0], self.anchor_p[0])) & (self.nodes <= min(p[-1], self.anchor_p[-1]))]
        dx = np.diff(np.log(nodes))
        return nodes, dx

    def anchor_excess(self, nodes, dx):
        lnT_a, _ = _at_nodes(self.anchor_p, self.anchor_lnT, nodes)
        slope = np.diff(lnT_a) / dx
        return slope - self.kappa(nodes[:-1], nodes[1:], lnT_a[:-1], lnT_a[1:], self.anchor_latitude_deg)

    def block(self, delivered: dict, n_state: int) -> Blocks:
        """Every layer's row at this linearization; `delivered` is `RadioTargets.delivered`'s with the wind nodes."""
        ys, hs, rows = [], [], []
        self.active, self.source = {}, {}
        for name, (p, lnT, _, _, H) in delivered.items():
            if H is None:
                raise ValueError("the stability constraint needs the delivered rows on the wind grid (H_forward)")
            good = np.isfinite(lnT)
            p, lnT, H = p[good], lnT[good], H[good]
            nodes, dx = self.layers(p, lnT)
            lnT_n, W = _at_nodes(p, lnT, nodes)
            H_n = W @ H
            slope = np.diff(lnT_n) / dx
            excess = slope - self.kappa(nodes[:-1], nodes[1:], lnT_n[:-1], lnT_n[1:], self.latitudes_deg[name])
            e_a = self.anchor_excess(nodes, dx)
            z = excess - np.maximum(e_a, 0.0)
            u = z / self.width
            s = self.width * np.logaddexp(0.0, u)
            ds = expit(u)
            on = z > 0
            self.active[name] = {"p_lo": nodes[:-1][on], "p_hi": nodes[1:][on], "z": z[on], "penalty": s[on]}
            src = e_a > 0
            self.source[name] = {"p_lo": nodes[:-1][src], "p_hi": nodes[1:][src], "anchor": e_a[src], "delivered": excess[src]}
            ys.append(np.zeros(z.size))
            hs.append(s)
            rows.append(ds[:, None] * (H_n[1:] - H_n[:-1]) / dx[:, None])
        y = np.concatenate(ys)
        return Blocks(y, np.concatenate(hs), np.vstack(rows), np.eye(y.size) * self.sigma ** 2, np.array([GROUP] * y.size))

    def constraint(self, delivered: dict) -> Constraint:
        """The same layers as `block`, before the hinge (`Constraint`)."""
        zs, rows = [], []
        self.active, self.source = {}, {}
        for name, (p, lnT, _, _, H) in delivered.items():
            if H is None:
                raise ValueError("the stability constraint needs the delivered rows on the wind grid (H_forward)")
            good = np.isfinite(lnT)
            p, lnT, H = p[good], lnT[good], H[good]
            nodes, dx = self.layers(p, lnT)
            lnT_n, W = _at_nodes(p, lnT, nodes)
            H_n = W @ H
            excess = np.diff(lnT_n) / dx - self.kappa(nodes[:-1], nodes[1:], lnT_n[:-1], lnT_n[1:], self.latitudes_deg[name])
            e_a = self.anchor_excess(nodes, dx)
            z = excess - np.maximum(e_a, 0.0)
            on, src = z > 0, e_a > 0
            self.active[name] = {"p_lo": nodes[:-1][on], "p_hi": nodes[1:][on], "z": z[on],
                                 "penalty": self.width * np.logaddexp(0.0, z[on] / self.width)}
            self.source[name] = {"p_lo": nodes[:-1][src], "p_hi": nodes[1:][src], "anchor": e_a[src], "delivered": excess[src]}
            zs.append(z)
            rows.append((H_n[1:] - H_n[:-1]) / dx[:, None])
        return Constraint(np.concatenate(zs), np.vstack(rows), self.sigma, self.width)

    def report(self) -> str:
        parts = []
        for name, a in self.active.items():
            if a["z"].size:
                parts.append(f"{name}: " + ", ".join(f"{lo / 100:.0f} to {hi / 100:.0f} mbar +{z:.4f}"
                                                     for lo, hi, z in zip(a["p_lo"], a["p_hi"], a["z"])))
        return "; ".join(parts) if parts else "none"

    def report_source(self) -> str:
        """Excess already in the anchor, reported not penalized: the anchor's and the delivered profile's."""
        parts = []
        for name, a in self.source.items():
            if a["anchor"].size:
                parts.append(f"{name}: " + ", ".join(f"{lo / 100:.0f} to {hi / 100:.0f} mbar anchor +{ea:.4f} delivered {ed:+.4f}"
                                                     for lo, hi, ea, ed in zip(a["p_lo"], a["p_hi"], a["anchor"], a["delivered"])))
        return "; ".join(parts) if parts else "none"


class FieldStability:
    """The rows at every delivered latitude, against the adiabat itself (the module's note). One layer of the wind
    grid at one latitude is one row; `excess` keeps every layer's `z` on the full `(latitude, layer)` grid, NaN
    where a column does not span the layer."""

    def __init__(self, sigma, width, tolerance, composition, latitudes_deg, anchor_latitude_deg, nodes_Pa):
        self.sigma, self.width, self.tolerance = float(sigma), float(width), float(tolerance)
        self.composition = composition
        self.latitudes_deg = np.sort(np.asarray(latitudes_deg, dtype="float64"))
        self.anchor_latitude_deg = float(anchor_latitude_deg)
        self.nodes = np.sort(np.asarray(nodes_Pa, dtype="float64"))
        self.excess = None       #: `z` at the last linearization, `(latitude, layer)`
        self.rows = None         #: the row of each `(latitude, layer)`, -1 where there is none

    def constraint(self, basis, latitudes_deg, labels_Pa, pressure_Pa, temperature_K, unit_weight, lat_wind,
                   wind_change=None) -> Constraint:
        """`pressure_Pa` and `temperature_K` are the product's section, `(latitude, level)` on the isobars
        `labels_Pa`; `unit_weight` is `balance_weight` with T = 1 on those labels, `(level, wind latitude)`. The
        operator is the fit's own for a target, `int w Delta s dphi` from the reference along the isobar with the
        shear as the forward run sees it, the temperature on the path the section's. With `wind_change`
        (`gradient.WindTermChange` on the labels) the rows carry the wind term's change with the whole state too,
        as the targets' do."""
        latitudes = np.asarray(latitudes_deg, dtype="float64")
        if not np.array_equal(latitudes, self.latitudes_deg):
            raise ValueError("the section is not on the constraint's latitudes")
        labels = np.asarray(labels_Pa, dtype="float64")
        T = np.asarray(temperature_K, dtype="float64")
        T_wind = np.stack([np.interp(lat_wind, latitudes, T[:, j]) for j in range(labels.size)])
        weight = unit_weight / T_wind
        x_forward = basis.x_matrix_forward(labels, self.nodes)
        layers = self.nodes.size - 1
        self.excess = np.full((latitudes.size, layers), np.nan)
        self.rows = np.full((latitudes.size, layers), -1)
        zs, rows, count = [], [], 0
        from casspian.tools.estimation.radio import path_integral

        for i, latitude in enumerate(latitudes):
            p = np.asarray(pressure_Pa[i], dtype="float64")
            order = np.argsort(p)
            p, lnT = p[order], np.log(T[i][order])
            inside = (self.nodes >= p[0]) & (self.nodes <= p[-1])
            nodes = self.nodes[inside]
            if nodes.size < 2:
                continue
            dx = np.diff(np.log(nodes))
            lnT_n, W = _at_nodes(p, lnT, nodes)
            slope = np.diff(lnT_n) / dx
            mid_p, mid_T = np.sqrt(nodes[:-1] * nodes[1:]), np.exp(0.5 * (lnT_n[:-1] + lnT_n[1:]))
            kappa = MOLAR_GAS_CONSTANT / hc.mixture_cp(self.composition, mid_p, float(latitude), mid_T, "normal")
            z = slope - kappa
            H = basis.row(path_integral(lat_wind, weight, basis, self.anchor_latitude_deg, float(latitude)), x_forward)
            if wind_change is not None:
                H = basis.pad(H) + wind_change.rows(basis, self.anchor_latitude_deg, float(latitude))
            H = H[order]
            H_n = W @ H
            first = int(np.flatnonzero(inside)[0])
            self.excess[i, first:first + z.size] = z
            self.rows[i, first:first + z.size] = np.arange(count, count + z.size)
            count += z.size
            zs.append(z)
            rows.append((H_n[1:] - H_n[:-1]) / dx[:, None])
        return Constraint(np.concatenate(zs), np.vstack(rows), self.sigma, self.width)

    def measure(self, pressure_Pa, temperature_K) -> np.ndarray:
        """`z` alone for a section on the constraint's latitudes, `(latitude, layer)`, as `constraint` takes it;
        nothing of the last linearization is changed."""
        out = np.full((self.latitudes_deg.size, self.nodes.size - 1), np.nan)
        for i, latitude in enumerate(self.latitudes_deg):
            margins = hc.stability_margins(pressure_Pa[i], temperature_K[i], self.composition, float(latitude), self.nodes)
            if margins["margin"].size:
                first = int(np.searchsorted(self.nodes, margins["pressure_top_Pa"][0] * (1.0 - 1e-12)))
                out[i, first:first + margins["margin"].size] = -margins["margin"]
        return out
