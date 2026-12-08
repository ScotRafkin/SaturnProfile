"""Observation type: temperature gradients along isobars. SPEC_19 section 2 item 3, section 3 deliverable 2.

**Data.** Any number of datasets, each a plain table of temperatures at printed levels with a property file
(SPEC_24 section 5). A row is `d ln T / dphi_c` from `local_fit.fit` of a dataset's points at a level, the
derivative of the fitted value with the smooth window as the base run's shear uses it (SPEC_13), sampled every
`sample_deg`. A row where no data point lies within `gap_deg` is not made: there the fit only bridges, and a bridge
is not a measurement (REVIEW_21_step0 ruling 7). Nothing else is omitted: near the equator the operator's own
weight, which `w` drives toward zero, says how little a row carries (SPEC_21 section 1 item 9). A group is one
dataset at one level, labeled by the data file's stem and the printed level.
**Operator.** The model's balance, `(d ln T / dphi)_p = w s + a`, with
`a = -(2 Omega_abs cos(phi) / g) (du/dphi)_p` (`tools.iris.iris_wind` module docstring), averaged uniformly in `ln p`
over a layer centered on the level. The layer's thickness is the data's own property, the vertical width of a
retrieval, read from the dataset's property file for each level (`layer_thickness_ln_p`; half a scale height for
IRIS, whose values "represent mean values for atmospheric layers approximately one-half scale height thick",
Conrath and Pirraglia 1983, Fig. 1). Linear in the shear with the wind held, as `balance_weight` is; `T` is the
fit's.
**Error.** The standard error of the fit's gradient, independent row to row: from the scatter about the fit
(SPEC_10) or, where the table carries a `temperature_uncertainty_K` column, the stated errors carried through
the same fit (SPEC_24 section 11a item E). And, as the general rules
of the design note v0.6 section 4 make them, two correlated parts:
* **An uncertain level.** Where a level's placement is uncertain (IRIS's top level, 110 mbar to Lindal and 150 to
  Conrath and Pirraglia), one label serves every row at that level, so the error is rank one: the vector `d` of
  the operator's change across the range, scaled for a uniform range, `d d^T / 12`, recomputed each pass
  (REVIEW_21_step0 ruling 8). The range is the data's property, read at ingest.
* **A systematic part,** correlated over a long distance in latitude, sized by the consistency check after a
  first fit (SPEC_21 section 1 item 7); its size is the fit's, its length and form each dataset's entry's.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from casspian.lib import geoid as gd
from casspian.lib.gravity import g_eff_radial, omega_abs
from casspian.tools.estimation import local_fit
from casspian.tools.estimation.prior import correlation
from casspian.tools.estimation.solver import Blocks

#: Gauss-Legendre in `ln p` on each piece of a layer: the shear is a cubic spline with knots `PIECE_LN_P` apart, and
#: a layer thicker than that is cut into equal pieces no thicker, so that the count of points follows the width.
_NODES, _QUADRATURE = np.polynomial.legendre.leggauss(5)
PIECE_LN_P = 0.5


def _pieces(thickness) -> int:
    return max(1, int(np.ceil(float(thickness) / PIECE_LN_P - 1e-9)))


def layer_pressures(pressure_Pa, thickness) -> np.ndarray:
    """The pressures at which the layer of `thickness` in `ln p` centered on `pressure_Pa` is sampled, with
    `layer_weights`."""
    pieces = _pieces(thickness)
    h = float(thickness) / pieces
    centers = (np.arange(pieces) - 0.5 * (pieces - 1)) * h
    return float(pressure_Pa) * np.exp((centers[:, None] + 0.5 * h * _NODES[None, :]).ravel())


def layer_weights(thickness) -> np.ndarray:
    """The weights of `layer_pressures`: a uniform mean in `ln p`."""
    pieces = _pieces(thickness)
    return np.tile(_QUADRATURE / 2.0 / pieces, pieces)


@dataclass(frozen=True)
class Level:
    name: str                 #: the group label
    pressure_Pa: float
    indices: np.ndarray       #: the points, as indices of the wind's latitude grid
    y: np.ndarray             #: d ln T / dphi_c, per radian
    sigma: np.ndarray
    temperature_K: np.ndarray
    thickness: float          #: the layer's thickness in `ln p`, the data's own
    systematic_length_deg: float   #: the latitude correlation a systematic part of this group takes, and its form
    systematic_form: str
    range_Pa: tuple = None    #: the pressures its placement may take, `(low, high)`, or None

    def placements(self) -> list:
        """Each layer this level needs, as `(center Pa, thickness)`: its own, and its range's ends."""
        centers = [self.pressure_Pa] + ([] if self.range_Pa is None else list(self.range_Pa))
        return [(float(center), self.thickness) for center in centers]


def read_levels(table, stem, levels, lat_c, lat_g, sample_deg, gap_deg, thickness, systematic, ranges=None) -> list:
    """One dataset's levels. `table` is its rows (`latitude_planetographic_deg`, `pressure_mbar`, `temperature_K`
    and, where the source states errors, `temperature_uncertainty_K`); `stem` the data file's, the groups' label.
    `levels` maps a printed level (mbar) to its pressure (Pa), `thickness` to its layer's thickness in `ln p`, and
    `ranges` to the `(low, high)` pressures (Pa) its placement may take. `lat_c`, `lat_g` are the wind's grid.
    `systematic` is `(length in deg, form)`."""
    per_rad = np.gradient(lat_g, lat_c) * (180.0 / np.pi)
    ranges = ranges or {}
    stated = "temperature_uncertainty_K" in (table.dtype.names or ())
    out = []
    # Rows at the grid latitudes nearest the multiples of `sample_deg`: the multiples themselves where the grid
    # holds them (SPEC_24 section 11j item 4: a spacing need not be a multiple of the grid's step).
    multiples = sample_deg * np.arange(np.ceil(lat_c.min() / sample_deg - 1e-9), np.floor(lat_c.max() / sample_deg + 1e-9) + 1)
    on_sample = np.zeros(lat_c.size, dtype=bool)
    on_sample[np.argmin(np.abs(lat_c[:, None] - multiples[None, :]), axis=0)] = True
    for printed, pressure in levels.items():
        rows = table["pressure_mbar"] == printed
        if not rows.any():
            raise ValueError(f"{stem}: no row at the printed level {printed:g} mbar")
        if printed not in thickness:
            raise ValueError(f"{stem}: its property file gives no layer_thickness_ln_p for {printed:g} mbar")
        data = table["latitude_planetographic_deg"][rows]
        result = local_fit.fit(data, table["temperature_K"][rows], grid=lat_g, window="smooth",
                               uncertainty=table["temperature_uncertainty_K"][rows] if stated else None)
        slope = local_fit.derivative_of_value(result.value_K, lat_g)
        near = np.min(np.abs(lat_g[:, None] - data[None, :]), axis=1) <= gap_deg
        use = on_sample & near & np.isfinite(slope) & (np.abs(lat_c) < 90.0)
        T = result.value_K[use]
        span = ranges.get(printed)
        out.append(Level(f"{stem} {printed:g} mbar", float(pressure), np.flatnonzero(use),
                         slope[use] * per_rad[use] / T,
                         result.gradient_error_K_per_deg[use] * per_rad[use] / T, T, float(thickness[printed]),
                         float(systematic[0]), str(systematic[1]),
                         None if span is None else (float(span[0]), float(span[1]))))
    return out


def wind_term_parts(wind, gravity, rotation, pressure_Pa) -> tuple:
    """`(a, A0, A1)` on the wind's latitude grid at one level: the balance's part that the wind itself carries, and
    its change with the wind there, `delta a = A0 delta u + A1 d(delta u)/dphi` (SPEC_24 section 11a item G), with
    `A1 = -2 Omega_abs cos(phi) / g` and `A0 = -(2 / (g r)) (du/dphi)_p`, the change of `Omega_abs` with the wind.
    `g` and the surface are held, as `balance_weight` holds them.

    The wind's value is read linearly in `ln p` between the file's nodes, whatever the fit's forward runs' reading:
    it is the value that enters, not the shear, and the spline through the same nodes differs from it by 0.25 m/s at
    most (REPORT_22_step2c section 3; REVIEW_23_step0 section 4)."""
    lat = np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")
    phi = np.radians(lat)
    grid = np.asarray(wind["pressure_Pa"].values, dtype="float64")
    rising = np.argsort(np.log(grid))
    u_grid = np.asarray(wind["u_total_ms"].values, dtype="float64")
    u = np.array([np.interp(np.log(pressure_Pa), np.log(grid[rising]), row[rising]) for row in u_grid])
    Omega = float(rotation["angular_rate_rad_s"])
    GM, R_norm = float(gravity["GM_m3s2"]), float(gravity["normalization_radius_m"])
    J, degrees = np.asarray(gravity["J"].values, dtype="float64"), np.asarray(gravity["degree"].values)
    r = np.asarray(gd.wind_geoid(phi, R_norm, "equatorial_radius", lambda x, u=u: np.interp(x, phi, u),
                                 Omega, GM, J, degrees, R_norm).radius, dtype="float64")
    g = g_eff_radial(u, r, phi, Omega, GM, J, degrees, R_norm)
    slope = np.gradient(u, phi)
    return (-2.0 * omega_abs(u, r, phi, Omega) * np.cos(phi) / g * slope,
            -2.0 / (g * r) * slope, -2.0 * omega_abs(u, r, phi, Omega) * np.cos(phi) / g)


def wind_term(wind, gravity, rotation, pressure_Pa) -> np.ndarray:
    """`a` on the wind's latitude grid at one level (`wind_term_parts`)."""
    return wind_term_parts(wind, gravity, rotation, pressure_Pa)[0]


def path_wind_term(lat_wind, A0, A1, functions, start, end) -> np.ndarray:
    """`int_start^end delta a dphi` (radians) for a unit of each of `functions`, `(level, function)`, oriented from
    `start` to `end`: the wind term's change along a path with the state (SPEC_24 section 11a item G).

    `A0`, `A1` are `wind_term_parts`' on `(level, wind latitude)`; `functions` are the wind's latitude functions on
    the wind's grid, `(wind latitude, function)`. `delta a` is formed on the grid as `a` itself is, the derivative
    in latitude by the grid's own differences, and read linearly between the grid's latitudes; the path's ends are
    nodes of the integral, as in `radio.path_integral`."""
    lo, hi = min(start, end), max(start, end)
    nodes = np.concatenate([[lo], lat_wind[(lat_wind > lo) & (lat_wind < hi)], [hi]])
    x = np.radians(nodes)
    trapezoid = np.zeros(nodes.size)
    trapezoid[:-1] += 0.5 * np.diff(x)
    trapezoid[1:] += 0.5 * np.diff(x)
    k = np.clip(np.searchsorted(lat_wind, nodes, side="right") - 1, 0, lat_wind.size - 2)
    part = (nodes - lat_wind[k]) / (lat_wind[k + 1] - lat_wind[k])
    onto = np.zeros(lat_wind.size)
    np.add.at(onto, k, trapezoid * (1.0 - part))
    np.add.at(onto, k + 1, trapezoid * part)
    used = np.flatnonzero(onto)
    slopes = np.gradient(functions, np.radians(lat_wind), axis=0)
    out = (A0[:, used] * onto[used]) @ functions[used] + (A1[:, used] * onto[used]) @ slopes[used]
    return out if end > start else -out


@dataclass(frozen=True)
class WindTermChange:
    """The wind term's change with the whole state on a set of isobars, at one linearization: what `path_wind_term`
    needs, and the wind's own change with the state there, `delta u = sum c_ij B_i(phi) XI_j(p) + sum r_k Bref_k(phi)`."""
    lat_wind: np.ndarray       #: the wind's latitude grid
    A0: np.ndarray             #: `wind_term_parts`' on `(level, wind latitude)`
    A1: np.ndarray
    lat_functions: np.ndarray  #: the shear's latitude functions on the wind's grid, `(wind latitude, n_lat)`
    x_integral: np.ndarray     #: the wind's change per unit of each `ln p` function at each level, `(level, n_x)`
    ref_functions: np.ndarray = None   #: the reference wind's functions on the wind's grid, or None where it is held

    @classmethod
    def build(cls, basis, lat_wind, pressure_Pa, nodes_Pa, parts):
        """`pressure_Pa` are the isobars; `nodes_Pa` the wind file's pressure nodes, between which the wind is read
        linearly in `ln p` (`wind_term_parts`); `parts` its `(a, A0, A1)` at each isobar."""
        nodes = np.sort(np.asarray(nodes_Pa, dtype="float64"))
        integral = basis.x_integral(nodes)
        x = np.log(np.asarray(pressure_Pa, dtype="float64"))
        return cls(lat_wind, np.stack([v[1] for v in parts]), np.stack([v[2] for v in parts]), basis.lat_matrix(lat_wind),
                   np.stack([np.interp(x, np.log(nodes), integral[:, j]) for j in range(basis.n_x)], axis=1),
                   basis.ref_matrix(lat_wind) if basis.n_ref else None)

    def rows(self, basis, start, end) -> np.ndarray:
        """`d(int_start^end a dphi) / d(state)` on each isobar, `(level, total)`."""
        out = basis.row(path_wind_term(self.lat_wind, self.A0, self.A1, self.lat_functions, start, end), self.x_integral)
        if self.ref_functions is None:
            return out
        return np.hstack([out, path_wind_term(self.lat_wind, self.A0, self.A1, self.ref_functions, start, end)])


@dataclass(frozen=True)
class Systematic:
    """A level's systematic part: its size in `d ln T / dphi` per radian, and its correlation in latitude."""
    sigma: float
    length_deg: float
    form: str


class TemperatureGradients:
    def __init__(self, levels, systematic=None):
        self.levels = list(levels)
        self.systematic = dict(systematic or {})

    def size(self, sizes) -> None:
        """Give each group its systematic part of the size `sizes` names, with the group's own length and form; a
        group whose size is zero or not finite has none."""
        self.systematic = {v.name: Systematic(float(sizes[v.name]), v.systematic_length_deg, v.systematic_form)
                           for v in self.levels if np.isfinite(sizes.get(v.name, 0.0)) and sizes.get(v.name, 0.0) > 0.0}

    def placements(self):
        """Every layer the rows need, as `(center Pa, thickness)`: each level's own, and its range's ends."""
        return sorted({placement for level in self.levels for placement in level.placements()})

    @staticmethod
    def _operator(basis, state, level, lat_part, at):
        """`H` and `h` of one level's rows with the layer centered at the pressure `at` describes."""
        unit, terms, pressure = at
        x_parts = basis.x_matrix(layer_pressures(pressure, level.thickness))
        n = level.indices.size
        H = np.zeros((n, basis.size))
        term = np.zeros(n)
        for q, quadrature in enumerate(layer_weights(level.thickness)):
            w = unit[q, level.indices] / level.temperature_K
            H += quadrature * basis.row(lat_part * w[:, None], np.repeat(x_parts[q:q + 1], n, axis=0))
            term += quadrature * terms[q, level.indices]
        return H, H @ state + term

    def block(self, basis, state, at, lat_wind) -> Blocks:
        """The term at one linearization. `at` maps a layer, `(center Pa, thickness)`, to `(unit_weight, wind_terms,
        pressure)`, `balance_weight` with T = 1 and the matching `a` at its `layer_pressures`, each `(node,
        latitude)`."""
        ys, hs, rows, groups, Rs = [], [], [], [], []
        for level in self.levels:
            lat = lat_wind[level.indices]
            lat_part = basis.lat_matrix(lat)
            H, h = self._operator(basis, state, level, lat_part, at[(level.pressure_Pa, level.thickness)])
            R = np.diag(level.sigma ** 2)
            if level.range_Pa is not None:
                _, low = self._operator(basis, state, level, lat_part, at[(level.range_Pa[0], level.thickness)])
                _, high = self._operator(basis, state, level, lat_part, at[(level.range_Pa[1], level.thickness)])
                d = high - low
                R = R + np.outer(d, d) / 12.0
            part = self.systematic.get(level.name)
            if part is not None and part.sigma > 0.0:
                R = R + part.sigma ** 2 * correlation(lat[:, None] - lat[None, :], part.length_deg, part.form)
            ys.append(level.y)
            hs.append(h)
            rows.append(H)
            groups += [level.name] * lat.size
            Rs.append(R)
        n = sum(r.shape[0] for r in Rs)
        R = np.zeros((n, n))
        start = 0
        for r in Rs:
            R[start:start + r.shape[0], start:start + r.shape[0]] = r
            start += r.shape[0]
        return Blocks(np.concatenate(ys), np.concatenate(hs), np.vstack(rows), R, np.array(groups))

    def shape(self, group, lat_wind):
        """The latitude correlation a systematic part in this group would take."""
        level = next(v for v in self.levels if v.name == group)
        lat = lat_wind[level.indices]
        return correlation(lat[:, None] - lat[None, :], level.systematic_length_deg, level.systematic_form)
