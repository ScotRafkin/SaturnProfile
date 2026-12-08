"""The two constants frozen per profile: the anchor latitude `phi_c` and the anchor radius `r0`.

SPEC_02 Step 2; handoff section 9A; SPEC_01 Steps 5 to 7. Built from `lib` only, on the
source's own G, R, W, D and T, as `lib.control.load_reduction_inputs` delivered them.

This module is the `refrac` boundary for angles. The manifest states its fixed point tolerance
in degrees and kind T states the label latitude in degrees; both are converted to radians here,
once, and everything passed into `lib` and kept in the record is in radians.

**The anchor radius is marched, never interpolated** (SPEC_01 v0.7). Every surface evaluation
inside the fixed point is a full anchored march of Eq. B3 with the iterate's latitude inserted
as a node, and `r0` is the radius at the node `phi_c` of one final march. That final march is
also the surface whose polar radii, asymmetry and anchoring residual the record carries, so
every geoid number in the record describes the one surface `r0` was read from.

The no wind values are computed alongside for the record and are not used: the same fixed
point on `lib.geoid.reference_geoid`, solved at each iterate, which are the handoff section
9A.8 numbers. The difference between the two pairs is the effect of the wind on the anchor.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from scipy.interpolate import CubicSpline

from casspian.lib import geoid as gd
from casspian.lib import latitude as lat
from casspian.lib.control import ReductionInputs, ReductionManifest
from casspian.lib.gravity import g_eff_vector, validated_degrees
from casspian.lib.windfield import VERTICAL_READINGS

__all__ = [
    "AnchorConvergenceError",
    "FrozenAnchor",
    "GeoidSetup",
    "freeze_anchor",
    "geoid_setup",
    "wind_column",
    "wind_of_latitude",
]


class AnchorConvergenceError(RuntimeError):
    """The anchor latitude fixed point did not reach the manifest tolerance."""


@dataclass(frozen=True)
class FrozenAnchor:
    """The frozen pair and everything needed to say how it was reached. Angles in radians."""

    phi_g_rad: float
    phi_c_rad: float
    psi_rad: float
    r0_m: float
    u_at_phi_c_ms: float
    iterates_rad: np.ndarray
    iteration_count: int
    final_step_rad: float
    tolerance_rad: float
    fixed_point_closure_rad: float
    anchor_rule: str
    anchor_surface_Pa: float
    anchor_quantity: str
    r_anchor_m: float
    north_start_m: float
    polar_north_m: float
    polar_south_m: float
    polar_asymmetry_m: float
    anchor_residual_m: float
    equator_radius_m: float
    nowind_phi_c_rad: float
    nowind_psi_rad: float
    nowind_r0_m: float
    nowind_iterates_rad: np.ndarray


@dataclass(frozen=True)
class GeoidSetup:
    """What every anchored march of a reduction shares, read once from the inputs."""

    constants: tuple
    r_anchor_m: float
    flattening: float
    anchor_rule: str
    tol_m: float
    u_of_phi: Callable
    #: Where the no wind reference geoid passes through the anchor radius: the pole for the
    #: polar rules, the equator for `equatorial_radius` (SPEC_02 v0.8 Step 6).
    reference_anchor_latitude_rad: float = float(np.pi / 2)

    def march(self, phi, r_anchor_m=None):
        """One anchored march of Eq. B3 with `phi` (radians) inserted as nodes.

        `r_anchor_m` overrides the anchor radius, which the propagation of SPEC_02 Step 3 uses
        for its central difference; the anchor radius of the reduction itself is never
        overridden.
        """
        anchor = self.r_anchor_m if r_anchor_m is None else float(r_anchor_m)
        return gd.wind_geoid(np.atleast_1d(np.asarray(phi, dtype="float64")), anchor,
                             self.anchor_rule, self.u_of_phi, *self.constants, tol_m=self.tol_m)


def wind_of_latitude(wind):
    """`u(phi_c)` on the reference level of a kind W dataset, as a callable in radians.

    Linear in planetocentric latitude on the file's own grid. The wind the model runs on carries
    both poles as nodes with exactly zero wind (SPEC_00 section 6.6, checked by the loaders of
    `lib.control`), so the callable is zero at the poles by the file's own values and needs no
    rule of its own. Returns an array shaped like its argument, as `lib.geoid.wind_geoid`
    requires.
    """
    latitude = np.radians(np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64"))
    pressure = np.asarray(wind["pressure_Pa"].values, dtype="float64")
    reference = float(wind["reference_level_pressure_Pa"])
    column = int(np.flatnonzero(pressure == reference)[0])
    u = np.asarray(wind["u_total_ms"].values, dtype="float64")[:, column]
    order = np.argsort(latitude)
    latitude, u = latitude[order], u[order]

    def u_of_phi(phi):
        phi = np.asarray(phi, dtype="float64")
        return np.reshape(np.interp(phi, latitude, u), phi.shape)

    return u_of_phi


def wind_column(wind, phi_rad, pressure_Pa, vertical="linear"):
    """`u_total` of a kind W dataset at the planetocentric latitude `phi_rad` and at each of `pressure_Pa`: the wind
    above and below an anchor (SPEC_24 section 11n).

    Linear in latitude on the file's own grid at each of its pressure nodes, as `wind_of_latitude` reads the
    reference level, then read in `ln p` between the nodes by `vertical`, one of `lib.windfield.VERTICAL_READINGS`:
    the same field `lib.windfield.WindField` returns. Under the linear reading a file whose wind does not change
    with pressure returns `wind_of_latitude`'s value at every pressure exactly. A pressure outside the file's grid
    is refused."""
    if vertical not in VERTICAL_READINGS:
        raise ValueError(f"the wind's vertical reading {vertical!r} is not one of {VERTICAL_READINGS}")
    latitude = np.radians(np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64"))
    nodes = np.asarray(wind["pressure_Pa"].values, dtype="float64")
    u = np.asarray(wind["u_total_ms"].values, dtype="float64")
    in_latitude, in_pressure = np.argsort(latitude), np.argsort(nodes)
    nodes = nodes[in_pressure]
    at = np.asarray(pressure_Pa, dtype="float64")
    if at.min() < nodes[0] or at.max() > nodes[-1]:
        raise ValueError(f"the wind is asked for between {at.min():g} and {at.max():g} Pa, outside the file's grid "
                         f"[{nodes[0]:g}, {nodes[-1]:g}] Pa; the field is not extended")
    column = np.array([np.interp(float(phi_rad), latitude[in_latitude], u[in_latitude, k]) for k in in_pressure])
    if vertical == "spline":
        return CubicSpline(np.log(nodes), column, bc_type="not-a-knot")(np.log(at))
    return np.interp(np.log(at), np.log(nodes), column)


def geoid_setup(inputs: ReductionInputs, manifest: ReductionManifest) -> GeoidSetup:
    """The harmonic set, rotation, anchor radius, seed flattening and wind of a reduction."""
    gravity, geodesy = inputs.gravity, inputs.geodesy
    constants = (
        float(inputs.rotation["angular_rate_rad_s"]),
        float(gravity["GM_m3s2"]),
        np.asarray(gravity["J"].values, dtype="float64"),
        validated_degrees(gravity["degree"].values),
        float(gravity["normalization_radius_m"]),
    )
    surfaces = np.asarray(geodesy["surface_pressure_Pa"].values, dtype="float64")
    row = int(np.flatnonzero(surfaces == manifest.anchor_surface_Pa)[0])
    return GeoidSetup(
        constants=constants,
        r_anchor_m=float(geodesy[manifest.anchor_quantity].values[row]),
        flattening=float(geodesy["oblateness"].values[row]),
        anchor_rule=manifest.anchor_rule,
        tol_m=manifest.convergence_m,
        u_of_phi=wind_of_latitude(inputs.wind),
        reference_anchor_latitude_rad=0.0 if manifest.anchor_rule == "equatorial_radius"
        else float(np.pi / 2),
    )


def _final_step(iterates):
    """The size of the last fixed point update, in radians."""
    if len(iterates) < 2:
        return float("inf")
    return float(abs(iterates[-1][0] - iterates[-2][0]))


def freeze_anchor(inputs: ReductionInputs, manifest: ReductionManifest) -> FrozenAnchor:
    """Solve for `phi_c` and `r0` on the wind included geoid. SPEC_02 Step 2.

    1. `u_of_phi` from the kind W reference level.
    2. The wind geoid by `lib.geoid.wind_geoid`, anchored by the manifest's `anchor_rule` on the
       geodesy file's `anchor_quantity` at `anchor_surface_Pa`, converged to `convergence_m`.
    3. `phi_c` by `lib.latitude.planetocentric_fixed_point` from the kind T label, the surface
       marched at each iterate, seeded on the anchor surface's oblateness, to the manifest
       tolerance in radians within `max_iterations`.
    4. `r0` from one final march with `phi_c` a node, and `psi` evaluated there. The departure
       of `phi_c + psi` from the label is kept as `fixed_point_closure_rad` (REVIEW_02_step2).
    5. The no wind pair by the same fixed point on the reference geoid, for the record.

    Refuses, with `AnchorConvergenceError`, a fixed point that exhausts `max_iterations`.
    """
    setup = geoid_setup(inputs, manifest)
    constants, u_of_phi = setup.constants, setup.u_of_phi

    # The refrac boundary: the degree to radian conversions of the anchor.
    phi_g = np.radians(np.array([float(inputs.thermo.attrs["latitude_planetographic_deg"])]))
    tolerance = float(np.radians(manifest.fixed_point_tolerance_deg))
    max_iter = manifest.max_iterations

    def wind_surface(phi):
        # A full anchored march with these latitudes as nodes; wind_geoid returns the radius
        # at a node exactly, so nothing here interpolates the anchor radius.
        return setup.march(phi).radius

    def zero_wind(phi):
        return np.zeros_like(np.asarray(phi, dtype="float64"))

    def reference_surface(phi):
        radius, _, _ = gd.reference_geoid(
            np.atleast_1d(np.asarray(phi, dtype="float64")), setup.r_anchor_m, *constants,
            tol_m=setup.tol_m, anchor_latitude=setup.reference_anchor_latitude_rad)
        return radius

    solved = {}
    for label, surface, wind in (("wind", wind_surface, u_of_phi),
                                 ("no wind", reference_surface, zero_wind)):
        phi_c, _, iterates, count = lat.planetocentric_fixed_point(
            phi_g, surface, wind, *constants, tol_rad=tolerance, max_iter=max_iter,
            flattening=setup.flattening)
        step = _final_step(iterates)
        if not step < tolerance:
            raise AnchorConvergenceError(
                f"the {label} anchor latitude fixed point took {int(count[0])} of {max_iter} "
                f"iterations and its last step was {np.degrees(step):.3e} deg, above the "
                f"manifest tolerance {manifest.fixed_point_tolerance_deg:g} deg."
            )
        solved[label] = (phi_c, iterates, int(count[0]), step)

    phi_c, iterates, count, step = solved["wind"]
    final = setup.march(phi_c)
    r0 = final.radius
    psi = g_eff_vector(u_of_phi(phi_c), r0, phi_c, *constants)[3]

    nw_phi_c, nw_iterates, _, _ = solved["no wind"]
    nw_r0 = reference_surface(nw_phi_c)
    nw_psi = g_eff_vector(0.0, nw_r0, nw_phi_c, *constants)[3]

    return FrozenAnchor(
        phi_g_rad=float(phi_g[0]),
        phi_c_rad=float(phi_c[0]),
        psi_rad=float(psi[0]),
        r0_m=float(r0[0]),
        u_at_phi_c_ms=float(u_of_phi(phi_c)[0]),
        iterates_rad=np.asarray(iterates[:, 0], dtype="float64"),
        iteration_count=count,
        final_step_rad=step,
        tolerance_rad=tolerance,
        fixed_point_closure_rad=float(phi_c[0] + psi[0] - phi_g[0]),
        anchor_rule=setup.anchor_rule,
        anchor_surface_Pa=manifest.anchor_surface_Pa,
        anchor_quantity=manifest.anchor_quantity,
        r_anchor_m=setup.r_anchor_m,
        north_start_m=final.north_start_m,
        polar_north_m=final.polar_north_m,
        polar_south_m=final.polar_south_m,
        polar_asymmetry_m=final.polar_asymmetry_m,
        anchor_residual_m=final.anchor_residual_m,
        equator_radius_m=final.equator_radius_m,
        nowind_phi_c_rad=float(nw_phi_c[0]),
        nowind_psi_rad=float(nw_psi[0]),
        nowind_r0_m=float(nw_r0[0]),
        nowind_iterates_rad=np.asarray(nw_iterates[:, 0], dtype="float64"),
    )
