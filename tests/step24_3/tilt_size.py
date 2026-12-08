"""SPEC_24 section 11n: the size of taking the wind at each level, not the reference level's at every level, in the
tilt of the local vertical that `refrac.reduce` measures its projection with. Under the fitted wind of a fit, at
the reference's latitude and at 40 N planetocentric, on the levels and heights of the fit's derived reference.

The tilt at each level enters only what the reduction records of its projection by the anchor's tilt: the largest
departure of the radii and the drift in latitude. No radius, refractivity or pressure of kind N reads it.

Usage: python tests/step24_3/tilt_size.py <fit name> <reading>. Writes `reports/step24_3/tilt_size.log`.
"""

import dataclasses
import sys
import warnings
from pathlib import Path

import numpy as np
import xarray as xr

from casspian.lib import control as ctl
from casspian.lib import io as cio
from casspian.lib import reduction as red
from casspian.lib.gravity import g_eff_vector
from casspian.refrac.anchor import geoid_setup, wind_column
from casspian.refrac.reduce import field_line_projection

warnings.filterwarnings("ignore")
NAME = sys.argv[1] if len(sys.argv) > 1 else "cassini_fit_1"
READING = sys.argv[2] if len(sys.argv) > 2 else "spline"
FIT = Path("fits") / NAME


def main():
    manifest = ctl.read_reduction_manifest(FIT / f"{NAME}_reference_reduction.toml")
    inputs = ctl.load_reduction_inputs(manifest)
    handle = cio.read(FIT / f"{NAME}_wind.nc", "wind")
    wind = handle.load()
    handle.close()
    inputs = dataclasses.replace(inputs, wind=wind)
    setup = geoid_setup(inputs, manifest)
    with xr.open_dataset(manifest.inputs["thermo"]) as thermo:
        p = np.asarray(thermo["pressure_Pa"].values, dtype="float64")
        h = np.asarray(thermo["height_m"].values, dtype="float64")
        own = float(xr.open_dataset(manifest.product)["latitude_planetocentric_deg"])
    level = int(np.flatnonzero(p == manifest.anchor_isobar_Pa)[0])
    lines = [f"{NAME}: the fitted wind {FIT / (NAME + '_wind.nc')}, read {READING} in ln p; levels and heights of "
             f"{Path(manifest.inputs['thermo']).name}, {p.size} levels, {p.min() / 100:.3g} to {p.max() / 100:.4g} mbar", ""]
    for latitude in (own, 40.0):
        phi = np.radians(np.array([latitude]))
        r0 = float(setup.march(phi).radius[0])
        u_ref = float(setup.u_of_phi(phi)[0])
        psi0 = float(g_eff_vector(u_ref, np.array([r0]), phi, *setup.constants)[3][0])
        radius = red.absolute_radius(h, float(h[level]), r0, psi0)
        at = np.full(p.shape, phi[0])
        u = wind_column(wind, phi[0], p, READING)
        one = g_eff_vector(np.full(p.shape, u_ref), radius, at, *setup.constants)[3]
        each = g_eff_vector(u, radius, at, *setup.constants)[3]
        _, residual_one, drift_one = field_line_projection(h, level, radius, one)
        _, residual_each, drift_each = field_line_projection(h, level, radius, each)
        k = int(np.argmax(np.abs(each - one)))
        lines += [
            f"{latitude:.2f} deg planetocentric: the wind at the reference level {u_ref:.1f} m/s, at the levels "
            f"{u.min():.1f} to {u.max():.1f} m/s; the anchor's tilt {np.degrees(psi0):.5f} deg",
            f"  the tilt at the levels under one wind {np.degrees(one.min()):.5f} to {np.degrees(one.max()):.5f} deg, under "
            f"the wind at each level {np.degrees(each.min()):.5f} to {np.degrees(each.max()):.5f} deg; the largest "
            f"difference {np.degrees(each[k] - one[k]):+.2e} deg at {p[k] / 100:.3g} mbar",
            f"  the projection's largest departure in radius: {residual_one:.4f} m under one wind, {residual_each:.4f} m "
            f"under the wind at each level",
            f"  the drift in latitude at the top and the bottom: {np.degrees(drift_one[0]):+.3e}, "
            f"{np.degrees(drift_one[-1]):+.3e} deg under one wind; {np.degrees(drift_each[0]):+.3e}, "
            f"{np.degrees(drift_each[-1]):+.3e} deg under the wind at each level", ""]
    text = "\n".join(lines)
    Path("reports/step24_3/tilt_size.log").write_bytes(text.encode("utf-8"))
    print(text)


if __name__ == "__main__":
    main()
