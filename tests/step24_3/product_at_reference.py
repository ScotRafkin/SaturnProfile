"""SPEC_24 section 11m item 1, diagnosis only: where the product at its reference's latitude departs from the
derived reference. Predicts the departure from the heights of the derived kind T alone: `hydrostatic_height` takes
the wind at the reference level at every height, the forward run the wind at each pressure."""
import sys
import numpy as np, xarray as xr
sys.path.insert(0, "tests/step22_2")
import accept_step22_2 as b
from casspian.lib.gravity import g_eff_vector
th = xr.open_dataset("fits/cassini_fit_1/cassini_fit_1_reference_thermo.nc")
p = th.pressure_Pa.values; T = th.temperature_K.values; h = th.height_m.values
o = np.argsort(p); p, T, h = p[o], T[o], h[o]
n = xr.open_datatree("fits/cassini_fit_1/cassini_fit_1_reference_refractivity.nc").to_dataset(inherit=False)
phi = np.radians(float(n.latitude_planetocentric_deg)); psi = np.radians(float(n.psi_deg))
w = xr.open_dataset("fits/cassini_fit_1/cassini_fit_1_wind.nc")
g_ = xr.open_dataset("forward/cassini_fit_1_product_123e/inputs/cassini_fit_1_product_123e_gravity.nc")
r_ = xr.open_dataset("forward/cassini_fit_1_product_123e/inputs/cassini_fit_1_product_123e_rotation.nc")
constants = (float(r_["angular_rate_rad_s"]), float(g_["GM_m3s2"]), np.asarray(g_["J"].values, dtype="float64"), np.asarray(g_["degree"].values), float(g_["normalization_radius_m"]))
lat = w.latitude_planetocentric_deg.values; pw = w.pressure_Pa.values; ow = np.argsort(pw)
i = np.argmin(np.abs(lat - np.degrees(phi)))
u = np.interp(np.log(p), np.log(pw[ow]), w.u_total_ms.values[i][ow])
u0 = float(w.u_reference_ms.values[i])
rn = n.radius_m.values; pn = None
r0 = float(n.anchor_isobar_radius_m)
radius = r0 + h * np.cos(psi)
g_ref = np.asarray(g_eff_vector(np.full(h.shape, u0), radius, np.full(h.shape, phi), *constants)[2])
g_fwd = np.asarray(g_eff_vector(u, radius, np.full(h.shape, phi), *constants)[2])
ratio = g_fwd / g_ref
# pressure the forward run forms: from the top level down, dp scaled by the ratio of gravities; the top held.
dp = np.diff(p); mid = 0.5 * (ratio[1:] + ratio[:-1])
p_f = np.concatenate([[p[0] * ratio[0]], p[0] * ratio[0] + np.cumsum(mid * dp)])
T_f = T * p_f / p
pred = np.interp(np.log(p), np.log(p_f), T_f) - T
run = b.run_profile("cassini_fit_1_product_123e")
meas = np.interp(np.log(p), np.log(run["p"]), run["T"], left=np.nan, right=np.nan) - T
print(f"the reference-level wind at the anchor {u0:.1f} m/s; the wind at 1000, 100, 10, 1, 0.1 mbar", np.round(np.interp(np.log([1e5,1e4,1e3,1e2,1e1]), np.log(p), u), 1))
print("mbar; g with the wind at each pressure over g with the reference-level wind, minus 1 (percent); predicted and measured product minus derived reference (K)")
for k in range(0, p.size, 5):
    print(f"{p[k]/100:9.3f} {100*(ratio[k]-1):+7.3f} {pred[k]:+7.3f} {meas[k]:+7.3f}")
good = np.isfinite(meas) & (p >= 20)
print(f"over {int(good.sum())} levels from 0.2 mbar: measured RMS {np.sqrt(np.mean(meas[good]**2)):.3f} K, measured minus predicted RMS {np.sqrt(np.mean((meas-pred)[good]**2)):.3f} K, largest {np.max(np.abs((meas-pred)[good])):.3f} K")
