"""SPEC_24 section 11n: what the refit of `cassini_fit_1` changed, the fit after the heights took the wind at each
pressure against the fit before (kept under `reports/step24_3/before_11n/`). The wind on the files' grid and the
level offset by layer. Writes `reports/step24_3/refit_change.log`.
"""

from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path("reports/step24_3")
NEWLINE = chr(10)


def main():
    new, old = xr.open_dataset("fits/cassini_fit_1/cassini_fit_1_wind.nc"), xr.open_dataset(HERE / "before_11n/cassini_fit_1_wind.nc")
    lat = new["latitude_planetographic_deg"].values
    p = new["pressure_Pa"].values
    d = new["u_total_ms"].values - old["u_total_ms"].values
    sd = new["u_total_uncertainty_ms"].values
    lines = ["cassini_fit_1 after section 11n minus before: the wind, m/s, and against its posterior sd",
             "mbar; largest |change| and its latitude (planetographic); RMS; largest |change| over sd; the same within 60 deg"]
    for mbar in (1000.0, 300.0, 100.0, 30.0, 10.0, 3.0, 1.0):
        k = int(np.argmin(np.abs(np.log(p / (mbar * 100.0)))))
        i = int(np.argmax(np.abs(d[:, k])))
        inside = np.abs(lat) <= 60.0
        lines.append(f"  {p[k] / 100:7.1f}  {d[i, k]:+8.2f} at {lat[i]:+6.1f}  RMS {np.sqrt(np.mean(d[:, k] ** 2)):6.2f}  "
                     f"over sd {np.nanmax(np.abs(d[:, k]) / sd[:, k]):.3f}; within 60 deg largest {np.max(np.abs(d[inside, k])):.2f}, "
                     f"RMS {np.sqrt(np.mean(d[inside, k] ** 2)):.2f}")
    ref = new["u_reference_ms"].values - old["u_reference_ms"].values
    lines.append(f"the reference wind: largest |change| {np.max(np.abs(ref)):.2f} m/s at {lat[int(np.argmax(np.abs(ref)))]:+.1f}, RMS {np.sqrt(np.mean(ref ** 2)):.2f}")
    new_l, old_l = xr.open_dataset("fits/cassini_fit_1/cassini_fit_1_level.nc"), xr.open_dataset(HERE / "before_11n/cassini_fit_1_level.nc")
    c = np.sqrt(new_l["pressure_top_Pa"].values * new_l["pressure_bottom_Pa"].values) / 100.0
    dl = new_l["level_offset_K"].values - old_l["level_offset_K"].values
    dT = new_l["reference_temperature_K"].values - old_l["reference_temperature_K"].values
    lines += ["", "the level offset by layer and the reference's layer mean as the fit holds it (reduced under the final wind), after minus before, K",
              "mbar (layer center); offset after; change of the offset; change of the reference's layer mean; offset's posterior sd"]
    for k in range(c.size):
        lines.append(f"  {c[k]:8.2f}  {new_l['level_offset_K'].values[k]:+7.3f}  {dl[k]:+7.3f}  {dT[k]:+7.3f}  {new_l['level_offset_sd_K'].values[k]:6.3f}")
    lines.append(f"points per layer recorded: after {int(new_l.attrs['points_per_layer'])} (the product's reference), before {int(old_l.attrs['points_per_layer'])} (the fit's anchor)")
    (HERE / "refit_change.log").write_bytes((NEWLINE.join(lines) + NEWLINE).encode("utf-8"))
    print(NEWLINE.join(lines))


if __name__ == "__main__":
    main()
