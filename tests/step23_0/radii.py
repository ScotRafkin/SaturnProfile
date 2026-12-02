"""SPEC_23 Step 0, item 7: the delivered radius of the 100 mbar isobar under `voyager_fit_3` against the measured one
at the four occultation latitudes. A reported check; nothing of it enters a fit (SPEC_23 section 1 item 8).

Run from the repository root: `python tests/step23_0/radii.py`. Reads the product's runs as they are on disk
(`forward/voyager_fit_3_product_*`, the spline reading) and `occul_data/lindal/isobar_100mbar.csv`, Lindal et al.
(1985) Fig. 9's points as SPEC_17 digitized them: the altitude of the 100 mbar surface above his reference geoid at
each occultation. The measured radius is that altitude on the same geoid made by `lib.geoid.reference_geoid`
(SPEC_17 Part A). Lindal gives no error bar on a point; the error used is 4 km, the larger of the two he states for
this surface in the troposphere (the geoids fit the isobars to 3 to 4 km; the equatorial radius is +- 4 km), and the
10 km he states for the polar radius is given beside it. Writes `reports/step23_0/radii.log` and `radii.json`.
"""

import json
from pathlib import Path

import numpy as np
import xarray as xr

from casspian.lib import geoid as gd

HERE = Path("reports/step23_0")
POINTS = Path("occul_data/lindal/isobar_100mbar.csv")
REFERENCE_POLAR_RADIUS_m = 54438.0e3
ERROR_km, POLAR_ERROR_km = 4.0, 10.0
ANCHOR_C = 30.80556842739218
#: Each occultation: its planetocentric latitude as the fit holds it, and the product's run that ends there.
TARGETS = {"36.3 N": (ANCHOR_C, "voyager_fit_3_product_36n"), "3.0 S": (-2.3736176374048172, "voyager_fit_3_product_03s"),
           "31.2 S": (-26.06095353762054, "voyager_fit_3_product_31s"), "74.2 S": (-71.06804211320447, "voyager_fit_3_product_74s")}
#: SPEC_17's values under hypothesis 1 (REVIEW_17_step1), delivered minus observed, km, for the comparison.
SPEC_17_km = {"36.3 N": 0.8, "3.0 S": 3.3, "31.2 S": 8.4, "74.2 S": 7.1}


def tree(name):
    handle = xr.open_datatree(Path("forward") / name / "output" / f"{name}_profile.nc", engine="netcdf4").load()
    handle.close()
    return handle


def main() -> int:
    out, summary = [], []

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    HERE.mkdir(parents=True, exist_ok=True)
    table = np.genfromtxt([line for line in POINTS.read_text(encoding="utf-8").splitlines() if not line.startswith("#")],
                          delimiter=",", names=True, dtype=None, encoding="utf-8")
    first = tree(TARGETS["31.2 S"][1])
    gravity, rotation = first["inputs/gravity"].to_dataset(inherit=False), first["inputs/rotation"].to_dataset(inherit=False)
    Omega = float(rotation["angular_rate_rad_s"])
    GM, R_norm = float(gravity["GM_m3s2"]), float(gravity["normalization_radius_m"])
    J, degrees = np.asarray(gravity["J"].values, dtype="float64"), np.asarray(gravity["degree"].values)
    lat_ref = np.arange(-90.0, 90.0001, 0.05)
    r_ref, _, _ = gd.reference_geoid(np.radians(lat_ref), REFERENCE_POLAR_RADIUS_m, Omega, GM, J, degrees, R_norm)
    reference = lambda lat: float(np.interp(lat, lat_ref, r_ref))
    say("SPEC_23 Step 0, item 7: the 100 mbar isobar's radius, delivered under voyager_fit_3 (the spline product) against "
        "measured. A check only.")
    say(f"  the reference geoid through {REFERENCE_POLAR_RADIUS_m / 1e3:.0f} km at the pole: equatorial radius {reference(0.0) / 1e3:.1f} km")
    say(f"  the error of a measured point: {ERROR_km:.0f} km (Lindal et al. 1985: no bar on the points; the geoids fit the "
        f"isobars to 3 to 4 km, the equatorial radius +- 4 km); beside it {POLAR_ERROR_km:.0f} km, his polar radius's")
    say("  point (planetographic)  compared at (centric)  measured radius km  delivered km  delivered - measured km  in errors "
        f"of {ERROR_km:.0f} km  of {POLAR_ERROR_km:.0f} km  SPEC_17, hypothesis 1")
    for name, (lat_t, run) in TARGETS.items():
        j = int(np.argmin(np.abs(table["latitude_planetocentric_deg"] - lat_t)
                          + np.where(table["observation"] == "pioneer11", 1e3, 0.0)))
        lat_obs, alt_obs = float(table["latitude_planetocentric_deg"][j]), float(table["altitude_km"][j])
        product = tree(run)
        root = product.to_dataset(inherit=False)
        assert float(root["gauge_isobar_Pa"]) == 1.0e4, "the run's gauge isobar is not 100 mbar"
        surface = product["reference_surface"].to_dataset(inherit=False)
        lat_s = np.asarray(surface["latitude_planetocentric_deg"].values, dtype="float64")
        r_s = np.asarray(surface["reference_surface_radius_m"].values, dtype="float64")
        order = np.argsort(lat_s)
        covered = lat_s.min() <= lat_obs <= lat_s.max()
        at = lat_obs if covered else lat_t
        if name == "36.3 N":
            # The anchor's own latitude: the reference profile's isobar, which no wind moves.
            anchor = next(product[f"anchors/{g}"].to_dataset(inherit=False) for g in product["anchors"].children)
            assert float(anchor["anchor_isobar_pressure_Pa"]) == 1.0e4
            at, delivered = lat_t, float(anchor["anchor_isobar_radius_m"])
        else:
            delivered = float(np.interp(at, lat_s[order], r_s[order]))
        measured = reference(at) + alt_obs * 1e3
        miss = (delivered - measured) / 1e3
        summary.append({"point": name, "digitized_centric_deg": lat_obs, "compared_centric_deg": at, "measured_km": measured / 1e3,
                        "delivered_km": delivered / 1e3, "miss_km": miss, "in_errors": miss / ERROR_km,
                        "spec17_hypothesis1_km": SPEC_17_km[name]})
        say(f"  {name:8s}                {at:+8.2f} (point {lat_obs:+.2f})   {measured / 1e3:10.1f}     {delivered / 1e3:10.1f}     "
            f"{miss:+8.1f}                {miss / ERROR_km:+5.1f}        {miss / POLAR_ERROR_km:+5.1f}      {SPEC_17_km[name]:+5.1f}")
    say("  the comparison is at the point's own latitude where the run's path reaches it, else at the target's; the "
        "measured altitude is taken as it is at the compared latitude")
    (HERE / "radii.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    (HERE / "radii.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
