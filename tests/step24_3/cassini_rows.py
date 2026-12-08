"""SPEC_24 Step 3: the Cassini temperature rows as the fit would read them, before any fit. Report only.

Each dataset's table through `gradient.read_levels` on `cassini_base`'s wind grid, at the sampling and gap of its
entry in `fits/cassini_fit_1/cassini_fit_1.toml` (SPEC_24 section 11i item 3): how many rows against how many
distinct latitudes, where, and their errors from the stated-error column against the scatter's.
Writes `reports/step24_3/cassini_rows.log`.
"""
import sys, tomllib, warnings
from pathlib import Path
import numpy as np

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
from casspian.lib import io as cio  # noqa: E402
from casspian.tools.estimation import gradient  # noqa: E402

CONTROL = ROOT / "fits/cassini_fit_1/cassini_fit_1.toml"


def main():
    wind = cio.read(ROOT / "forward/cassini_base/inputs/cassini_base_wind.nc", "wind")
    lat_c = np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")
    lat_g = np.asarray(wind["latitude_planetographic_deg"].values, dtype="float64")
    lines = []
    with open(CONTROL, "rb") as handle:
        entries = tomllib.load(handle)["gradient"]
    for entry in entries:
        stem, sample, gap = Path(entry["data"]).stem, float(entry["sample_deg"]), float(entry["gap_deg"])
        table = cio.read_csv(ROOT / entry["data"])
        with open(ROOT / entry["properties"], "rb") as handle:
            properties = tomllib.load(handle)
        number = lambda t: {float(k): v for k, v in t.items()}
        levels = number(entry["levels_Pa"])
        made = {}
        for label, rows in (("stated", table), ("scatter", table[[n for n in table.dtype.names if n != "temperature_uncertainty_K"]])):
            made[label] = gradient.read_levels(rows, stem, levels, lat_c, lat_g, sample, gap,
                                               number(properties["layer_thickness_ln_p"]), (20.0, "gaussian"),
                                               number(properties.get("level_range_Pa", {})))
        lines.append(f"{stem}: {table.size} table rows; sample {sample:g} deg, gap {gap:g} deg")
        for a, b in zip(made["stated"], made["scatter"]):
            at = table["pressure_mbar"] == a.pressure_Pa / 100.0
            data = table["latitude_planetographic_deg"][at]
            lat = lat_g[a.indices]
            lines.append(f"  {a.name}: {int(at.sum())} points at {np.unique(data).size} latitudes, {data.min():.1f} to {data.max():.1f} "
                         f"deg planetographic; stated error median {np.median(table['temperature_uncertainty_K'][at]):.2f} K; "
                         f"thickness {a.thickness:g} in ln p ({gradient.layer_pressures(a.pressure_Pa, a.thickness).size} points); "
                         f"range {a.range_Pa}")
            spacing = np.median(np.diff(np.unique(data)))
            lines.append(f"    median spacing of its latitudes {spacing:g} deg; rows {a.indices.size} against {np.unique(data).size} "
                         f"distinct latitudes" + (f", {lat.min():.1f} to {lat.max():.1f} deg" if lat.size else "")
                         + (f"; gradient error per rad, median: stated {np.median(a.sigma):.4f}, scatter {np.median(b.sigma):.4f}; "
                            f"|gradient| median {np.median(np.abs(a.y)):.4f}" if lat.size else ""))
    out = ROOT / "reports/step24_3"
    out.mkdir(parents=True, exist_ok=True)
    (out / "cassini_rows.log").write_bytes(("\n".join(lines) + "\n").encode())
    print("\n".join(lines))


if __name__ == "__main__":
    main()
