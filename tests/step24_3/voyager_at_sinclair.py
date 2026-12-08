"""SPEC_24 v0.17 section 11o item 3: `voyager_fit_4`'s product at the equator over Sinclair et al. (2014)'s 2.1 mbar
row width, against the 1980 value his Table 2 implies: his equatorial 2.1 mbar temperature of the Cassini epoch
less the 7.1 +/- 1.2 K by which he finds it warmer than IRIS (his Table 2 and abstract). The same read of
`cassini_fit_1`'s product beside it. Writes `reports/step24_3/voyager_at_sinclair.log`.
"""

import importlib.util
import tomllib
from pathlib import Path

import numpy as np

from casspian.lib import io as cio
from casspian.tools.estimation.gradient import layer_pressures, layer_weights

spec = importlib.util.spec_from_file_location("rows_off_equator", "tests/step24_3/rows_off_equator.py")
rows = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rows)
NEWLINE = chr(10)
DIFFERENCE_K, DIFFERENCE_SD_K = 7.1, 1.2
LEVEL_Pa = 210.0


def main():
    with open("data_static/temperatures/sinclair2014_fig8.toml", "rb") as handle:
        thickness = float(tomllib.load(handle)["layer_thickness_ln_p"]["2.1"])
    table = cio.read_csv("data_static/temperatures/sinclair2014_fig8.csv")
    at = (table["pressure_mbar"] == 2.1) & (np.abs(table["latitude_planetographic_deg"]) < 0.5)
    cirs = float(table["temperature_K"][at][0])
    sd = float(table["temperature_uncertainty_K"][at][0]) if "temperature_uncertainty_K" in table.dtype.names else float("nan")
    P, w = layer_pressures(LEVEL_Pa, thickness), layer_weights(thickness)
    lines = [f"Sinclair et al. (2014), the equator, 2.1 mbar: {cirs:.2f} K (stated error {sd:.2f} K) in the Cassini epoch; his Table 2 "
             f"gives it {DIFFERENCE_K} +/- {DIFFERENCE_SD_K} K warmer than IRIS, so 1980 is {cirs - DIFFERENCE_K:.2f} K by his retrieval",
             f"the row's width {thickness} in ln p about 2.1 mbar: {P.min() / 100:.3g} to {P.max() / 100:.3g} mbar sampled, a uniform mean in ln p",
             ""]
    for name in ("voyager_fit_4", "cassini_fit_1"):
        section, lat = rows.section_on(Path(f"sections/{name}_product/{name}_product_section.nc"), P)
        mean = w @ section
        near = np.abs(lat) <= 5.0
        lines.append(f"{name}'s product over that width: at the equator {np.interp(0.0, lat, mean):.2f} K; the mean of its latitudes "
                     f"within 5 deg ({', '.join(f'{v:+.1f}' for v in lat[near])}; his bins are 10 deg wide) {np.mean(mean[near]):.2f} K; "
                     f"at 2.1 mbar itself, at the equator, {np.interp(0.0, lat, rows.section_on(Path(f'sections/{name}_product/{name}_product_section.nc'), np.array([LEVEL_Pa]))[0][0]):.2f} K")
        if name == "voyager_fit_4":
            v = float(np.interp(0.0, lat, mean))
            lines.append(f"  against the 1980 value implied: {v - (cirs - DIFFERENCE_K):+.2f} K ({(v - (cirs - DIFFERENCE_K)) / DIFFERENCE_SD_K:+.1f} of "
                         f"the table's {DIFFERENCE_SD_K} K)")
        else:
            lines.append(f"  against his Cassini value: {float(np.interp(0.0, lat, mean)) - cirs:+.2f} K")
    Path("reports/step24_3/voyager_at_sinclair.log").write_bytes((NEWLINE.join(lines) + NEWLINE).encode("utf-8"))
    print(NEWLINE.join(lines))


if __name__ == "__main__":
    main()
