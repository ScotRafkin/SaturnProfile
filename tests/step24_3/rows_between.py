"""SPEC_24 v0.17 section 11o: between adjacent temperature rows, the change of the retrieved temperature against the
change of the fit's own model temperature (`rows_off_equator.py`'s arrays), by the rows' spacing in latitude; and the
model's gradient on its own grid between the rows against the rows' observed gradients read linearly between them.
Writes `reports/step24_3/rows_between.log`.
"""

from pathlib import Path

import numpy as np

HERE = Path("reports/step24_3")
NEWLINE = chr(10)


def main():
    lines = ["Between adjacent rows of a group: the retrieved temperature's change, the fit's model's, and their difference.",
             "Gaps of the row spacing the control file names, and wider ones. Latitudes planetocentric.", ""]
    for which in ("cassini", "voyager"):
        d = np.load(HERE / f"rows_off_equator_{which}.npz")
        lat = d["latitude_all"]
        for name in sorted({k.split("|")[0] for k in d.files if "|" in k}):
            rows, To, y = (d[f"{name}|{k}"] for k in ("latitude_planetocentric_deg", "T_retrieved", "g_observed"))
            T = d[f"{name}|T_fit_all"]
            at = np.array([int(np.argmin(np.abs(lat - v))) for v in rows])
            gap = np.diff(rows)
            miss = np.diff(T[at]) - np.diff(To)
            g_model = np.gradient(T, lat)
            between = (lat >= rows[0]) & (lat <= rows[-1])
            departure = g_model[between] - np.interp(lat[between], rows, y)
            at_rows = g_model[at] - y
            common = float(np.median(gap))
            wide = gap > 1.5 * common
            lines.append(f"{which}, {name}: {rows.size} rows from {rows[0]:+.1f} to {rows[-1]:+.1f}, median spacing {common:.1f} deg, "
                         f"{int(wide.sum())} wider gaps")
            lines.append(f"  the model's change minus the retrieved one, per gap: RMS {np.sqrt(np.mean(miss ** 2)):.2f} K, largest "
                         f"{miss[np.argmax(np.abs(miss))]:+.2f} K between {rows[np.argmax(np.abs(miss))]:+.1f} and "
                         f"{rows[np.argmax(np.abs(miss)) + 1]:+.1f}" + (f"; over the wider gaps alone RMS {np.sqrt(np.mean(miss[wide] ** 2)):.2f} K"
                                                                         if wide.any() else ""))
            lines.append(f"  the model's gradient on its own grid minus the observed: at the rows RMS {np.sqrt(np.mean(at_rows ** 2)):.3f} "
                         f"K/deg; at every grid latitude between them, against the observed read linearly between rows, RMS "
                         f"{np.sqrt(np.nanmean(departure ** 2)):.3f}, largest {departure[np.nanargmax(np.abs(departure))]:+.3f} K/deg at "
                         f"{lat[between][np.nanargmax(np.abs(departure))]:+.1f}")
            lines.append(f"  the sum over the gaps from the first row to the last: retrieved {To[-1] - To[0]:+.2f} K, the model "
                         f"{T[at[-1]] - T[at[0]]:+.2f} K")
            lines.append("")
    (HERE / "rows_between.log").write_bytes((NEWLINE.join(lines) + NEWLINE).encode("utf-8"))
    print(NEWLINE.join(lines))


if __name__ == "__main__":
    main()
