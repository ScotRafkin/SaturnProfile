"""CIRS temperatures at 145.1 and 2.1 mbar in 2009 and 2010: Sinclair et al. (2014) Fig. 8, read. SPEC_24 Step 1.

**Sinclair, J. A., et al. 2014, Icarus 233, 281.** Fig. 8 (page 9 of the PDF): temperature against planetographic
latitude at 145.1 mbar (top panel) and 2.1 mbar (second panel), from Voyager IRIS in 1980 (green discs), CIRS in
2009 (red crosses) and CIRS in 2010 (blue triangles). The IRIS points are not read (SPEC_24 section 1 item 6).
Fig. 5 (page 6): the functional derivatives, from which a row's vertical width is read.

**The points**, from the page's drawing commands (`tools.figures.pdf`):

1. Each panel's frame is known by its place on the page (`PANELS`). Latitude is linear through the 19 ticks every
   10 deg; temperature through the long ticks at the labeled values.
2. A CIRS 2009 point is a stroked cross of five points in the 2009 color; a CIRS 2010 point a filled triangle of
   four in the 2010 color. Each is drawn after seven strokes of its own color: the lower error bar and its cap,
   a fixed stroke through the marker, the upper error bar, a dot at the value, the upper cap, and the fixed stroke
   again. **The value is the dot; the errors are the caps.** The fixed stroke is the same length on every point
   and is not an error (REVIEW_24_step0). A marker without that structure (the legend's) is not a point.
3. The error is the larger of the two halves (SPEC_24 section 11a): the bars are 1 sigma retrieval errors,
   widened on one side where two calibrations differ by more than 1 sigma (caption).

**The rows written** (`write`):

* The spectra were averaged in bins 10 deg wide every 5 deg (pp. 282, 283), so neighbors share spectra. Rows are
  written only from bins centered on multiples of the bin width (SPEC_24 section 11a item K).
* No row inside the figure's gray bands, poleward of 58 S and 70 N, where the caption says there is little
  confidence in the results. The bands are read from the figure. A decision of this ingest, reported in
  REPORT_24_step1.
* Dates. The paper says November 2009 and October 2010. Sinclair et al. (2013, Icarus 225, 257) Table 2 lists
  the CIRS observations of 4 November 2009 (Ls 3) and 18 October 2010 (Ls 15), with the same coverage; that
  these are the two is an inference (REPORT_24_preexecution section 1).

**The row width** (`widths`): the full width at half maximum, in ln p, of the functional derivative that sets each
level, from Fig. 5's right panel (15.5 cm-1, CIRS's resolution here): 600 to 680 cm-1 (black) for 145.1 mbar and
1230 to 1380 cm-1 (red) for 2.1 mbar, the solid curves (emission angle under 20 deg). The dotted curves (over
60 deg) are read as well and reported; the figure gives no curve between.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass

import numpy as np

from casspian.tools.figures import calibrate, pdf, vector
from casspian.tools.figures.table import write_table


PDF = "docs/Cassini Epoch/1-s2.0-S0019103514000864-main.pdf"
PAGE = 9
#: Each panel: its printed level (mbar), a point inside its frame (page units), and its labeled temperature
#: ticks (K), which are the long ticks on the left edge between them.
PANELS = {
    145.1: {"inside": (300.0, 690.0), "temperature_ticks_K": (75.0, 80.0, 85.0, 90.0, 95.0, 100.0)},
    2.1: {"inside": (300.0, 590.0), "temperature_ticks_K": (120.0, 130.0, 140.0, 150.0)},
}
LATITUDE_TICKS_DEG = np.arange(-90.0, 90.0 + 1e-9, 10.0)
LONG_TICK = (5.0, 6.5)
#: The series: its color as the file writes it (CMYK), how its marker is painted, its points, and its date.
SERIES = {
    "CIRS 2009": {"color": (0.0, 0.84375, 1.0, 0.0), "operator": "S", "points": 5, "date": "2009-11-04"},
    "CIRS 2010": {"color": (0.988281, 0.960938, 0.0, 0.0), "operator": "f", "points": 4, "date": "2010-10-18"},
}
GRAY = (0.282, 0.208, 0.216, 0.071)
BIN_WIDTH_DEG = 10.0

WIDTH_PAGE = 6
#: Fig. 5's right panel: a point inside it, its long ticks, and the curve that sets each level by its color.
WIDTH_PANEL_INSIDE = (400.0, 600.0)
WIDTH_PRESSURE_TICKS_MBAR = (1000.0, 100.0, 10.0, 1.0, 0.1, 0.01, 0.001)
WIDTH_KERNEL_TICKS = (-1.0, -0.5, 0.0, 0.5, 1.0)
WIDTH_LONG_TICK = (3.0, 3.5)
WIDTH_CURVES = {145.1: (0.777, 0.678, 0.584, 0.941), 2.1: (0.0, 0.84375, 1.0, 0.0)}
WIDTH_DOTTED = (0.84, 2.1)

#: Fig. 9, the equatorial profiles; read for the check against Table 2 only, no rows come from it.
PROFILE_PAGE = 10
PROFILE_PANEL_INSIDE = (170.0, 650.0)
PROFILE_PRESSURE_TICKS_MBAR = (1000.0, 100.0, 10.0, 1.0, 0.1, 0.01, 0.001)
PROFILE_TEMPERATURE_TICKS_K = (80.0, 100.0, 120.0, 140.0, 160.0)
PROFILE_PRESSURE_TICK = (3.5, 4.1)
PROFILE_TEMPERATURE_TICK = (2.4, 3.0)

OUTPUT = "data_static/temperatures/sinclair2014_fig8.csv"
PROPERTIES = "data_static/temperatures/sinclair2014_fig8.toml"


@dataclass(frozen=True)
class Point:
    level_mbar: float
    series: str
    latitude_deg: float       #: planetographic
    temperature_K: float
    minus_K: float
    plus_K: float
    shaded: bool              #: inside a gray band
    x: float                  #: page units
    y: float


@dataclass
class Reading:
    latitude: dict            #: level to Axis
    temperature: dict
    frames: dict
    points: list
    not_points: int           #: markers without a point's structure (the legend's)
    reading_error_K: dict


def _frame_around(paths, inside):
    """The frame whose four lines enclose the point `inside`: the nearest long segments on each side."""
    x, y = inside
    horizontal = [s for s in vector.segments(paths, "horizontal") if s[1] < x < s[2] and s[2] - s[1] > 100.0]
    vertical = [s for s in vector.segments(paths, "vertical") if s[1] < y < s[2] and s[2] - s[1] > 20.0]
    return (max(s[0] for s in vertical if s[0] < x), max(s[0] for s in horizontal if s[0] < y),
            min(s[0] for s in vertical if s[0] > x), min(s[0] for s in horizontal if s[0] > y))


def read(pdf_path=PDF) -> Reading:
    paths = pdf.painted_paths(pdf_path, PAGE)
    by_order = {path.order: path for path in paths}
    reading = Reading({}, {}, {}, [], 0, {})
    for level, panel in PANELS.items():
        x0, y0, x1, y1 = frame = _frame_around(paths, panel["inside"])
        inside = [p for p in paths if x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
                  and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
        lat_ticks = vector.ticks(inside, "vertical", y0, tolerance=0.05)
        long_ticks = vector.ticks(inside, "horizontal", x0, length=LONG_TICK, tolerance=0.05)
        wanted = panel["temperature_ticks_K"]
        # The frame's own corners are drawn as long ticks; the labeled ticks are the interior ones, and the
        # corners too where the labels reach them.
        t_ticks = long_ticks if long_ticks.size == len(wanted) else long_ticks[1:-1]
        if lat_ticks.size != LATITUDE_TICKS_DEG.size or t_ticks.size != len(wanted):
            raise ValueError(f"{level} mbar: found {lat_ticks.size} latitude and {t_ticks.size} temperature "
                             f"ticks; the panel has {LATITUDE_TICKS_DEG.size} and {len(wanted)}")
        latitude = calibrate.fit_axis(lat_ticks, LATITUDE_TICKS_DEG)
        temperature = calibrate.fit_axis(t_ticks, wanted)
        # A band is a filled gray rectangle; one of them is drawn with a fifth point back at the frame's
        # corner, so the first four points are taken.
        bands = [(p.points[:4, 0].min(), p.points[:4, 0].max())
                 for p in vector.select(inside, operator="f", fill=GRAY, tolerance=5e-3)]
        for name, series in SERIES.items():
            key = "stroke" if series["operator"] == "S" else "fill"
            for marker in vector.select(inside, operator=series["operator"], points=series["points"],
                                        tolerance=1e-4, **{key: series["color"]}):
                k = marker.order
                group = [by_order.get(k - i) for i in range(7, 0, -1)]
                x = float(marker.center[0])
                ok = all(g is not None and g.operator == "S" and len(g.points) == 2
                         and np.allclose(g.stroke, series["color"], atol=1e-4) for g in group)
                if ok:
                    _, low_cap, _, _, dot, high_cap, _ = group
                    ok = (abs(low_cap.center[0] - x) < 0.02 and abs(high_cap.center[0] - x) < 0.02
                          and abs(dot.center[0] - x) < 0.02 and np.ptp(dot.points[:, 1]) < 0.02
                          and np.ptp(low_cap.points[:, 1]) < 0.02 and np.ptp(high_cap.points[:, 1]) < 0.02
                          and low_cap.center[1] <= dot.center[1] <= high_cap.center[1])
                if not ok:
                    reading.not_points += 1
                    continue
                y = float(dot.center[1])
                T = float(temperature.value(y))
                reading.points.append(Point(
                    level, name, float(latitude.value(x)), T,
                    T - float(temperature.value(low_cap.center[1])),
                    float(temperature.value(high_cap.center[1])) - T,
                    any(a + 0.02 < x < b - 0.02 for a, b in bands), x, y))
        reading.latitude[level], reading.temperature[level], reading.frames[level] = latitude, temperature, frame
        # A point is a zero-length stroke: the reading error is the stored coordinate's last digit.
        reading.reading_error_K[level] = float(temperature.span(0.005))
    reading.points.sort(key=lambda p: (-p.level_mbar, p.series, p.latitude_deg))
    return reading


def rows(reading: Reading) -> list:
    """The points that become rows (module docstring): bins centered on multiples of the bin width, outside the
    gray bands."""
    out = []
    for p in reading.points:
        on_bin = abs(p.latitude_deg / BIN_WIDTH_DEG - round(p.latitude_deg / BIN_WIDTH_DEG)) < 0.01
        if on_bin and not p.shaded:
            out.append(p)
    return out


@dataclass
class Widths:
    pressure: calibrate.Axis
    kernel: calibrate.Axis
    frame: tuple
    curves: dict          #: (level, "solid" or "dotted") to the polyline, page units
    half_mbar: dict       #: the same keys to (low, high) pressures at half maximum
    ln_p: dict            #: the same keys to the width in ln p


def widths(pdf_path=PDF) -> Widths:
    paths = pdf.painted_paths(pdf_path, WIDTH_PAGE)
    x0, y0, x1, y1 = frame = _frame_around(paths, WIDTH_PANEL_INSIDE)
    inside = [p for p in paths if x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
              and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
    pressure = calibrate.fit_axis(vector.ticks(inside, "horizontal", x0, length=WIDTH_LONG_TICK, tolerance=0.05),
                                  WIDTH_PRESSURE_TICKS_MBAR, scale="log")
    kernel = calibrate.fit_axis(vector.ticks(inside, "vertical", y0, length=WIDTH_LONG_TICK, tolerance=0.05),
                                WIDTH_KERNEL_TICKS)
    out = Widths(pressure, kernel, frame, {}, {}, {})
    for level, color in WIDTH_CURVES.items():
        for style, dash in (("solid", ()), ("dotted", WIDTH_DOTTED)):
            found = vector.select(inside, operator="S", stroke=color, dash=dash, points=(20, 10**6),
                                  tolerance=5e-3)
            if len(found) != 1:
                raise ValueError(f"Fig. 5, {level} mbar, {style}: {len(found)} curves; the panel has one")
            line = vector.polyline(found[0])
            ln_p = np.log(pressure.value(line[:, 1]))
            order = np.argsort(ln_p, kind="stable")
            low, high = vector.width_at_fraction(ln_p[order], kernel.value(line[order, 0]))
            out.curves[level, style] = line
            out.half_mbar[level, style] = (float(np.exp(low)), float(np.exp(high)))
            out.ln_p[level, style] = high - low
    return out


def equatorial_profiles(pdf_path=PDF):
    """Fig. 9's solid curves (the standard a priori): `(temperature axis, pressure axis, {series: (pressure
    mbar, temperature K)})`, for the check against Table 2."""
    paths = pdf.painted_paths(pdf_path, PROFILE_PAGE)
    x0, y0, x1, y1 = _frame_around(paths, PROFILE_PANEL_INSIDE)
    inside = [p for p in paths if x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
              and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
    pressure = calibrate.fit_axis(vector.ticks(inside, "horizontal", x0, length=PROFILE_PRESSURE_TICK),
                                  PROFILE_PRESSURE_TICKS_MBAR, scale="log")
    temperature = calibrate.fit_axis(vector.ticks(inside, "vertical", y0, length=PROFILE_TEMPERATURE_TICK),
                                     PROFILE_TEMPERATURE_TICKS_K)
    out = {}
    for series, spec in SERIES.items():
        found = vector.select(inside, operator="S", stroke=spec["color"], dash=(), points=(20, 10**6),
                              tolerance=5e-3)
        if len(found) != 1:
            raise ValueError(f"Fig. 9, {series}: {len(found)} solid curves; the panel has one")
        line = vector.polyline(found[0])
        out[series] = (pressure.value(line[:, 1]), temperature.value(line[:, 0]))
    return temperature, pressure, out


def write(reading: Reading, width: Widths) -> list:
    table = rows(reading)
    comments = [
        "CIRS temperatures at 145.1 and 2.1 mbar, Sinclair et al. (2014), Icarus 233, 281, Fig. 8, read from",
        "the figure's drawing commands by src/casspian/tools/sinclair2014/temperatures.py (SPEC_24 Step 1).",
        "Zonal means of nadir spectra in bins 10 deg wide; only the bins centered on multiples of 10 deg, so",
        "that no spectrum enters two rows, and none inside the figure's gray bands (poleward of 58 S and 70 N).",
        "temperature_uncertainty_K is the larger half of the drawn 1 sigma bar.",
        "date: 2009-11-04 (Ls 3) and 2010-10-18 (Ls 15), the CIRS observations of Sinclair et al. (2013)",
        "Table 2; the 2014 paper says November 2009 and October 2010.",
    ]
    data = write_table(OUTPUT, comments,
                       ["latitude_planetographic_deg", "pressure_mbar", "temperature_K",
                        "temperature_uncertainty_K", "date"],
                       [(round(p.latitude_deg, 1) + 0.0, p.level_mbar, p.temperature_K, max(p.minus_K, p.plus_K),
                         SERIES[p.series]["date"]) for p in table],
                       [".1f", "g", ".2f", ".2f", "s"])
    lines = [
        "# CASSPIAN: properties of the temperatures in sinclair2014_fig8.csv that are the data's own, written by",
        "# src/casspian/tools/sinclair2014/temperatures.py (SPEC_24 Step 1). Each value with its source.",
        "#",
        "# Sinclair et al. (2014), Icarus 233, 281. Cassini CIRS nadir spectra at 15.5 cm-1, 600 to 1400 cm-1,",
        "# retrieved with NEMESIS. Latitude planetographic (Fig. 8). Zonal means in bins 10 deg wide.",
        "# The paper does not state its He/H2.",
        "",
        "[layer_thickness_ln_p]",
        "# A row's vertical width: the full width at half maximum of the functional derivative that sets the",
        "# level, from the paper's Fig. 5, right panel (15.5 cm-1), the solid curves (emission angle under",
        "# 20 deg): 600 to 680 cm-1 for 145.1 mbar, 1230 to 1380 cm-1 for 2.1 mbar (SPEC_24 section 11a item F).",
    ]
    for level in PANELS:
        low, high = width.half_mbar[level, "solid"]
        d_low, d_high = width.half_mbar[level, "dotted"]
        lines.append(f"# {level:g} mbar: half maximum at {low:.3g} and {high:.3g} mbar; the dotted curve (emission "
                     f"angle over 60 deg)")
        lines.append(f"# gives {d_low:.3g} to {d_high:.3g} mbar, {width.ln_p[level, 'dotted']:.2f} in ln p.")
        lines.append(f'"{level:g}" = {width.ln_p[level, "solid"]:.2f}')
    from pathlib import Path
    Path(PROPERTIES).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return [data, Path(PROPERTIES)]


def overlay(reading: Reading, pdf_path, out):
    from casspian.tools.figures.overlay import page_axes

    frames = list(reading.frames.values())
    box = (min(f[0] for f in frames) - 35, min(f[1] for f in frames) - 15,
           max(f[2] for f in frames) + 8, max(f[3] for f in frames) + 12)
    figure, axes = page_axes(pdf_path, PAGE, box, dpi=600, scale=4.0)
    written = set(id(p) for p in rows(reading))
    for p in reading.points:
        T, lat = reading.temperature[p.level_mbar], reading.latitude[p.level_mbar]
        color = "black" if id(p) in written else "gray"
        axes.plot([p.x, p.x], [T.position(p.temperature_K - p.minus_K), T.position(p.temperature_K + p.plus_K)],
                  "-", lw=0.8, color=color)
        axes.plot(p.x, p.y, "o", ms=9, mfc="none", mec=color, mew=1.0 if id(p) in written else 0.5)
    figure.savefig(out, dpi=150)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pdf", default=PDF)
    args = parser.parse_args(argv)
    reading, width = read(args.pdf), widths(args.pdf)
    for path in write(reading, width):
        print(f"wrote {path}")
    print(f"{len(reading.points)} points read, {len(rows(reading))} rows written, {reading.not_points} markers "
          "without a point's structure")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
