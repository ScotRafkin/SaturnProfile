"""CIRS limb temperatures at 10 and 1 hPa in February and September 2010: Sylvestre et al. (2015) Fig. 7, traced.
SPEC_24 Step 1.

**Sylvestre, M., et al. 2015, Icarus 258, 224.** Fig. 7 (page 8 of the PDF) is a picture, 2021 by 1622 pixels,
stored as JPEG: four panels of temperature against planetographic latitude at 10, 1, 0.1 and 0.01 hPa. The two
sets inside the window (Table 1; SPEC_24 section 11a items B and I):

    red squares    "Ls = 7"    13 February 2010    20 S to 20 N   the soundings of Guerlet et al. (2011)
    red diamonds   "Ls = 12"   23 September 2010   25 N to 79 N

Both were retrieved by one algorithm and go in one table, each row with its own date. Only the 10 and 1 hPa panels
are read: the fit has no row above its top (SPEC_24 section 11a item J).

**The tracing**, in the image's own pixels (`tools.figures.pdf.embedded_image`, `tools.figures.raster`), every
step coded:

1. Each panel's frame is the dark lines found inside its box (`PANELS`). Temperature is linear through the tick
   marks on the left edge, latitude through those on the bottom edge, at the labeled values.
2. **Markers** are the connected groups of red pixels `MARKER_SIZE_PX` wide and tall that fill at least
   `MARKER_FILL` of their box. The parts of one marker that a blue symbol drawn over it has separated are joined
   where together they fit a marker's box. A marker that a red model curve runs through is one group with the
   curve, so the groups left when everything thinner than `CURVE_PX` is removed are markers too, where no marker
   was found already. The legend's markers, inside `legend`, are left out. A marker's place is the center of its
   box.
3. **Which set** a marker belongs to is its latitude: the February soundings lie from 20 S to 20 N, the September
   ones from 25 N northward, and no other red symbol lies north of 22 S (the red discs and triangles are 2012
   data, south of 30 S). The shape is checked against it where the marker is whole: a square fills its box and
   is `SQUARE_PX` across, a diamond fills half of it. `mismatched` counts the whole markers whose shape
   disagrees.
4. **Error bars.** A bar's end cap is a single row of red, `CAP_LENGTH_PX` long, across the marker's column
   (gaps of two pixels joined, where the bar or another symbol crosses it). The nearest cap above the marker and
   the nearest below are its bar. **Where a cap is hidden** by another symbol or runs into a curve, that half is
   the median of the same half over the panel's points whose caps were read: the bars of one panel are drawn the
   same length to within a pixel. `hidden_caps` counts them. The error written is the larger half (SPEC_24
   section 11a), with the tracing error, `TRACE_PX` pixels, added in quadrature.

**The level's range.** The retrieved tangent altitudes are uncertain by 7 km (p. 229). Divided by the scale
height at the level, from the rows' own mean temperature, that is each level's range in ln p (SPEC_24 section 5).
**The row width:** the paper gives a vertical resolution of 1 to 2 scale heights (p. 225); the middle is written.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from casspian.tools.figures import calibrate, pdf, raster
from casspian.tools.figures.table import write_table


PDF = "docs/Cassini Epoch/1-s2.0-S0019103515002353-main.pdf"
IMAGE_SIZE = (2021, 1622)
#: Each panel by its printed level (hPa, which is mbar): the box that holds it (left, top, right, bottom, px),
#: the labeled ticks, and the legend's box.
PANELS = {
    10: {"box": (0, 0, 1010, 811), "temperature_ticks_K": (100.0, 110.0, 120.0, 130.0, 140.0),
         "legend": (520, 50, 1010, 280)},
    1: {"box": (1010, 0, 2021, 811), "temperature_ticks_K": (120.0, 130.0, 140.0, 150.0, 160.0, 170.0),
        "legend": (1555, 50, 2021, 280)},
}
LATITUDE_TICKS_DEG = (-60.0, -40.0, -20.0, 0.0, 20.0, 40.0, 60.0)
#: Colors: dark (frame, ticks; the lines are gray where smoothed) is every channel under `DARK`; a marker's red.
DARK = 160
RED, RED_TOLERANCE = (255, 0, 0), 70
MARKER_SIZE_PX = (9, 13)
MARKER_FILL = 0.35
CURVE_PX = 5
SQUARE_PX = 11
CAP_LENGTH_PX, CAP_WINDOW_PX, CAP_SEARCH_PX = (5, 10), 9, 80
TRACE_PX = 1.0
#: The two sets: their latitudes (planetographic, deg), shape and date.
SETS = {
    "2010-02-13": {"latitudes": (-22.0, 22.0), "square": True},
    "2010-09-23": {"latitudes": (22.0, 82.0), "square": False},
}
#: For the level's range: the altitude error (p. 229), and the scale height's molar mass and gravity. The mean
#: molar mass is the forward composition's of the fit these rows enter (voyager_fit_4's, 2.135 g/mol). Gravity
#: at these pressures runs from about 9 m/s2 at the equator to 12 at the poles; one value serves a level.
ALTITUDE_ERROR_KM = 7.0
MOLAR_MASS_KG = 2.135e-3
GRAVITY_MS2 = 10.4
GAS_CONSTANT = 8.314462618
ROW_WIDTH_LN_P = 1.5

OUTPUT = "data_static/temperatures/sylvestre2015_fig7.csv"
PROPERTIES = "data_static/temperatures/sylvestre2015_fig7.toml"


@dataclass(frozen=True)
class Point:
    level_hPa: int
    date: str
    latitude_deg: float       #: planetographic
    temperature_K: float
    minus_K: float
    plus_K: float
    x: float                  #: image px
    y: float
    top: float                #: the caps' rows, NaN where hidden
    bottom: float
    fill: float
    size: tuple


@dataclass
class Reading:
    image: np.ndarray
    latitude: dict
    temperature: dict
    frames: dict              #: level to (left, top, right, bottom), inner edges
    points: list
    mismatched: int
    hidden_caps: int
    from_cores: int           #: markers found only with the curves removed
    trace_K: dict


def _redish(pixels):
    p = np.asarray(pixels, dtype="int32")
    return (p[..., 0] > 200) & (p[..., 1] < 150) & (p[..., 2] < 160)


def _joined(mask, smallest):
    """Red groups joined where the parts of one marker have been separated (module docstring, step 2)."""
    parts = [m for m in raster.markers(mask) if m.area >= 6]
    boxes = [[m.x - 0.5 * (m.width - 1), m.y - 0.5 * (m.height - 1), m.x + 0.5 * (m.width - 1),
              m.y + 0.5 * (m.height - 1), m.area] for m in parts]
    joined = True
    while joined:
        joined = False
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                a, b = boxes[i], boxes[j]
                union = [min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]), a[4] + b[4]]
                if union[2] - union[0] + 1 <= MARKER_SIZE_PX[1] and union[3] - union[1] + 1 <= MARKER_SIZE_PX[1]:
                    boxes[i] = union
                    del boxes[j]
                    joined = True
                    break
            if joined:
                break
    out = []
    for x0, y0, x1, y1, area in boxes:
        width, height = int(round(x1 - x0 + 1)), int(round(y1 - y0 + 1))
        fill = area / (width * height)
        if smallest <= width <= MARKER_SIZE_PX[1] and smallest <= height <= MARKER_SIZE_PX[1] \
                and fill >= MARKER_FILL:
            out.append(raster.Marker(0.5 * (x0 + x1), 0.5 * (y0 + y1), width, height, int(area), fill))
    return out


def _markers(mask):
    """`(marker, whole)`: the markers of a panel's red mask, and whether each was found as it is drawn."""
    found = [(m, True) for m in _joined(mask, MARKER_SIZE_PX[0])]
    for core in _joined(raster.without_thin(mask, CURVE_PX), CURVE_PX):
        if all(np.hypot(core.x - m.x, core.y - m.y) > MARKER_SIZE_PX[0] for m, _ in found):
            found.append((core, False))
    return sorted(found, key=lambda pair: pair[0].x)


def _cap(image, x, start, step):
    """The row of the nearest cap from `start` going `step` (-1 up, +1 down) across column `x`, or None."""
    w = CAP_WINDOW_PX
    for row in range(start, start + step * CAP_SEARCH_PX, step):
        red = _redish(image[row, x - w:x + w + 1])
        spans = raster.runs(red)
        merged = []
        for a, b in spans:
            if merged and a - merged[-1][1] <= 2:
                merged[-1] = (merged[-1][0], b)
            else:
                merged.append((a, b))
        for a, b in merged:
            if a < w + 1 and b > w and CAP_LENGTH_PX[0] <= b - a <= CAP_LENGTH_PX[1] and a > 0 and b < 2 * w + 1:
                return row
    return None


def read(pdf_path=PDF) -> Reading:
    image = pdf.embedded_image(pdf_path, *IMAGE_SIZE)
    dark = image.max(axis=2) < DARK
    red = raster.color_mask(image, RED, RED_TOLERANCE)
    reading = Reading(image, {}, {}, {}, [], 0, 0, 0, {})
    for level, panel in PANELS.items():
        x0, y0, x1, y1 = panel["box"]
        box = dark[y0:y1, x0:x1]
        rows = raster.runs(box.sum(axis=1) > 0.6 * box.shape[1], y0)
        cols = raster.runs(box.sum(axis=0) > 0.45 * box.shape[0], x0)
        if len(rows) != 2 or len(cols) != 2:
            raise ValueError(f"{level} hPa: found {len(rows)} frame rows and {len(cols)} frame columns; the "
                             "panel has 2 and 2")
        top, bottom, left, right = rows[0][1], rows[1][0], cols[0][1], cols[1][0]
        # Ticks are short dark lines inward from the frame; the frame's own corners are not ticks.
        t_rows = [0.5 * (a + b - 1) for a, b in raster.runs(dark[top + 3:bottom - 3, left + 2], top + 3)]
        l_cols = [0.5 * (a + b - 1) for a, b in raster.runs(dark[bottom - 3, left + 3:right - 3], left + 3)]
        wanted = panel["temperature_ticks_K"]
        if len(t_rows) != len(wanted) or len(l_cols) != len(LATITUDE_TICKS_DEG):
            raise ValueError(f"{level} hPa: found {len(t_rows)} temperature and {len(l_cols)} latitude ticks; "
                             f"the panel has {len(wanted)} and {len(LATITUDE_TICKS_DEG)}")
        temperature = calibrate.fit_axis(t_rows, wanted[::-1])
        latitude = calibrate.fit_axis(l_cols, LATITUDE_TICKS_DEG)
        mask = np.zeros_like(red)
        mask[top:bottom, left:right] = red[top:bottom, left:right]
        lx0, ly0, lx1, ly1 = panel["legend"]
        mask[ly0:ly1, lx0:lx1] = False
        pending = []
        for marker, whole in _markers(mask):
            lat = float(latitude.value(marker.x))
            found = [(date, s) for date, s in SETS.items() if s["latitudes"][0] <= lat < s["latitudes"][1]]
            if not found:
                continue
            date, spec = found[0]
            square = marker.width >= SQUARE_PX and marker.height >= SQUARE_PX
            clean = whole and (marker.fill > 0.85 or (0.45 < marker.fill < 0.68 and not square))
            if clean and square != spec["square"]:
                reading.mismatched += 1
                continue
            reading.from_cores += not whole
            x = int(round(marker.x))
            reach = (MARKER_SIZE_PX[1] + 1) // 2
            up = _cap(image, x, int(round(marker.y)) - reach, -1)
            down = _cap(image, x, int(round(marker.y)) + reach, +1)
            T = float(temperature.value(marker.y))
            pending.append((marker, date, lat, T,
                            np.nan if down is None else T - float(temperature.value(down)),
                            np.nan if up is None else float(temperature.value(up)) - T, up, down))
        minus = float(np.nanmedian([p[4] for p in pending]))
        plus = float(np.nanmedian([p[5] for p in pending]))
        for marker, date, lat, T, low, high, up, down in pending:
            reading.hidden_caps += (up is None) + (down is None)
            reading.points.append(Point(level, date, lat, T, minus if down is None else low,
                                        plus if up is None else high, marker.x, marker.y,
                                        np.nan if up is None else up, np.nan if down is None else down,
                                        marker.fill, (marker.width, marker.height)))
        reading.latitude[level], reading.temperature[level] = latitude, temperature
        reading.frames[level] = (left, top, right, bottom)
        reading.trace_K[level] = float(temperature.span(TRACE_PX))
    reading.points.sort(key=lambda p: (-p.level_hPa, p.date, p.latitude_deg))
    return reading


def level_ranges(reading: Reading) -> dict:
    """Each level's `(low, high)` pressure in Pa, its half range in ln p and the scale height used, km."""
    out = {}
    for level in PANELS:
        T = float(np.mean([p.temperature_K for p in reading.points if p.level_hPa == level]))
        scale_height_km = GAS_CONSTANT * T / (MOLAR_MASS_KG * GRAVITY_MS2) / 1000.0
        half = ALTITUDE_ERROR_KM / scale_height_km
        pressure = 100.0 * level
        out[level] = (pressure * np.exp(-half), pressure * np.exp(half), half, scale_height_km, T)
    return out


def write(reading: Reading) -> list:
    comments = [
        "CIRS limb temperatures at 10 and 1 hPa, Sylvestre et al. (2015), Icarus 258, 224, Fig. 7, traced from",
        "the figure's image by src/casspian/tools/sylvestre2015/temperatures.py (SPEC_24 Step 1).",
        "Two sets by one algorithm, each row with its own date: 2010-02-13 (the paper's Ls 7; 20 S to 20 N,",
        "the soundings of Guerlet et al. 2011) and 2010-09-23 (the paper's Ls 12; 25 N to 79 N).",
        "Each row is one limb sounding at one place, not a zonal mean. Latitude as traced, to the pixel.",
        "temperature_uncertainty_K is the larger half of the drawn error bar, with the tracing error of one",
        "pixel added in quadrature.",
    ]
    data = [(round(p.latitude_deg, 1) + 0.0, p.level_hPa, p.temperature_K,
             float(np.hypot(max(p.minus_K, p.plus_K), reading.trace_K[p.level_hPa])), p.date)
            for p in reading.points]
    out = write_table(OUTPUT, comments,
                      ["latitude_planetographic_deg", "pressure_mbar", "temperature_K",
                       "temperature_uncertainty_K", "date"], data, [".1f", "d", ".2f", ".2f", "s"])
    ranges = level_ranges(reading)
    lines = [
        "# CASSPIAN: properties of the temperatures in sylvestre2015_fig7.csv that are the data's own, written by",
        "# src/casspian/tools/sylvestre2015/temperatures.py (SPEC_24 Step 1). Each value with its source.",
        "#",
        "# Sylvestre et al. (2015), Icarus 258, 224. Cassini CIRS limb spectra; temperature and tangent altitude",
        "# retrieved together; He/H2 = 0.1355 (p. 227). A priori Lindal et al. (1985); the data govern from 20",
        "# to 0.003 hPa (pp. 226, 227). Latitude planetographic (the figure's axis). Each row is one sounding.",
        "# Table 2's errors, quadratic sums: +1.0/-2.0 K at 10 hPa, +1.1/-0.9 K at 1 hPa; the rows carry the",
        "# bars drawn on the figure.",
        "",
        "[level_range_Pa]",
        "# The retrieved tangent altitudes are uncertain by 7 km (p. 229). Divided by the scale height",
        "# R T / (M g) at the level, with T the rows' mean, M = 2.135 g/mol and g = 10.4 m/s2, that is the",
        "# level's half range in ln p, read as uniform (SPEC_24 section 5; SPEC_21 section 1 item 6).",
        "# One g for every latitude: from 25 to 80 N the true g varies by about 15 percent, which moves the half",
        "# range by about 0.02 (REVIEW_24_step1 item 8).",
    ]
    for level, (low, high, half, scale_height, T) in ranges.items():
        lines.append(f"# {level} hPa: T = {T:.1f} K, scale height {scale_height:.1f} km, half range {half:.3f}.")
        lines.append(f"{level} = [{low:.1f}, {high:.1f}]")
    lines += [
        "",
        "[layer_thickness_ln_p]",
        "# A row's vertical width: the paper gives a vertical resolution of 1 to 2 scale heights (p. 225), and",
        "# the middle of that range is written (SPEC_24 section 11a item F).",
    ]
    lines += [f"{level} = {ROW_WIDTH_LN_P}" for level in PANELS]
    Path(PROPERTIES).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return [out, Path(PROPERTIES)]


def overlay(reading: Reading, out):
    from casspian.tools.figures.overlay import image_axes

    figure, axes = image_axes(reading.image, (0, 0, IMAGE_SIZE[0], 811), scale=1.6)
    for p in reading.points:
        color = "lime" if p.date == "2010-02-13" else "cyan"
        axes.plot(p.x, p.y, "o", ms=14, mfc="none", mec=color, mew=1.2)
        axes.plot([p.x - 9, p.x + 9], [p.top, p.top], "-", color=color, lw=1.2)
        axes.plot([p.x - 9, p.x + 9], [p.bottom, p.bottom], "-", color=color, lw=1.2)
    figure.savefig(out, dpi=100)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pdf", default=PDF)
    args = parser.parse_args(argv)
    reading = read(args.pdf)
    for path in write(reading):
        print(f"wrote {path}")
    print(f"{len(reading.points)} rows; {reading.mismatched} markers of the wrong shape, "
          f"{reading.hidden_caps} caps hidden, {reading.from_cores} markers found with the curves removed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
