"""CIRS temperatures at 110 and 330 mbar inside the window: Fletcher et al. (2016) Fig. 4, read. SPEC_24 Step 1.

**Fletcher, L. N., et al. 2016, Icarus 264, 137**, page 5 of the PDF. Fig. 4a and 4b: temperature at 110 and
330 mbar against planetographic latitude, one disc for each latitude and month from 2004 to 2014, colored by
date. These are the retrievals themselves, not the paper's regression (p. 141).

**The key** is a bar of 100 colored cells above the panels, with years marked along its top and heliocentric
longitude along its bottom. It is linear in heliocentric longitude, 1.25 deg a cell; the cells are not months
(SPEC_24 section 11a item A).

**The reading**, from the page's drawing commands (`tools.figures.pdf`):

1. The key's cells are its filled rectangles, neighbors of one color merged (`tools.figures.colorkey`). Its
   solar longitude is linear through the bottom ticks at 300 to 40 deg; its date is linear between the top ticks
   at the starts of 2005 to 2014.
2. Each panel's frame is known by its place on the page. Latitude is linear through the 13 long ticks every
   15 deg, temperature through the long ticks at the labeled values.
3. A point is a filled disc of 17 points; its place is the center of its bounding box and its cell the one key
   entry whose color it matches within `COLOR_TOLERANCE`. A disc that matches none or several is dropped and
   counted.

**The rows written** (`rows`):

* Only discs whose cell lies wholly inside the window, by the key's own solar longitude: the cell begins at or
  after `WINDOW_LS[0]` and ends at or before `WINDOW_LS[1]`. Each row carries its cell's span of solar longitude
  and of date.
* The spectra were averaged in bins 4 deg wide every 2 deg (p. 139), so neighbors share spectra. Rows are written
  only from bins centered on multiples of the bin width (SPEC_24 section 11a item K).
* Spectra at 2.5 and at 15 cm-1 were both retrieved and both drawn (p. 139), so a latitude can appear more than
  once in a cell; the figure does not tell them apart. The discs of one level, cell and latitude are averaged
  into one row (`places`; SPEC_24 Step 1 review, item 5); `duplicates` counts them.
* The error is 1.0 K for every row, the upper end of the caption's 0.5 to 1.0 K (SPEC_24 section 11a).
"""

from __future__ import annotations

import argparse
import datetime
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from casspian.tools.figures import calibrate, colorkey, pdf, vector
from casspian.tools.figures.table import write_table
from casspian.tools.fletcher2016 import functional_derivatives


PDF = "docs/Cassini Epoch/1-s2.0-S0019103515004121-main.pdf"
PAGE = 5
#: The window, in solar longitude (SPEC_24 section 1 item 1).
WINDOW_LS = (0.0, 16.2)
#: Each panel: its printed level (mbar), a point inside its frame (page units), and its labeled ticks (K).
PANELS = {
    110: {"inside": (450.0, 620.0), "temperature_ticks_K": (80.0, 85.0, 90.0, 95.0)},
    330: {"inside": (450.0, 480.0), "temperature_ticks_K": (92.0, 94.0, 96.0, 98.0, 100.0, 102.0)},
}
LATITUDE_TICKS_DEG = np.arange(-90.0, 90.0 + 1e-9, 15.0)
LATITUDE_LONG_TICK = (2.0, 2.5)
TEMPERATURE_LONG_TICK = (2.4, 2.7)
DISC_POINTS = 17
#: The key: a point inside it, the height of its cells, and its two sets of ticks.
KEY_INSIDE = (440.0, 709.0)
KEY_CELL_HEIGHT = (4.0, 6.0)
KEY_LS_TICKS_DEG = (-60.0, -40.0, -20.0, 0.0, 20.0, 40.0)     # printed 300, 320, 340, 360, 20, 40
KEY_LS_TICK = (0.08, 0.2)            # the long ticks under the key, by length
KEY_YEARS = np.arange(2005, 2015)
KEY_YEAR_TICK = (0.2, 0.4)
COLOR_TOLERANCE = 1e-4
BIN_WIDTH_DEG = 4.0
ERROR_K = 1.0

OUTPUT = "data_static/temperatures/fletcher2016_fig4.csv"
PROPERTIES = "data_static/temperatures/fletcher2016_fig4.toml"


@dataclass(frozen=True)
class Point:
    level_mbar: int
    cell: int
    latitude_deg: float       #: planetographic
    temperature_K: float
    order: int                #: its place in the drawing order
    x: float
    y: float


@dataclass
class Reading:
    latitude: dict
    temperature: dict
    frames: dict
    key_ls: calibrate.Axis            #: solar longitude, deg from the equinox, in page x
    key_year: np.ndarray              #: the year ticks' positions
    cells: list                       #: (fill, low x, high x)
    points: list
    dropped: int
    disc_radius: float

    def cell_ls(self, cell):
        return tuple(float(v) for v in self.key_ls.value(self.cells[cell][1:]))

    def cell_dates(self, cell):
        out = []
        for year in np.interp(self.cells[cell][1:], self.key_year, KEY_YEARS.astype("float64")):
            first = datetime.date(int(year), 1, 1)
            days = (datetime.date(int(year) + 1, 1, 1) - first).days
            out.append(first + datetime.timedelta(days=int(round((year - int(year)) * days))))
        return tuple(out)

    def in_window(self, cell):
        low, high = self.cell_ls(cell)
        return low >= WINDOW_LS[0] and high <= WINDOW_LS[1]


def _frame_around(paths, inside):
    x, y = inside
    horizontal = [s for s in vector.segments(paths, "horizontal") if s[1] < x < s[2] and s[2] - s[1] > 100.0]
    vertical = [s for s in vector.segments(paths, "vertical") if s[1] < y < s[2] and s[2] - s[1] > 3.0]
    return (max(s[0] for s in vertical if s[0] < x), max(s[0] for s in horizontal if s[0] < y),
            min(s[0] for s in vertical if s[0] > x), min(s[0] for s in horizontal if s[0] > y))


def read(pdf_path=PDF) -> Reading:
    paths = pdf.painted_paths(pdf_path, PAGE)
    kx0, ky0, kx1, ky1 = _frame_around(paths, KEY_INSIDE)
    key_paths = [p for p in vector.select(paths, operator="f", points=4)
                 if KEY_CELL_HEIGHT[0] < (p.high - p.low)[1] < KEY_CELL_HEIGHT[1]
                 and kx0 - 0.1 <= p.low[0] and p.high[0] <= kx1 + 0.1 and ky0 - 0.1 <= p.low[1] <= ky1]
    cells = colorkey.cells(key_paths)
    stubs = [s for s in vector.segments(paths, "vertical") if kx0 - 0.1 <= s[0] <= kx1 + 0.1]
    ls_ticks = sorted(set(round(s[0], 2) for s in stubs
                          if abs(s[1] - ky0) < 0.02 and KEY_LS_TICK[0] <= s[2] - s[1] <= KEY_LS_TICK[1]))
    year_ticks = sorted(set(round(s[0], 2) for s in stubs
                            if abs(s[2] - ky1) < 0.02 and KEY_YEAR_TICK[0] <= s[2] - s[1] <= KEY_YEAR_TICK[1]))
    if len(ls_ticks) != len(KEY_LS_TICKS_DEG) or len(year_ticks) != KEY_YEARS.size:
        raise ValueError(f"the key: found {len(ls_ticks)} longitude and {len(year_ticks)} year ticks; it has "
                         f"{len(KEY_LS_TICKS_DEG)} and {KEY_YEARS.size}")
    key_ls = calibrate.fit_axis(ls_ticks, KEY_LS_TICKS_DEG)
    key_colors = np.array([c[0] for c in cells])

    reading = Reading({}, {}, {}, key_ls, np.array(year_ticks), cells, [], 0, 0.0)
    for level, panel in PANELS.items():
        x0, y0, x1, y1 = frame = _frame_around(paths, panel["inside"])
        inside = [p for p in paths if x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
                  and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
        latitude = calibrate.fit_axis(vector.ticks(inside, "vertical", y0, length=LATITUDE_LONG_TICK),
                                      LATITUDE_TICKS_DEG)
        temperature = calibrate.fit_axis(vector.ticks(inside, "horizontal", x0, length=TEMPERATURE_LONG_TICK),
                                         panel["temperature_ticks_K"])
        discs = vector.select(inside, operator="f", points=DISC_POINTS)
        cell = colorkey.assign([d.fill for d in discs], key_colors, COLOR_TOLERANCE)
        reading.dropped += int(np.count_nonzero(cell < 0))
        for disc, k in zip(discs, cell):
            if k >= 0:
                cx, cy = disc.center
                reading.points.append(Point(level, int(k), float(latitude.value(cx)),
                                            float(temperature.value(cy)), disc.order, float(cx), float(cy)))
        reading.disc_radius = float(0.5 * (discs[0].high - discs[0].low)[0])
        reading.latitude[level], reading.temperature[level], reading.frames[level] = latitude, temperature, frame
    return reading


def rows(reading: Reading) -> list:
    out = []
    for p in reading.points:
        on_bin = abs(p.latitude_deg / BIN_WIDTH_DEG - round(p.latitude_deg / BIN_WIDTH_DEG)) < 0.02
        if on_bin and reading.in_window(p.cell):
            out.append(p)
    return sorted(out, key=lambda p: (p.level_mbar, p.cell, p.latitude_deg, p.order))


def places(reading: Reading) -> list:
    """The rows written: `(level, cell, latitude, mean temperature, discs)`, the discs of `rows` that share a
    level, a cell and a latitude averaged."""
    held = {}
    for p in rows(reading):
        held.setdefault((p.level_mbar, p.cell, round(p.latitude_deg)), []).append(p.temperature_K)
    return [(level, cell, latitude, float(np.mean(T)), len(T)) for (level, cell, latitude), T in sorted(held.items())]


def duplicates(points) -> Counter:
    """How many (level, cell, latitude) hold one disc, two, three: a Counter of the multiplicities."""
    held = Counter((p.level_mbar, p.cell, round(p.latitude_deg)) for p in points)
    return Counter(held.values())


def write(reading: Reading, widths) -> list:
    table = places(reading)
    window_cells = sorted(set(cell for _, cell, _, _, _ in table))
    comments = [
        "CIRS temperatures at 110 and 330 mbar, Fletcher et al. (2016), Icarus 264, 137, Fig. 4, read from the",
        "figure's drawing commands by src/casspian/tools/fletcher2016/temperatures.py (SPEC_24 Step 1).",
        "Zonal means of far-infrared nadir spectra in bins 4 deg wide; only the bins centered on multiples of",
        "4 deg, so that no spectrum enters two rows. Each point is dated by the cell of the figure's color key",
        "it is drawn in: the cells wholly inside solar longitude 0 to 16.2, each 1.25 deg wide. The solar",
        "longitude is the key's own, counted from the equinox; date is the cell's span by the key's year marks.",
        "A latitude drawn two or three times in a cell was retrieved from spectra at two resolutions, or in two",
        "months that share the cell; the figure does not say which. Those discs are averaged into one row.",
        "temperature_uncertainty_K is 1.0 K for every row, the upper end of the caption's 0.5 to 1.0 K, and is",
        "not reduced where discs were averaged, since they may share spectra.",
    ]
    data = []
    for level, cell, latitude, T, _ in table:
        ls = reading.cell_ls(cell)
        first, last = reading.cell_dates(cell)
        data.append((latitude + 0.0, level, T, ERROR_K, ls[0], ls[1],
                     f"{first.isoformat()}/{last.isoformat()}"))
    out = write_table(OUTPUT, comments,
                      ["latitude_planetographic_deg", "pressure_mbar", "temperature_K",
                       "temperature_uncertainty_K", "solar_longitude_start_deg", "solar_longitude_end_deg", "date"],
                      data, [".1f", "d", ".2f", ".1f", ".2f", ".2f", "s"])
    lines = [
        "# CASSPIAN: properties of the temperatures in fletcher2016_fig4.csv that are the data's own, written by",
        "# src/casspian/tools/fletcher2016/temperatures.py (SPEC_24 Step 1). Each value with its source.",
        "#",
        "# Fletcher et al. (2016), Icarus 264, 137. Cassini CIRS far-infrared nadir spectra (10 to 600 cm-1) at",
        "# 2.5 and 15 cm-1, retrieved with NEMESIS; helium at a mole fraction of 0.135 (p. 141). Latitude",
        "# planetographic. Zonal means in bins 4 deg wide, one retrieval per latitude and month.",
        f"# Cells of the color key written: {window_cells[0]} to {window_cells[-1]} of 0 to 99.",
        "",
        "[layer_thickness_ln_p]",
        "# A row's vertical width: the full width at half maximum of the temperature functional derivative at",
        "# the wavenumber where it peaks at the level, from Fletcher et al. (2007), Icarus 189, 457, Fig. 1a, a",
        "# contour plot in steps of 0.1 read by src/casspian/tools/fletcher2016/functional_derivatives.py",
        "# (SPEC_24 section 11a item F). The maximum is known only to lie between two contours; the width for",
        "# its middle is written and the widths for its ends are the range given. That paper's Table 2 gives",
        "# 114 to 885 mbar for the whole 10 to 500 cm-1 band, 2.05 in ln p: an upper bound, not one level's.",
    ]
    for level, width in widths.items():
        lines.append(f"# {level:g} mbar: at {width.wavenumber_cm:.0f} cm-1, the maximum at {width.peak_mbar:.0f} "
                     f"mbar, half maximum at {width.half_mbar[0]:.0f} and {width.half_mbar[1]:.0f} mbar; "
                     f"range {width.ln_p_range[0]:.2f} to {width.ln_p_range[1]:.2f}.")
        lines.append(f"{level:g} = {width.ln_p:.2f}")
    Path(PROPERTIES).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return [out, Path(PROPERTIES)]


def overlay(reading: Reading, pdf_path, out):
    from casspian.tools.figures.overlay import page_axes

    frames = list(reading.frames.values())
    box = (min(f[0] for f in frames) - 30, min(f[1] for f in frames) - 20,
           max(f[2] for f in frames) + 8, max(f[3] for f in frames) + 45)
    figure, axes = page_axes(pdf_path, PAGE, box, dpi=800, scale=7.0)
    written = rows(reading)
    in_window = [p for p in reading.points if reading.in_window(p.cell)]
    axes.plot([p.x for p in in_window], [p.y for p in in_window], "o", ms=7, mfc="none", mec="gray", mew=0.5)
    axes.plot([p.x for p in written], [p.y for p in written], "o", ms=7, mfc="none", mec="black", mew=1.0)
    for cell in sorted(set(p.cell for p in in_window)):
        _, low, high = reading.cells[cell]
        axes.plot([low, high], [KEY_INSIDE[1] + 4.0] * 2, "-", color="black", lw=2)
    figure.savefig(out, dpi=120)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pdf", default=PDF)
    parser.add_argument("--pdf-2007", default=functional_derivatives.PDF)
    args = parser.parse_args(argv)
    reading = read(args.pdf)
    widths = functional_derivatives.read(args.pdf_2007).widths
    for path in write(reading, widths):
        print(f"wrote {path}")
    print(f"{len(reading.points)} discs read, {reading.dropped} dropped by the color rule, "
          f"{len(rows(reading))} discs in the window's cells on the kept bins, "
          f"{len(places(reading))} rows written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
