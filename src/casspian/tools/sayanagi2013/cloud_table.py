"""The cloud-tracked zonal wind of 7 September 2010 from K. M. Sayanagi's own table, with each row's error read from
the width of the correlation signal in Fig. 14b. SPEC_24 section 11d.

**The table.** `u_maxcorr_prof-vs-lat_1662cb2cl2.dat.pac`, sent by the author on 4 December 2026 (his note beside
it): planetocentric latitude and eastward wind of the CB2 profile of Sayanagi et al. (2013, Icarus 223, 460)
Fig. 15a, one value for every 0.1 deg pixel row of the map, none where the correlation found nothing. System III
(Omega = 1.638e-4 s-1), eastward positive. It replaces the curve `cloud_winds.py` traced from the figure, which is
kept as Step 1's record and is not an observation.

**The rows written** (`rows`): his values at every `ROW_SPACING_DEG` of planetocentric latitude from 15 N to 70 N,
the range he published, each the file's own value at that latitude and none where the file has no row there. By
his note the map is oversampled, so neighboring rows of the file are not independent; 0.5 deg is the spacing of
the Voyager table. South of 15 N the file's values are not measurements by his account, and north of 70 N he
found the data unusable.

**The error** (`widths`), as he suggests: "if you quantify the width of the dark signal that traces the wind
detection, that would be one way to do it". Fig. 14b (page 13 of the PDF) draws the correlation against shift
speed and latitude in gray, dark where it is high, as filled contours. The fills are read from the
drawing itself (`casspian.tools.figures.vectormap`), not from a rendering of the page, so the frame, its ticks and
the labels are never in a row's signal. At each row's latitude the gray on top is read along the shift speed, one
less the fill's black, exact and constant between the contours' edges:

1. the row's median gray, by length along the row, is the background;
2. the width is that of the trough through the table's speed at half its depth, by the general rule of
   `casspian.tools.figures.trough` (SPEC_24 section 11f item 3): out from the trough's minimum on each side to
   half depth or the first local maximum, whichever comes first; one side short of half depth, twice the other
   side's half-width; both, no width;
3. one sigma is that width divided by `FWHM_PER_SIGMA`;
4. the navigation error the caption states for this date, `NAVIGATION_MS`, is added in quadrature (the caption
   says the spread of the correlation is the larger).

Where the rule finds no width, or the row is not painted from one side of the panel to the other (a row on the
map's edge), there is no row. The drawing's unfilled corners, where the map has no data, are white cells and read
as such. The gray scale is taken as linear in the correlation signal; the figure has no scale bar. The table's latitude is planetographic, the standard form of a wind table, converted on the
paper's ellipsoid.

**The level** is unchanged from Step 1: the paper gives none, and Garcia-Melendo et al. (2011, Icarus 215, 62)
give 350 to 500 mbar for the continuum-band filters of the same camera (SPEC_24 section 11a item F).
"""

from __future__ import annotations

import argparse
import textwrap
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from casspian.lib.latitude import planetographic_from_ellipsoid
from casspian.tools.figures import calibrate, pdf, vector, vectormap
from casspian.tools.figures.table import write_table
from casspian.tools.figures.trough import half_depth_width

SOURCE = "docs/Cassini Epoch/Kunio Response/u_maxcorr_prof-vs-lat_1662cb2cl2.dat.pac"
PDF = "docs/Cassini Epoch/1-s2.0-S0019103512005192-main.pdf"
PAGE = 13
#: A point inside panel (b), page units: the frame is found around it.
PANEL_INSIDE = (400.0, 400.0)
SPEED_TICKS_MS = (-100.0, 0.0, 100.0, 200.0, 300.0)
LATITUDE_TICKS_DEG = (20.0, 30.0, 40.0, 50.0, 60.0, 70.0)
LONG_TICK = (2.8, 3.4)
#: How closely a row's painted ends must meet the frame for the drawing to count as reaching it, page units:
#: two widths of the frame's line (0.5). The cells end 0.02 from the frame's center line. It selects nothing
#: about the data.
FRAME_MATCH = 1.0
#: The published range, Fig. 15a (SPEC_24 section 11d item 2).
LATITUDE_RANGE_DEG = (15.0, 70.0)
ROW_SPACING_DEG = 0.5
#: The file's latitudes sit within this of a tenth of a degree.
LATITUDE_MATCH_DEG = 0.02
#: The full width at half maximum of a Gaussian, in its standard deviations.
FWHM_PER_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))
#: Fig. 14 caption: "+-3.8 m s-1 on September 7, 2010", the navigation uncertainty.
NAVIGATION_MS = 3.8
#: The paper's ellipsoid (p. 461), km.
EQUATORIAL_RADIUS_KM, POLAR_RADIUS_KM = 60268.0, 54364.0
LEVEL_RANGE_PA = (3.5e4, 5.0e4)

OUTPUT = "data_static/winds/sayanagi2013_cb2_20100907.csv"
PROPERTIES = "data_static/winds/sayanagi2013_cb2_20100907.toml"


def rows(source=SOURCE):
    """`(planetocentric latitude, wind)`: the file's own values every `ROW_SPACING_DEG` over the published range."""
    latitude, wind = np.loadtxt(source).T
    south, north = LATITUDE_RANGE_DEG
    grid = np.arange(round(south / ROW_SPACING_DEG), round(north / ROW_SPACING_DEG) + 1) * ROW_SPACING_DEG
    nearest = np.array([int(np.argmin(np.abs(latitude - value))) for value in grid])
    keep = np.abs(latitude[nearest] - grid) < LATITUDE_MATCH_DEG
    return grid[keep], wind[nearest[keep]]


@dataclass
class Panel:
    speed: calibrate.Axis          #: shift speed against page x
    latitude: calibrate.Axis       #: planetocentric latitude against page y
    frame: tuple                   #: x0, y0, x1, y1, page units
    cells: list                    #: the map's filled paths

    def along(self, latitude_deg):
        """`(speed at the edges, gray between them)` on the row's line across the map, the gray one less the
        black of the fill on top; nothing where the line is not painted from one side of the frame to the other."""
        edges, fills = vectormap.along(self.cells, float(self.latitude.position(latitude_deg)))
        whole = edges.size and abs(edges[0] - self.frame[0]) < FRAME_MATCH and abs(edges[-1] - self.frame[2]) < FRAME_MATCH
        if not whole or any(fill is None for fill in fills):
            return np.empty(0), np.empty(0)
        return self.speed.value(edges), np.array([1.0 - fill[-1] for fill in fills])


def panel(pdf_path=PDF) -> Panel:
    paths = pdf.painted_paths(pdf_path, PAGE)
    x, y = PANEL_INSIDE
    horizontal = [s for s in vector.segments(paths, "horizontal") if s[1] < x < s[2] and s[2] - s[1] > 100.0]
    vertical = [s for s in vector.segments(paths, "vertical") if s[1] < y < s[2] and s[2] - s[1] > 100.0]
    x0, y0 = max(s[0] for s in vertical if s[0] < x), max(s[0] for s in horizontal if s[0] < y)
    x1, y1 = min(s[0] for s in vertical if s[0] > x), min(s[0] for s in horizontal if s[0] > y)
    inside = [p for p in paths if p.operator == "S" and x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
              and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
    speed = calibrate.fit_axis(vector.ticks(inside, "vertical", y0, length=LONG_TICK), SPEED_TICKS_MS)
    latitude = calibrate.fit_axis(vector.ticks(inside, "horizontal", x0, length=LONG_TICK), LATITUDE_TICKS_DEG)
    cells = [p for p in paths if p.filled and x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
             and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
    return Panel(speed, latitude, (x0, y0, x1, y1), cells)


def width(edges, gray, at_ms):
    """The width at half depth of the dark trough through `at_ms` by the general rule (`figures.trough`), the
    row's median gray by length the background: `(full width, low edge, high edge, minimum, sides at half
    depth)`, or `None` where there is none. Each stretch of one gray is given to the rule as its two ends."""
    if gray.size == 0:
        return None
    if edges[0] > edges[-1]:
        edges, gray = edges[::-1], gray[::-1]
    order = np.argsort(gray)
    share = np.cumsum(np.diff(edges)[order]) / (edges[-1] - edges[0])
    background = float(gray[order][np.searchsorted(share, 0.5)])
    found = half_depth_width(np.column_stack([edges[:-1], edges[1:]]).ravel(), np.repeat(gray, 2), at_ms, background)
    return None if found is None else (found.width, found.low, found.high, found.minimum, float(found.sides))


@dataclass
class Reading:
    panel: Panel
    latitude_deg: np.ndarray       #: planetocentric, every row of the table's grid that the file holds
    u_ms: np.ndarray
    fwhm_ms: np.ndarray            #: NaN where no width is found
    low_ms: np.ndarray             #: the edges the width is drawn between
    high_ms: np.ndarray
    minimum_ms: np.ndarray         #: the trough's minimum
    sides: np.ndarray              #: sides that reached half depth, 2 or 1

    @property
    def kept(self):
        return np.isfinite(self.fwhm_ms)

    @property
    def error_ms(self):
        return np.hypot(self.fwhm_ms / FWHM_PER_SIGMA, NAVIGATION_MS)


def read(source=SOURCE, pdf_path=PDF) -> Reading:
    figure = panel(pdf_path)
    latitude, wind = rows(source)
    found = [width(*figure.along(lat), u) for lat, u in zip(latitude, wind)]
    column = lambda i: np.array([np.nan if f is None else f[i] for f in found])
    return Reading(figure, latitude, wind, column(0), column(1), column(2), column(3), column(4))


def write(reading: Reading) -> list:
    keep = reading.kept
    lat_c, u, error = reading.latitude_deg[keep], reading.u_ms[keep], reading.error_ms[keep]
    flattening = 1.0 - POLAR_RADIUS_KM / EQUATORIAL_RADIUS_KM
    lat_g = np.degrees(planetographic_from_ellipsoid(np.radians(lat_c), flattening))
    dropped = textwrap.wrap("No width, and so no row, at (planetocentric, deg N): "
                            + (", ".join(f"{v:.1f}" for v in reading.latitude_deg[~keep]) or "none") + ".", 100)
    comments = [
        "Cloud-tracked zonal wind of 7 September 2010 (Ls 13.3), Cassini ISS CB2: the profile of Sayanagi et al.",
        "(2013), Icarus 223, 460, Fig. 15a, from K. M. Sayanagi's own table (sent 4 December 2026), read by",
        "src/casspian/tools/sayanagi2013/cloud_table.py (SPEC_24 section 11d). System III, eastward positive.",
        "His values at every 0.5 deg of planetocentric latitude from 15 N to 70 N, none where his file has no",
        "row, converted to planetographic on the paper's 60268 by 54364 km ellipsoid.",
        "u_rms_ms: the width at half depth of the correlation trough of Fig. 14b through the row's speed (the",
        "rule of casspian.tools.figures.trough, SPEC_24 section 11f), divided by 2.355, with the caption's",
        "navigation error of 3.8 m/s added in quadrature.",
        *dropped,
    ]
    data = write_table(OUTPUT, comments, ["latitude_planetographic_deg", "u_ms", "u_rms_ms"],
                       zip(lat_g, u, error), [".3f", ".1f", ".1f"])
    lines = [
        "# CASSPIAN: properties of the winds in sayanagi2013_cb2_20100907.csv that are the data's own, written by",
        "# src/casspian/tools/sayanagi2013/cloud_table.py (SPEC_24 section 11d). Each value with its source.",
        "#",
        "# Sayanagi et al. (2013), Icarus 223, 460. One-dimensional correlation of Cassini ISS CB2 image pairs",
        "# mapped at 0.1 deg a pixel; 7 September 2010. Latitude planetocentric in the source, planetographic in",
        "# the table. System III, eastward positive.",
        "#",
        "# The error, u_rms_ms: the width at half depth of the dark trough of Fig. 14b through each row's speed,",
        "# divided by 2.355, with the caption's navigation error of 3.8 m/s in quadrature (his suggestion, his",
        "# note of 4 December 2026). The figure's gray scale is taken as linear in the correlation signal; the",
        "# figure has no scale bar.",
        "",
        "[observation_level]",
        "# The paper says CB2 senses the top of the tropospheric cloud deck (p. 472) and gives no pressure; its",
        "# author has none of his own (his note of 4 December 2026). Garcia-Melendo et al. (2011), Icarus 215, 62,",
        "# abstract: the upper troposphere, from about 350 mbar to about 500 mbar, for the continuum-band filters",
        "# of the same camera. Read as uniform.",
        f"range_Pa = [{LEVEL_RANGE_PA[0]:.1e}, {LEVEL_RANGE_PA[1]:.1e}]",
    ]
    Path(PROPERTIES).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return [data, Path(PROPERTIES)]


def overlay(reading: Reading, pdf_path, out):
    """The widths drawn over Fig. 14b: each kept row's speed with its full width at half depth, and the rows with
    no width marked at the table's speed."""
    from casspian.tools.figures.overlay import page_axes

    x0, y0, x1, y1 = reading.panel.frame
    figure, axes = page_axes(pdf_path, PAGE, (x0 - 32, y0 - 22, x1 + 8, y1 + 14), dpi=600, scale=6.0)
    speed, latitude = reading.panel.speed, reading.panel.latitude
    keep = reading.kept
    y = latitude.position(reading.latitude_deg)
    for sides, color in ((2.0, "red"), (1.0, "orange")):
        m = keep & (reading.sides == sides)
        axes.hlines(y[m], speed.position(reading.low_ms[m]), speed.position(reading.high_ms[m]), color=color, linewidth=1.2)
        axes.plot(speed.position(reading.u_ms[m]), y[m], "o", ms=3.5, mfc="none", mec=color, mew=0.8)
    axes.plot(speed.position(reading.u_ms[~keep]), y[~keep], "x", ms=6, color="blue", mew=1.0)
    figure.savefig(out, dpi=120)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", default=SOURCE)
    parser.add_argument("--pdf", default=PDF)
    args = parser.parse_args(argv)
    reading = read(args.source, args.pdf)
    for path in write(reading):
        print(f"wrote {path}")
    error = reading.error_ms[reading.kept]
    print(f"{reading.latitude_deg.size} rows in the file's range, {int((~reading.kept).sum())} with no width, "
          f"{int(reading.kept.sum())} written; error median {np.median(error):.1f} m/s, {error.min():.1f} to {error.max():.1f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
