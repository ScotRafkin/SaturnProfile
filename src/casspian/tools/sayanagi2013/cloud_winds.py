"""The cloud-tracked zonal wind of 7 September 2010: Sayanagi et al. (2013) Fig. 15a, read. SPEC_24 Step 1.

**Step 1's record, not an observation.** The source's own table, read by `cloud_table.py`, replaces this tracing
(SPEC_24 section 11d); the two agree to a median of 0.02 m/s over 15 to 70 N.

**Sayanagi, K. M., et al. 2013, Icarus 223, 460**, page 14 of the PDF. Fig. 15a: zonal wind against planetocentric
latitude, 15 N to 70 N, from Cassini ISS CB2 images of 7 September 2010 (the dotted curve), with three other
dates and Voyager's. System III, eastward positive, latitudes on a 60268 by 54364 km ellipsoid (p. 461).

**The reading**, from the page's drawing commands (`tools.figures.pdf`):

1. The frame is known by its place on the page. Wind is linear through the long ticks every 100 m/s from -100 to
   300, latitude through the long ticks every 10 deg from 20 to 70.
2. The curve is the one stroked path with the dotted pattern `DASH` in panel (a). It is one polyline, single
   valued in latitude, with a vertex about every 0.1 deg: the correlation was made on maps of 0.1 deg a pixel
   (p. 461).
3. **Bridges.** In five stretches the polyline crosses a degree or more in one straight segment, where the
   paper's Fig. 14b shows a weak correlation. A step longer than `BRIDGE_MULTIPLE` times the curve's own median
   step is a bridge, and it holds no measurement.

**The rows written** (`rows`): the curve read every `ROW_SPACING_DEG` of planetocentric latitude, linear between
its two neighboring vertices, none inside a bridge (SPEC_24 section 11a). Neighboring vertices are not
independent, since cloud features span several pixels of the map; 0.5 deg is the Voyager table's spacing. The
error is `ERROR_MS` for every row (SPEC_24 section 11 item 4; the paper gives 3.8 m/s for this date at 32.6 N).
The table's latitude is planetographic, the standard form of a wind table, converted on the paper's ellipsoid.

**The level** is not given by this paper, which says CB2 senses the top of the tropospheric cloud deck (p. 472).
Garcia-Melendo et al. (2011, Icarus 215, 62; abstract) give 350 to 500 mbar for the continuum-band filters of the
same camera, which is the range written (SPEC_24 section 11a item F).
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from casspian.lib.latitude import planetographic_from_ellipsoid
from casspian.tools.figures import calibrate, pdf, vector
from casspian.tools.figures.table import write_table


PDF = "docs/Cassini Epoch/1-s2.0-S0019103512005192-main.pdf"
PAGE = 14
PANEL_INSIDE = (445.0, 640.0)
WIND_TICKS_MS = (-100.0, 0.0, 100.0, 200.0, 300.0)
LATITUDE_TICKS_DEG = (20.0, 30.0, 40.0, 50.0, 60.0, 70.0)
LONG_TICK = (2.8, 3.4)
DASH = (0.91, 2.27)
#: A step this many times the median vertex step is a bridge. The basis: the vertices are 0.1 deg apart, the map's
#: pixel, so a step of three pixels or more has at least two measurements missing between its ends.
BRIDGE_MULTIPLE = 3.0
ROW_SPACING_DEG = 0.5
ERROR_MS = 4.0
#: The paper's ellipsoid (p. 461), km.
EQUATORIAL_RADIUS_KM, POLAR_RADIUS_KM = 60268.0, 54364.0
LEVEL_RANGE_PA = (3.5e4, 5.0e4)

OUTPUT = "data_static/winds/sayanagi2013_fig15a.csv"
PROPERTIES = "data_static/winds/sayanagi2013_fig15a.toml"


@dataclass
class Reading:
    wind: calibrate.Axis
    latitude: calibrate.Axis       #: planetocentric
    frame: tuple
    curve: np.ndarray              #: the polyline, page units, south to north
    latitude_deg: np.ndarray       #: its vertices
    u_ms: np.ndarray
    bridges: list                  #: (south, north), deg
    reading_error_ms: float
    reading_error_deg: float


def read(pdf_path=PDF) -> Reading:
    paths = pdf.painted_paths(pdf_path, PAGE)
    x, y = PANEL_INSIDE
    horizontal = [s for s in vector.segments(paths, "horizontal") if s[1] < x < s[2] and s[2] - s[1] > 100.0]
    vertical = [s for s in vector.segments(paths, "vertical") if s[1] < y < s[2] and s[2] - s[1] > 100.0]
    x0, y0 = max(s[0] for s in vertical if s[0] < x), max(s[0] for s in horizontal if s[0] < y)
    x1, y1 = min(s[0] for s in vertical if s[0] > x), min(s[0] for s in horizontal if s[0] > y)
    inside = [p for p in paths if x0 - 0.1 <= p.low[0] and p.high[0] <= x1 + 0.1
              and y0 - 0.1 <= p.low[1] and p.high[1] <= y1 + 0.1]
    wind = calibrate.fit_axis(vector.ticks(inside, "vertical", y0, length=LONG_TICK), WIND_TICKS_MS)
    # The frame's bottom corner is drawn as a short tick, so the long ticks on the left are the labeled ones.
    latitude = calibrate.fit_axis(vector.ticks(inside, "horizontal", x0, length=LONG_TICK), LATITUDE_TICKS_DEG)
    found = vector.select(inside, operator="S", dash=DASH, points=(50, 10**6), tolerance=1e-2)
    if len(found) != 1:
        raise ValueError(f"{len(found)} dotted curves in panel (a); the figure has one")
    curve = vector.polyline(found[0])
    if np.any(np.diff(curve[:, 1]) <= 0.0) and np.any(np.diff(curve[:, 1]) >= 0.0):
        raise ValueError("the dotted curve is not single valued in latitude")
    curve = curve[np.argsort(curve[:, 1])]
    bridges = [tuple(float(v) for v in latitude.value(b))
               for b in vector.bridged(curve, 1, BRIDGE_MULTIPLE)]
    return Reading(wind, latitude, (x0, y0, x1, y1), curve, latitude.value(curve[:, 1]),
                   wind.value(curve[:, 0]), bridges, float(wind.span(0.5 * found[0].width)),
                   float(latitude.span(0.5 * found[0].width)))


def rows(reading: Reading):
    """`(planetocentric latitude, wind)` every `ROW_SPACING_DEG`, none inside a bridge."""
    lat = reading.latitude_deg
    first = np.ceil(lat[0] / ROW_SPACING_DEG - 1e-9)
    last = np.floor(lat[-1] / ROW_SPACING_DEG + 1e-9)
    grid = np.arange(first, last + 1) * ROW_SPACING_DEG
    keep = np.array([not any(south < value < north for south, north in reading.bridges) for value in grid])
    grid = np.clip(grid[keep], lat[0], lat[-1])
    return grid, np.interp(grid, lat, reading.u_ms)


def write(reading: Reading) -> list:
    lat_c, u = rows(reading)
    flattening = 1.0 - POLAR_RADIUS_KM / EQUATORIAL_RADIUS_KM
    lat_g = np.degrees(planetographic_from_ellipsoid(np.radians(lat_c), flattening))
    import textwrap
    spans = textwrap.wrap("(planetocentric, deg N: " + ", ".join(
        f"{south:.1f} to {north:.1f}" for south, north in reading.bridges) + ").", 100)
    comments = [
        "NOT AN OBSERVATION: Step 1's record only. The source's own table, sayanagi2013_cb2_20100907.csv, written",
        "by cloud_table.py, replaces this tracing (SPEC_24 section 11d).",
        "Cloud-tracked zonal wind of 7 September 2010 (Ls 13.3), Cassini ISS CB2, Sayanagi et al. (2013),",
        "Icarus 223, 460, Fig. 15a (the dotted curve), read from the figure's drawing commands by",
        "src/casspian/tools/sayanagi2013/cloud_winds.py (SPEC_24 Step 1). System III, eastward positive.",
        "The curve is read every 0.5 deg of planetocentric latitude, its own, and converted to planetographic",
        "on the paper's 60268 by 54364 km ellipsoid. No row where the curve crosses a stretch in one straight",
        "segment longer than three times its own step",
        *spans,
        "u_rms_ms is 4 m/s for every row (SPEC_24 section 11 item 4); the paper states 3.8 m/s for this date,",
        "the spread of its correlation, at 32.6 N.",
    ]
    data = write_table(OUTPUT, comments, ["latitude_planetographic_deg", "u_ms", "u_rms_ms"],
                       zip(lat_g, u, np.full(u.shape, ERROR_MS)), [".3f", ".1f", ".1f"])
    lines = [
        "# CASSPIAN: properties of the winds in sayanagi2013_fig15a.csv that are the data's own, written by",
        "# src/casspian/tools/sayanagi2013/cloud_winds.py (SPEC_24 Step 1). Each value with its source.",
        "#",
        "# Sayanagi et al. (2013), Icarus 223, 460. One-dimensional correlation of Cassini ISS CB2 image pairs",
        "# mapped at 0.1 deg a pixel; 7 September 2010. Latitude planetocentric in the paper, planetographic in",
        "# the table. System III, eastward positive.",
        "",
        "[observation_level]",
        "# The paper says CB2 senses the top of the tropospheric cloud deck (p. 472) and gives no pressure.",
        "# Garcia-Melendo et al. (2011), Icarus 215, 62, abstract: the upper troposphere, from about 350 mbar to",
        "# about 500 mbar, for the continuum-band filters of the same camera. Read as uniform.",
        f"range_Pa = [{LEVEL_RANGE_PA[0]:.1e}, {LEVEL_RANGE_PA[1]:.1e}]",
    ]
    Path(PROPERTIES).write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return [data, Path(PROPERTIES)]


def overlay(reading: Reading, pdf_path, out):
    from casspian.tools.figures.overlay import page_axes

    x0, y0, x1, y1 = reading.frame
    figure, axes = page_axes(pdf_path, PAGE, (x0 - 30, y0 - 15, x1 + 8, y1 + 8), dpi=800, scale=6.0)
    lat, u = rows(reading)
    axes.plot(reading.wind.position(u), reading.latitude.position(lat), "o", ms=6, mfc="none", mec="red", mew=0.8)
    for south, north in reading.bridges:
        axes.axhspan(reading.latitude.position(south), reading.latitude.position(north), color="blue", alpha=0.12)
    figure.savefig(out, dpi=120)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pdf", default=PDF)
    args = parser.parse_args(argv)
    reading = read(args.pdf)
    for path in write(reading):
        print(f"wrote {path}")
    print(f"{reading.latitude_deg.size} vertices, {len(reading.bridges)} bridges, {rows(reading)[0].size} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
