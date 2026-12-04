"""The vertical width of a far-infrared CIRS temperature: Fletcher et al. (2007) Fig. 1a, read. SPEC_24 Step 1.

**Fletcher, L. N., et al. 2007, Icarus 189, 457**, page 5 of the PDF. Fig. 1a: the functional derivative of the
nadir radiance with respect to temperature, against wavenumber (10 to 500 cm-1) and pressure (0.05 to 1 bar),
normalized to one at its maximum, contours every 0.1. Fletcher et al. (2016) cite it for the vertical sensitivity
of their far-infrared retrievals. The page is a one-bit scan, so this is a raster reading.

**The rule** (SPEC_24 section 11a item F): a level's width is the full width at half maximum, in ln p, of the
functional derivative at the wavenumber that sets the level, taken here as the wavenumber whose derivative peaks
at that pressure.

1. The page is rendered at `DPI`; the frame is found from its inked rows and columns. Pressure is logarithmic
   through the left edge's ticks from 0.06 to 0.9 bar, wavenumber linear through the top edge's ticks at 100 to
   400 cm-1.
2. Down a column of the image, each run of ink is a contour crossed. Along a column through one maximum the
   contours are met in order, 0.1 upward to the maximum and back down. Where the outer contours leave through the
   frame's top, the upper side begins at a higher level: `OUTSIDE_TOP`, read by eye from the figure and coded, is
   how many do in each level's range of wavenumbers.
3. A column is used only if its count of crossings fits that pattern and its two neighbors `NEIGHBOR_PX` away have
   the same count, which leaves out the columns a contour's label or a tick interrupts. The maximum lies between
   the innermost pair, at their mean in ln p; its value is between that pair's level and the next, and the middle
   is taken. Of the columns in `SEARCH_CM`, the one whose maximum is nearest the level is the level's.
4. The half-maximum pressures are linear in ln p between the crossings on each side, and linear beyond the
   outermost crossing where the half maximum falls outside those the frame holds. The widths for the maximum at
   either end of its range are kept as the reading's range.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from casspian.tools.figures import calibrate, pdf, raster


PDF = "docs/Cassini Epoch/1-s2.0-S0019103507000899-main.pdf"
PAGE = 5
DPI = 600
#: Where panel (a) lies on the rendered page, generously: left, top, right, bottom, px.
BOX = (1300, 600, 3900, 1500)
PRESSURE_TICKS_BAR = (0.06, 0.07, 0.08, 0.09, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
WAVENUMBER_TICKS_CM = (100.0, 200.0, 300.0, 400.0)
#: How far inside the frame a tick is looked for, and how far from the frame a contour crossing must be, px.
TICK_DEPTH_PX = 8
EDGE_PX = 6
NEIGHBOR_PX = 3
CONTOUR_STEP = 0.1
#: Each level (mbar): the wavenumbers searched, and the contours that leave through the frame's top there.
LEVELS = {
    110.0: {"search_cm": (330.0, 370.0), "outside_top": 2},
    330.0: {"search_cm": (260.0, 300.0), "outside_top": 0},
}


@dataclass(frozen=True)
class Width:
    level_mbar: float
    wavenumber_cm: float
    column: int
    crossings_mbar: tuple      #: top down
    levels: tuple              #: the contour value of each crossing
    peak_mbar: float
    peak_range: tuple          #: the maximum's value lies between these
    half_mbar: tuple           #: (upper, lower) pressures at half maximum, the maximum at the middle of its range
    ln_p: float
    ln_p_range: tuple          #: the width for the maximum at either end of its range


@dataclass
class Reading:
    pressure: calibrate.Axis       #: bar, in image row
    wavenumber: calibrate.Axis     #: cm-1, in image column
    frame: tuple                   #: left, top, right, bottom, px (inner edges)
    widths: dict
    image: np.ndarray


def _centers(found):
    return [0.5 * (a + b - 1) for a, b in found]


def _width(ln_p, levels, peak_ln_p, peak):
    """The half-maximum pressures of the curve through the crossings and a maximum `peak` at `peak_ln_p`."""
    half = 0.5 * peak
    x = np.concatenate([ln_p[ln_p < peak_ln_p], [peak_ln_p], ln_p[ln_p > peak_ln_p]])
    y = np.concatenate([levels[ln_p < peak_ln_p], [peak], levels[ln_p > peak_ln_p]])
    k = int(np.argmax(y))
    out = []
    for side_x, side_y in ((x[:k + 1][::-1], y[:k + 1][::-1]), (x[k:], y[k:])):
        below = np.flatnonzero(side_y <= half)
        i = below[0] if below.size else side_y.size - 1      # the last pair, extended, where none is below
        slope = (side_x[i] - side_x[i - 1]) / (side_y[i] - side_y[i - 1])
        out.append(side_x[i - 1] + (half - side_y[i - 1]) * slope)
    return out[0], out[1]


def read(pdf_path=PDF) -> Reading:
    image = pdf.render(pdf_path, PAGE, DPI)
    ink = image < 128
    x0, y0, x1, y1 = BOX
    box = ink[y0:y1, x0:x1]
    rows = raster.runs(box.sum(axis=1) > 0.5 * box.shape[1], y0)
    cols = raster.runs(box.sum(axis=0) > 0.5 * box.shape[0], x0)
    if len(rows) != 2 or len(cols) != 2:
        raise ValueError(f"found {len(rows)} frame rows and {len(cols)} frame columns; the panel has 2 and 2")
    top, bottom, left, right = rows[0][1], rows[1][0], cols[0][1], cols[1][0]
    p_ticks = _centers(raster.runs(ink[top:bottom, left + TICK_DEPTH_PX], top))
    # Along the top edge a contour that leaves the frame is inked as a tick is; the ticks are the runs nearest
    # where the labels put them, taken from the frame's span of 10 to 500 cm-1 and checked by their residuals.
    w_runs = np.array(_centers(raster.runs(ink[top + EDGE_PX, left:right], left)))
    guess = left + (np.array(WAVENUMBER_TICKS_CM) - 10.0) / 490.0 * (right - left)
    w_ticks = [float(w_runs[np.argmin(np.abs(w_runs - g))]) for g in guess]
    if len(p_ticks) != len(PRESSURE_TICKS_BAR):
        raise ValueError(f"found {len(p_ticks)} pressure ticks; the panel has {len(PRESSURE_TICKS_BAR)}")
    pressure = calibrate.fit_axis(p_ticks, PRESSURE_TICKS_BAR, scale="log")
    wavenumber = calibrate.fit_axis(w_ticks, WAVENUMBER_TICKS_CM)

    def crossings(column):
        return np.array(_centers(raster.runs(ink[top + EDGE_PX:bottom - EDGE_PX, column], top + EDGE_PX)))

    widths = {}
    for level, spec in LEVELS.items():
        k = spec["outside_top"]
        best = None
        first, last = (int(round(float(wavenumber.position(v)))) for v in spec["search_cm"])
        for column in range(first, last + 1):
            rows_here = crossings(column)
            total = rows_here.size
            if (total + k) % 2 or total < 4:
                continue
            if any(crossings(column + d).size != total for d in (-NEIGHBOR_PX, NEIGHBOR_PX)):
                continue
            n = (total + k) // 2
            values = CONTOUR_STEP * np.concatenate([np.arange(k + 1, n + 1), np.arange(n, 0, -1)])
            ln_p = np.log(pressure.value(rows_here))
            peak_ln_p = 0.5 * (ln_p[n - k - 1] + ln_p[n - k])
            miss = abs(peak_ln_p - np.log(level / 1000.0))
            if best is None or miss < best[0]:
                best = (miss, column, ln_p, values, peak_ln_p, n)
        if best is None:
            raise ValueError(f"{level} mbar: no column between {spec['search_cm']} cm-1 fits the pattern")
        _, column, ln_p, values, peak_ln_p, n = best
        low, high = CONTOUR_STEP * n, CONTOUR_STEP * (n + 1)
        upper, lower = _width(ln_p, values, peak_ln_p, 0.5 * (low + high))
        ends = [np.subtract(*_width(ln_p, values, peak_ln_p, peak)[::-1]) for peak in (low + 1e-6, high)]
        widths[level] = Width(level, float(wavenumber.value(column)), column,
                              tuple(1000.0 * np.exp(ln_p)), tuple(values), 1000.0 * float(np.exp(peak_ln_p)),
                              (low, high), (1000.0 * float(np.exp(upper)), 1000.0 * float(np.exp(lower))),
                              float(lower - upper), (float(min(ends)), float(max(ends))))
    return Reading(pressure, wavenumber, (left, top, right, bottom), widths, image)


def overlay(reading: Reading, out):
    from casspian.tools.figures.overlay import image_axes

    left, top, right, bottom = reading.frame
    figure, axes = image_axes(reading.image, (left - 150, top - 60, right + 40, bottom + 120), scale=0.6)
    for width in reading.widths.values():
        rows = reading.pressure.position(np.array(width.crossings_mbar) / 1000.0)
        axes.plot(np.full(rows.size, width.column), rows, "+", ms=10, color="red")
        for row, value in zip(rows, width.levels):
            axes.annotate(f"{value:.1f}", (width.column + 8, row), color="red", fontsize=7)
        half = reading.pressure.position(np.array(width.half_mbar) / 1000.0)
        axes.plot([width.column] * 2, half, "_", ms=30, mew=2, color="blue")
        axes.plot(width.column, reading.pressure.position(width.peak_mbar / 1000.0), "o", ms=7, mfc="none",
                  mec="blue")
    figure.savefig(out, dpi=150)
