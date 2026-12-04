"""Curves and markers among a page's painted paths. SPEC_24 section 3, general tool 2.

Paths are selected by what the file says of them: how they are painted, their stroke or fill color, line width,
dash pattern, number of points, and where they lie. Coordinates are exact after calibration; the reading error
of a stroked curve is half its line width in data units.
"""

from __future__ import annotations

import numpy as np


def _close(a, b, tolerance):
    a, b = np.asarray(a, dtype="float64"), np.asarray(b, dtype="float64")
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tolerance))


def select(paths, operator=None, stroke=None, fill=None, width=None, dash=None, points=None, subpaths=None,
           box=None, tolerance=1e-3) -> list:
    """The paths that match every argument given. `operator` is one operator or several; `points` and
    `subpaths` a count or a `(low, high)` range; `box` is `(x0, y0, x1, y1)` and holds the whole path."""
    def counted(n, wanted):
        return n == wanted if np.isscalar(wanted) else wanted[0] <= n <= wanted[1]

    out = []
    for path in paths:
        if operator is not None and path.operator not in ((operator,) if isinstance(operator, str) else operator):
            continue
        if stroke is not None and not _close(path.stroke, stroke, tolerance):
            continue
        if fill is not None and not _close(path.fill, fill, tolerance):
            continue
        if width is not None and abs(path.width - width) > tolerance:
            continue
        if dash is not None and not _close(path.dash, dash, tolerance):
            continue
        if points is not None and not counted(len(path.points), points):
            continue
        if subpaths is not None and not counted(len(path.subpaths), subpaths):
            continue
        if box is not None:
            low, high = path.low, path.high
            if low[0] < box[0] or low[1] < box[1] or high[0] > box[2] or high[1] > box[3]:
                continue
        out.append(path)
    return out


def segments(paths, direction, tolerance=1e-2) -> list:
    """Of `paths`, the stroked ones that are a single straight segment along `direction` ("horizontal" or
    "vertical"), as `(position across, start along, end along, path)`."""
    k = 1 if direction == "horizontal" else 0
    out = []
    for path in paths:
        if not path.stroked or len(path.subpaths) != 1 or len(path.points) != 2:
            continue
        (a, b) = path.points
        if abs(a[k] - b[k]) <= tolerance and abs(a[1 - k] - b[1 - k]) > tolerance:
            out.append((0.5 * (a[k] + b[k]), min(a[1 - k], b[1 - k]), max(a[1 - k], b[1 - k]), path))
    return out


def ticks(paths, direction, edge, length=None, tolerance=0.05) -> np.ndarray:
    """The positions of the tick marks that start on the frame line at `edge`: segments along `direction` with
    one end on it, of `(low, high)` length if given. Sorted, duplicates within `tolerance` merged."""
    found = []
    for across, start, end, _ in segments(paths, direction):
        if min(abs(start - edge), abs(end - edge)) > tolerance:
            continue
        if length is not None and not length[0] <= end - start <= length[1]:
            continue
        found.append(across)
    found.sort()
    merged = []
    for value in found:
        if not merged or value - merged[-1] > tolerance:
            merged.append(value)
    return np.array(merged)


def polyline(path) -> np.ndarray:
    """A path's subpaths joined in order, as one (n, 2) array."""
    return np.vstack(path.subpaths)


def crossings(points, value, axis) -> np.ndarray:
    """Where the polyline `points` crosses coordinate `axis` (0 for x, 1 for y) equal to `value`: the other
    coordinate at each crossing, linear along the segment."""
    p = np.asarray(points, dtype="float64")
    a, b = p[:-1, axis] - value, p[1:, axis] - value
    hit = np.flatnonzero((a * b <= 0.0) & (a != b))
    t = a[hit] / (a[hit] - b[hit])
    other = p[hit, 1 - axis] + t * (p[hit + 1, 1 - axis] - p[hit, 1 - axis])
    keep = np.concatenate([[True], np.abs(np.diff(other)) > 0.0]) if other.size else np.zeros(0, dtype=bool)
    return other[keep]


def spacing(points, axis) -> float:
    """The median distance between a polyline's neighboring vertices along `axis`."""
    return float(np.median(np.abs(np.diff(np.asarray(points, dtype="float64")[:, axis]))))


def bridged(points, axis, multiple) -> list:
    """The stretches `(low, high)` along `axis` that a polyline crosses in one step longer than `multiple`
    times its own median spacing: straight segments drawn across where it has no points."""
    p = np.asarray(points, dtype="float64")[:, axis]
    limit = multiple * spacing(points, axis)
    return [(float(min(p[i], p[i + 1])), float(max(p[i], p[i + 1])))
            for i in np.flatnonzero(np.abs(np.diff(p)) > limit)]


def width_at_fraction(coordinate, value, fraction=0.5) -> tuple:
    """The two coordinates, either side of a sampled curve's maximum, where it first falls to `fraction` of
    that maximum, linear between samples. `coordinate` increasing. Returns `(low, high)`."""
    x = np.asarray(coordinate, dtype="float64")
    y = np.asarray(value, dtype="float64")
    peak = int(np.argmax(y))
    level = fraction * y[peak]
    below = np.flatnonzero(y[:peak] <= level)
    above = np.flatnonzero(y[peak:] <= level) + peak
    if below.size == 0 or above.size == 0:
        raise ValueError(f"the curve does not fall to {fraction} of its maximum on both sides")
    i, j = below[-1], above[0]
    low = x[i] + (level - y[i]) / (y[i + 1] - y[i]) * (x[i + 1] - x[i])
    high = x[j - 1] + (level - y[j - 1]) / (y[j] - y[j - 1]) * (x[j] - x[j - 1])
    return float(low), float(high)
