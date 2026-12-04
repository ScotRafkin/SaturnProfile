"""Tracing an image of a figure. SPEC_24 section 3, general tool 3; the tracer of SPEC_15 made general.

**Curves** are traced along a guide: a polyline of control points placed by hand on the image by the source's
ingest, resampled every `step` pixels, each point snapped across the guide's direction to the center of the ink
run it lies on, or of a run within `near` pixels if it lies on none. Where there is none, or the run is wider than
`merged_widths` line widths (two curves touching, a label), the guide's point stands.
**Bins:** the traced positions are reduced to the median in each bin of the independent coordinate; an empty bin
is filled linearly from its neighbors.
**Bars:** a horizontal error bar is measured on its own row from end cap to end cap.
**Markers** are the connected groups of pixels of one color, each with its center, size and how much of its
bounding box it fills, which tells a square from a diamond.
The tracing error, which each ingest states, is carried as observation error.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def runs(mask_1d, offset=0) -> list:
    """`(start, stop)` of each run of True, stop exclusive, shifted by `offset`."""
    edges = np.flatnonzero(np.diff(np.concatenate([[0], np.asarray(mask_1d).astype(np.int8), [0]])))
    return [(int(a) + offset, int(b) + offset) for a, b in zip(edges[::2], edges[1::2])]


def resample(guide, step):
    """Points every `step` px along the polyline `guide`, and the polyline's direction at each."""
    g = np.asarray(guide, dtype="float64")
    seg = np.diff(g, axis=0)
    length = np.hypot(seg[:, 0], seg[:, 1])
    s_nodes = np.concatenate([[0.0], np.cumsum(length)])
    s_out = np.arange(0.0, s_nodes[-1] + 1e-9, step)
    x = np.interp(s_out, s_nodes, g[:, 0])
    y = np.interp(s_out, s_nodes, g[:, 1])
    k = np.clip(np.searchsorted(s_nodes, s_out, side="right") - 1, 0, len(seg) - 1)
    angle = np.arctan2(seg[k, 1], seg[k, 0])
    return np.column_stack([x, y]), angle


def snap(ink, point, angle, reach, near, line_width, merged_widths):
    """`point` moved across `angle` to the center of its ink run, and whether it moved. `reach` is how far
    either side the image is searched, in px."""
    x, y = point
    nx, ny = -np.sin(angle), np.cos(angle)
    offsets = np.arange(-reach, reach + 1)
    xs = np.clip(np.round(x + offsets * nx).astype(int), 0, ink.shape[1] - 1)
    ys = np.clip(np.round(y + offsets * ny).astype(int), 0, ink.shape[0] - 1)
    on = ink[ys, xs]
    found = [(offsets[a], offsets[b - 1]) for a, b in runs(on)]
    candidates = [(lo, hi) for lo, hi in found if lo <= near and hi >= -near]
    if not candidates:
        return (x, y), False
    lo, hi = min(candidates, key=lambda r: 0.0 if r[0] <= 0 <= r[1] else min(abs(r[0]), abs(r[1])))
    if hi - lo + 1 > merged_widths * line_width:
        return (x, y), False
    shift = 0.5 * (lo + hi)
    return (x + shift * nx, y + shift * ny), True


def trace_guide(ink, guide, step, reach, near, line_width, merged_widths):
    """The traced path along a guide, image px, and which points the ink placed."""
    points, angles = resample(guide, step)
    out, snapped = [], []
    for point, angle in zip(points, angles):
        q, moved = snap(ink, point, angle, reach, near, line_width, merged_widths)
        out.append(q)
        snapped.append(moved)
    return np.array(out), np.array(snapped)


def binned(coordinate, value, width):
    """The median of `value` in each bin of `coordinate`, the bins centered on multiples of `width`. Returns
    the bin centers, the medians and which bins were empty and filled linearly from their neighbors."""
    coordinate = np.asarray(coordinate, dtype="float64")
    value = np.asarray(value, dtype="float64")
    lo, hi = np.ceil(coordinate.min() / width), np.floor(coordinate.max() / width)
    grid = np.arange(lo, hi + 1) * width
    index = np.round(coordinate / width).astype(int) - int(lo)
    ok = (index >= 0) & (index < grid.size)
    out = np.full(grid.size, np.nan)
    for i in np.unique(index[ok]):
        out[i] = np.median(value[ok][index[ok] == i])
    filled = ~np.isfinite(out)
    out[filled] = np.interp(grid[filled], grid[~filled], out[~filled])
    return grid, out, filled


def horizontal_bar(ink, point, left, right, rows, gap, shortest):
    """The horizontal bar through `point`, as `(row, start column, stop column)`, stop exclusive.

    A drawn bar is a thin line between two end caps, broken in places by a pixel or two, so on each row within
    `rows` of `point` the runs `gap` or less apart are joined, and the longest joined run through `point` is the
    bar. Refused if shorter than `shortest`."""
    x, y = map(int, point)
    best = None
    for row in range(y - rows, y + rows + 1):
        joined = []
        for a, b in runs(ink[row, left:right], left):
            if joined and a - joined[-1][1] <= gap:
                joined[-1] = (joined[-1][0], b)
            else:
                joined.append((a, b))
        for a, b in joined:
            if a <= x < b and (best is None or b - a > best[2] - best[1]):
                best = (row, a, b)
    if best is None or best[2] - best[1] < shortest:
        raise ValueError(f"no horizontal bar through {point}")
    return best


def color_mask(rgb, color, tolerance) -> np.ndarray:
    """The pixels of an RGB image within `tolerance` of `color` in every channel."""
    return np.all(np.abs(np.asarray(rgb, dtype="int32") - np.asarray(color, dtype="int32")) <= tolerance, axis=2)


@dataclass(frozen=True)
class Marker:
    x: float            #: the center of its bounding box, px
    y: float
    width: int
    height: int
    area: int           #: pixels
    fill: float         #: area over bounding box: near 1 for a square, 0.5 for a diamond, 0.79 for a disc


def markers(mask) -> list:
    """The connected groups of True pixels (edges touching), left to right."""
    from scipy import ndimage

    labels, count = ndimage.label(mask)
    out = []
    for index, box in enumerate(ndimage.find_objects(labels), start=1):
        rows, cols = box
        area = int(np.count_nonzero(labels[box] == index))
        height, width = rows.stop - rows.start, cols.stop - cols.start
        out.append(Marker(0.5 * (cols.start + cols.stop - 1), 0.5 * (rows.start + rows.stop - 1), width, height,
                          area, area / (width * height)))
    return sorted(out, key=lambda m: m.x)


def without_thin(mask, size) -> np.ndarray:
    """What is left of a mask when everything thinner than `size` pixels is removed (a morphological opening):
    the markers without the lines and curves drawn in their color."""
    from scipy import ndimage

    return ndimage.binary_opening(mask, structure=np.ones((size, size), dtype=bool))
