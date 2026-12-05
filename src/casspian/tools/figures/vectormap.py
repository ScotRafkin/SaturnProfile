"""A map drawn as filled vector cells, read along a line. SPEC_24 section 3, general tool 2; section 11f.

A shaded map in a vector figure is a stack of filled paths, later ones painted over earlier ones. Its value at
a point is the fill of the last path that covers the point. Reading the fills, and not a rendering of the page,
leaves the figure's strokes (frame, ticks, curves) and its text out of the signal by construction, and has no
pixel: the signal along a line is exact, constant between the places where the line crosses a cell's edge.

`along` gives that signal on one line of constant page x or y. The caller chooses which filled paths are the
map's cells and turns a fill into a number.
"""

from __future__ import annotations

import numpy as np


def _spans(path, at, axis):
    """The intervals of the other coordinate where the line `axis = at` is inside the filled `path`."""
    hits, turns = [], []
    for subpath in path.subpaths:
        a = np.asarray(subpath, dtype="float64")
        b = np.roll(a, -1, axis=0)          # a fill closes each subpath
        low, high = np.minimum(a[:, axis], b[:, axis]), np.maximum(a[:, axis], b[:, axis])
        cut = (low <= at) & (at < high)
        t = (at - a[cut, axis]) / (b[cut, axis] - a[cut, axis])
        hits.append(a[cut, 1 - axis] + t * (b[cut, 1 - axis] - a[cut, 1 - axis]))
        turns.append(np.where(b[cut, axis] > a[cut, axis], 1, -1))
    hits, turns = np.concatenate(hits), np.concatenate(turns)
    order = np.argsort(hits, kind="stable")
    hits, turns = hits[order], turns[order]
    winding = np.cumsum(turns)
    inside = (winding % 2 != 0) if path.operator.endswith("*") else (winding != 0)
    return [(hits[i], hits[i + 1]) for i in np.flatnonzero(inside[:-1]) if hits[i + 1] > hits[i]]


def along(paths, at, axis=1) -> tuple:
    """The fills on top along the line where page coordinate `axis` (1 is y) equals `at`, among the filled
    `paths` in their drawing order: `(edges, fills)`, `edges` increasing in the other coordinate with one more
    entry than `fills`, neighbors of one fill merged, and `None` where nothing is painted."""
    spans = []
    for path in sorted((p for p in paths if p.filled), key=lambda p: p.order):
        if path.low[axis] <= at <= path.high[axis]:
            spans += [(lo, hi, path.fill) for lo, hi in _spans(path, at, axis)]
    if not spans:
        return np.empty(0), []
    edges = np.unique(np.array([v for lo, hi, _ in spans for v in (lo, hi)]))
    top = np.full(edges.size - 1, -1)
    for index, (lo, hi, _) in enumerate(spans):
        top[np.searchsorted(edges, lo):np.searchsorted(edges, hi)] = index
    kept_edges, fills = [edges[0]], []
    for k, index in enumerate(top):
        fill = None if index < 0 else spans[index][2]
        if fills and fills[-1] == fill:
            kept_edges[-1] = edges[k + 1]
        else:
            fills.append(fill)
            kept_edges.append(edges[k + 1])
    return np.array(kept_edges), fills
