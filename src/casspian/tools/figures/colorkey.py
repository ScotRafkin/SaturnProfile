"""Markers assigned to the entries of a figure's color key. SPEC_24 section 3, general tool 5.

A marker belongs to an entry if its color matches exactly one entry within a tolerance. A marker that matches
none, or more than one, is dropped; the caller reports the count.
"""

from __future__ import annotations

import numpy as np


def assign(colors, key, tolerance) -> np.ndarray:
    """For each of `colors` (n, k), the index of the one entry of `key` (m, k) within `tolerance` in every
    component, or -1."""
    colors = np.atleast_2d(np.asarray(colors, dtype="float64"))
    key = np.atleast_2d(np.asarray(key, dtype="float64"))
    match = np.all(np.abs(colors[:, None, :] - key[None, :, :]) <= tolerance, axis=2)
    return np.where(match.sum(axis=1) == 1, match.argmax(axis=1), -1)


def cells(paths, axis=0) -> list:
    """A key drawn as filled cells side by side along `axis`: neighboring paths of one fill color merged, as
    `(fill, low, high)` in order along the axis."""
    out = []
    for path in sorted(paths, key=lambda p: p.low[axis]):
        if out and out[-1][0] == path.fill:
            out[-1][2] = max(out[-1][2], float(path.high[axis]))
        else:
            out.append([path.fill, float(path.low[axis]), float(path.high[axis])])
    return [tuple(entry) for entry in out]
