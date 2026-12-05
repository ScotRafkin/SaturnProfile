"""The width at half depth of a trough in a one-dimensional signal. SPEC_24 section 11f item 3.

A general tool: any source whose error is read from the width of a dip in a signal sampled along one coordinate
calls `half_depth_width`. It names no source, row or coordinate value.

**The rule.**
1. The trough is the one through `at`: from the sample nearest `at` the signal is followed downhill to its
   minimum. A run of equal samples is one place, so a flat stretch neither stops the descent nor counts as a
   maximum; the minimum is the middle of its run.
2. The depth is `background` less the signal at the minimum; half depth is the level midway.
3. On each side the walk goes out from the minimum and stops at half depth (the crossing, linear between the two
   samples about it) or at the first local maximum of the signal, whichever comes first. Running off the end of
   the signal counts as stopping before half depth.
4. Both sides at half depth: the width is the distance between the two crossings. One side stopped before half
   depth: twice the other side's half-width, the distance from the minimum to its crossing. Both: no width.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class Width:
    width: float           #: the full width at half depth
    minimum: float         #: the coordinate of the trough's minimum
    low: float             #: the edges the width is drawn between; a mirrored edge on a side that stopped early
    high: float
    depth: float           #: `background` less the signal at the minimum
    sides: int             #: how many sides reached half depth, 2 or 1


def _runs(signal):
    """`(start, stop)` of each run of equal samples, stop exclusive, in order."""
    cuts = np.flatnonzero(np.diff(signal) != 0.0) + 1
    return list(zip(np.concatenate([[0], cuts]), np.concatenate([cuts, [signal.size]])))


def half_depth_width(x, signal, at, background) -> Width | None:
    """The width at half depth of the trough of `signal` through `at`, by the module's rule; `x` increasing.
    `None` where the signal is not finite, the trough is not below `background`, or neither side reaches half
    depth."""
    x, signal = np.asarray(x, dtype="float64"), np.asarray(signal, dtype="float64")
    if signal.size < 2 or not np.all(np.isfinite(signal)):
        return None
    runs = _runs(signal)
    value = np.array([signal[a] for a, _ in runs])
    k = next(i for i, (a, b) in enumerate(runs) if a <= int(np.argmin(np.abs(x - at))) < b)
    while True:
        lower = [j for j in (k - 1, k + 1) if 0 <= j < value.size and value[j] < value[k]]
        if not lower:
            break
        k = min(lower, key=lambda j: value[j])
    a, b = runs[k]
    minimum = 0.5 * (x[a] + x[b - 1])
    depth = float(background) - value[k]
    if depth <= 0.0:
        return None
    level = float(background) - 0.5 * depth
    half = {}
    for direction in (-1, 1):
        j = k
        while 0 <= j + direction < value.size and value[j + direction] > value[j]:
            if value[j + direction] >= level:
                inner = runs[j][0] if direction < 0 else runs[j][1] - 1
                outer = inner + direction
                crossing = x[inner] + (level - signal[inner]) / (signal[outer] - signal[inner]) * (x[outer] - x[inner])
                half[direction] = abs(float(crossing) - minimum)
                break
            j += direction
    if not half:
        return None
    left, right = half.get(-1, half.get(1)), half.get(1, half.get(-1))
    return Width(left + right, float(minimum), float(minimum - left), float(minimum + right), float(depth), len(half))
