"""Contour lines read along an isobar. SPEC_24 section 3, general tool 4.

Where each contour crosses the isobar, a point at that latitude with the contour's value. Between contours
nothing is read.
"""

from __future__ import annotations

import numpy as np

from casspian.tools.figures.vector import crossings


def on_isobar(contours, pressure_position, pressure_axis=1) -> list:
    """`contours` is a list of `(value, points)`; `pressure_position` the isobar's position on the figure's
    pressure axis (coordinate `pressure_axis` of the points). Returns `(position along the other axis, value)`
    for every crossing, sorted by position."""
    out = []
    for value, points in contours:
        out += [(float(x), float(value)) for x in crossings(points, pressure_position, pressure_axis)]
    return sorted(out)
