"""An axis of a figure from its tick marks. SPEC_24 section 3, general tool 1.

A least-squares line of the value, or of its base-10 logarithm, in position along the axis. The position is in
whatever units the figure is read in (page units for drawing commands, pixels for an image). Every tick's
residual is kept, in figure units and in data units.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Axis:
    scale: str                    #: "linear" or "log"
    slope: float                  #: of the value (linear) or its log10 (log) in position
    intercept: float
    positions: np.ndarray         #: the ticks used
    values: np.ndarray
    residual_figure: np.ndarray   #: each tick's departure from the line, in position units
    residual_data: np.ndarray     #: the same in data units (linear) or in dex (log)

    def value(self, position):
        y = self.slope * np.asarray(position, dtype="float64") + self.intercept
        return 10.0 ** y if self.scale == "log" else y

    def position(self, value):
        y = np.asarray(value, dtype="float64")
        return ((np.log10(y) if self.scale == "log" else y) - self.intercept) / self.slope

    def span(self, length):
        """A length along the axis in data units (linear) or dex (log)."""
        return abs(self.slope) * np.asarray(length, dtype="float64")


def fit_axis(positions, values, scale="linear") -> Axis:
    """The axis through ticks at `positions` labeled `values`. At least two ticks; with two the residuals are zero
    and say nothing."""
    if scale not in ("linear", "log"):
        raise ValueError(f"scale {scale!r} is neither 'linear' nor 'log'")
    x = np.asarray(positions, dtype="float64")
    v = np.asarray(values, dtype="float64")
    if x.size != v.size or x.size < 2:
        raise ValueError(f"{x.size} tick positions for {v.size} tick values; at least two of each are needed")
    y = np.log10(v) if scale == "log" else v
    slope, intercept = np.polyfit(x, y, 1)
    residual = slope * x + intercept - y
    return Axis(scale, float(slope), float(intercept), x, v, residual / slope, residual)


def report(name, axis: Axis, unit) -> list:
    """Lines for an acceptance log: every tick with its residuals."""
    data_unit = "dex" if axis.scale == "log" else unit
    lines = [f"{name}: {axis.scale}, {axis.positions.size} ticks, largest residual "
             f"{np.max(np.abs(axis.residual_figure)):.4f} figure units, "
             f"{np.max(np.abs(axis.residual_data)):.5f} {data_unit}"]
    for x, v, rf, rd in zip(axis.positions, axis.values, axis.residual_figure, axis.residual_data):
        lines.append(f"    tick {v:g} {unit} at {x:.3f}: {rf:+.4f} figure units, {rd:+.5f} {data_unit}")
    return lines
