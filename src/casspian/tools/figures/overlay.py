"""A figure with what was read drawn over it, for the author's eye. SPEC_24 Step 1 acceptance 6."""

from __future__ import annotations

import numpy as np

from casspian.tools.figures import pdf as figure_pdf


def page_axes(pdf, page, box, dpi=400, scale=1.0):
    """Matplotlib axes showing the part `box` = `(x0, y0, x1, y1)` of a page, in page units, so that anything
    read from the drawing commands plots at its own coordinates."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    image = figure_pdf.render(pdf, page, dpi, device="png16m")
    height = image.shape[0] * 72.0 / dpi
    width = image.shape[1] * 72.0 / dpi
    x0, y0, x1, y1 = box
    figure, axes = plt.subplots(figsize=(scale * (x1 - x0) / 36.0, scale * (y1 - y0) / 36.0))
    axes.imshow(image, extent=(0.0, width, 0.0, height), interpolation="nearest")
    axes.set_xlim(x0, x1)
    axes.set_ylim(y0, y1)
    axes.set_axis_off()
    figure.subplots_adjust(0, 0, 1, 1)
    return figure, axes


def image_axes(image, box=None, scale=1.0):
    """The same for an image read in its own pixels; `box` = `(left, top, right, bottom)`."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    image = np.asarray(image)
    left, top, right, bottom = box or (0, 0, image.shape[1], image.shape[0])
    figure, axes = plt.subplots(figsize=(scale * (right - left) / 100.0, scale * (bottom - top) / 100.0))
    axes.imshow(image, interpolation="nearest")
    axes.set_xlim(left, right)
    axes.set_ylim(bottom, top)
    axes.set_axis_off()
    figure.subplots_adjust(0, 0, 1, 1)
    return figure, axes
