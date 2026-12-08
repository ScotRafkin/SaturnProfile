"""A local polynomial fit of values in latitude, its slope and the slope's error. General: no source is named.

`fit` is SPEC_10's local fit with SPEC_13's smooth window, moved here from the IRIS ingest (SPEC_24 section 11a,
moves) with nothing changed. `derivative_of_value` is the derivative of the fitted value on its grid.

**The slope's error.** Where the data carry no stated error it is that of a linear smoother with independent errors
of one variance, estimated from the scatter of the residuals, as SPEC_10 made it. Where each datum's stated error is
given (`uncertainty`), it is those errors carried through the same fit, `Cov = A^-1 (X^T W S W X) A^-1` with
`S = diag(sigma_i^2)` and the fit's own weights; the scatter is not used (SPEC_24 section 11a item E).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: `fit`'s windows: SPEC_10's adaptive width (the default), or that width made smooth in latitude
#: (SPEC_13 v0.5 section 2a item 1).
WINDOWS = ("adaptive", "smooth")
#: The smooth window: the half-width (deg) of its running maximum and of its Hann kernel, and the
#: step (deg) of the fine latitude grid on which the adaptive width is taken.
SMOOTH_HALFWIDTH_DEG = 4.0
SMOOTH_STEP_DEG = 0.05


@dataclass
class Fit:
    """`fit`'s result on its latitude grid. NaN outside the data's own latitude range."""

    latitude_deg: np.ndarray
    value_K: np.ndarray
    gradient_K_per_deg: np.ndarray      #: dT/dphi, planetographic, per degree
    gradient_error_K_per_deg: np.ndarray
    fwhm_deg: np.ndarray                #: the window used: 4 deg, or wider where widened


def _sigma(fwhm_deg):
    return fwhm_deg / np.sqrt(8.0 * np.log(2.0))


def _effective_points(distance, fwhm_deg) -> float:
    weight = np.exp(-0.5 * (distance / _sigma(fwhm_deg)) ** 2)
    return float(weight.sum() ** 2 / (weight ** 2).sum())


def _adaptive_width(x, fwhm_deg, min_points) -> float:
    """SPEC_10's width at one latitude: `fwhm_deg`, or the smallest wider one reaching `min_points`
    effective points, `x` being the data's distances from that latitude."""
    from scipy.optimize import brentq

    if _effective_points(x, fwhm_deg) >= min_points:
        return fwhm_deg
    high = 2.0 * fwhm_deg
    while _effective_points(x, high) < min_points:
        high *= 2.0
    return brentq(lambda f: _effective_points(x, f) - min_points, fwhm_deg, high, xtol=1e-9)


def smooth_width(latitude, fwhm_deg, min_points, halfwidth_deg=SMOOTH_HALFWIDTH_DEG,
                 step_deg=SMOOTH_STEP_DEG):
    """The smooth window's width as a function of latitude, over the data's span.

    The adaptive width `w_a` is taken on a fine grid of `step_deg`; its running maximum over
    +/- `halfwidth_deg` is then averaged with a Hann kernel of the same half-width,
    `cos^2(pi d / (2 H))`, renormalized where the span cuts it. Every latitude within `H` of `phi0`
    has a running maximum at least `w_a(phi0)`, and the kernel's support is exactly that interval,
    so the smooth width is never narrower than the adaptive one. The Hann kernel and its slope
    vanish at its ends, so the width has a continuous derivative. Returns the fine grid and the
    width on it."""
    latitude = np.asarray(latitude, dtype="float64")
    fine = np.arange(latitude.min(), latitude.max() + 0.5 * step_deg, step_deg)
    fine[-1] = min(fine[-1], latitude.max())
    adaptive = np.array([_adaptive_width(latitude - phi, fwhm_deg, min_points) for phi in fine])
    reach = int(round(halfwidth_deg / step_deg))
    padded = np.pad(adaptive, reach, constant_values=-np.inf)
    windows = np.lib.stride_tricks.sliding_window_view(padded, 2 * reach + 1)
    running = windows.max(axis=1)
    offsets = np.arange(-reach, reach + 1) * step_deg
    kernel = np.cos(np.pi * offsets / (2.0 * halfwidth_deg)) ** 2
    inside = np.isfinite(np.pad(running, reach, constant_values=-np.inf))
    values = np.pad(running, reach, constant_values=0.0)
    taps = np.lib.stride_tricks.sliding_window_view(values, 2 * reach + 1)
    weights = np.lib.stride_tricks.sliding_window_view(inside, 2 * reach + 1) * kernel
    smooth = (taps * weights).sum(axis=1) / weights.sum(axis=1)
    return fine, np.maximum(smooth, adaptive)


def fit(latitude, temperature, degree=1, min_points=3, *, grid, fwhm_deg=4.0,
        window="adaptive", uncertainty=None) -> Fit:
    """A local polynomial fit of `temperature` in latitude, its value, slope and slope's error.

    SPEC_10 Step 1. The defaults, local linear with at least 3 effective points, are the author's
    choice from the comparison of the three candidates (REVIEW_10_step1). At each latitude `phi0` of `grid` a polynomial of `degree` (1, local linear,
    or 2, local quadratic) in `x = phi - phi0` (planetographic degrees) is fitted by weighted least
    squares with Gaussian weights of full width at half maximum `fwhm_deg`. Where the effective
    number of points `(sum w)^2 / sum w^2` is below `min_points`, the width is widened to the
    smallest value that reaches it, solved continuously so that the fit stays continuous in
    latitude. The value is the polynomial's constant term and the gradient its linear term.

    The gradient's standard error is that of a linear smoother with independent errors of one
    variance: `Cov = s^2 A^-1 (X^T W^2 X) A^-1`, `A = X^T W X`, with `s^2` the weighted mean square
    residual `sum w r^2 / sum w` scaled by `n_eff / (n_eff - (degree + 1))`.

    The fit is defined from the southernmost to the northernmost point; elsewhere on `grid` it is
    NaN (SPEC_10 section 1: beyond the data is SPEC_11's).

    `window = "smooth"` (SPEC_13 v0.5 section 2a item 1) replaces the adaptive width by
    `smooth_width`, a smooth function of latitude never narrower than it, so that the fitted
    value bends smoothly where the data thin and its derivative carries no spike from an abrupt
    widening. The fit itself is unchanged.

    `uncertainty`, each datum's stated standard error, replaces the scatter in the slope's error (the module's
    note); the fitted value and slope are the same.
    """
    if window not in WINDOWS:
        raise ValueError(f"window = {window!r}; the windows are {list(WINDOWS)}")
    latitude = np.asarray(latitude, dtype="float64")
    temperature = np.asarray(temperature, dtype="float64")
    grid = np.asarray(grid, dtype="float64")
    parameters = degree + 1
    if uncertainty is not None:
        uncertainty = np.asarray(uncertainty, dtype="float64")
        if uncertainty.shape != latitude.shape or not np.all(np.isfinite(uncertainty) & (uncertainty > 0.0)):
            raise ValueError("a stated uncertainty is one positive number for every datum")
    if min_points <= parameters:
        raise ValueError(f"min_points = {min_points} leaves no residual degree of freedom for a "
                         f"polynomial of degree {degree}")
    shape = grid.shape
    value, gradient, error, width = (np.full(shape, np.nan) for _ in range(4))
    inside = (grid >= latitude.min()) & (grid <= latitude.max())
    if window == "smooth":
        fine, fine_width = smooth_width(latitude, fwhm_deg, min_points)
    for i in np.flatnonzero(inside):
        x = latitude - grid[i]
        if window == "smooth":
            used = float(np.interp(grid[i], fine, fine_width))
        else:
            used = _adaptive_width(x, fwhm_deg, min_points)
        w = np.exp(-0.5 * (x / _sigma(used)) ** 2)
        design = np.vander(x, parameters, increasing=True)
        a = design.T @ (w[:, None] * design)
        a_inv = np.linalg.inv(a)
        beta = a_inv @ (design.T @ (w * temperature))
        residual = temperature - design @ beta
        n_eff = w.sum() ** 2 / (w ** 2).sum()
        s2 = (w @ residual ** 2) / w.sum() * n_eff / (n_eff - parameters)
        if uncertainty is None:
            covariance = s2 * a_inv @ (design.T @ ((w ** 2)[:, None] * design)) @ a_inv
        else:
            covariance = a_inv @ (design.T @ (((w * uncertainty) ** 2)[:, None] * design)) @ a_inv
        value[i], gradient[i] = beta[0], beta[1]
        error[i], width[i] = np.sqrt(covariance[1, 1]), used
    return Fit(latitude_deg=grid, value_K=value, gradient_K_per_deg=gradient,
               gradient_error_K_per_deg=error, fwhm_deg=width)


def derivative_of_value(value_K, latitude_g_deg) -> np.ndarray:
    """`dT/dphi_g` (K per degree) of a fit's values on its grid, NaN where the value is NaN.

    The fit is defined on one contiguous span of the grid (between the data's ends); the
    derivative is central inside it and one-sided at its two ends."""
    value_K = np.asarray(value_K, dtype="float64")
    latitude_g_deg = np.asarray(latitude_g_deg, dtype="float64")
    out = np.full(value_K.shape, np.nan)
    inside = np.flatnonzero(np.isfinite(value_K))
    if inside.size < 2:
        return out
    if inside[-1] - inside[0] + 1 != inside.size:
        raise ValueError("the fit's values are not one contiguous span of the grid")
    out[inside] = np.gradient(value_K[inside], latitude_g_deg[inside])
    return out
