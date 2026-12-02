"""SPEC_23 Step 0, items 2 to 5: the cloud winds as rows, the reference wind's basis, the gaps under the two-scale
prior, and the change of level, sized from files. No code of the package is changed and no fit is run.

Run from the repository root: `python tests/step23_0/sizing.py`. Reads the source's kind W file (the base run's
`_wind_source.nc`), the table it was built from, `voyager_fit_3`'s wind, and the Smith points and the Ingersoll and
Pollard curve, which are drawn for comparison and enter nothing. Writes `reports/step23_0/sizing.log`,
`sizing.json` and the figures `reports/figures/step23_0_reference_wind.png` and `step23_0_level_change.png`.

Latitudes are planetocentric in every calculation; the figures and tables give planetographic with planetocentric
in parentheses.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from scipy.interpolate import CubicSpline

from casspian.tools.wind.estimation.prior import correlation
from casspian.tools.wind.estimation.state import _clamped, _design

HERE = Path("reports/step23_0")
FIGURES = Path("reports/figures")
SOURCE = Path("forward/lindal_iris_v_sl_ii_110/inputs/lindal_iris_v_sl_ii_110_wind_source.nc")
TABLE = Path("data_static/winds/vasavada_saturn_winds.txt")
SMITH = Path("data_static/winds/smith1982_fig4_points.csv")
INGERSOLL = Path("data_static/winds/ingersoll_pollard1982_fig5_curve.csv")
FIT_WIND = Path("fits/voyager_fit_3/voyager_fit_3_wind.nc")

# SPEC_23 section 2, the first values.
RANGE_Pa = (5.0e4, 1.0e5)
BROAD_MS, BROAD_DEG = 200.0, 30.0
JET_MS, JET_DEG = 60.0, 3.0
FORM = "matern52"
STEP_DEG = 1.5

OUT, summary = [], {}


def say(text=""):
    print(text, flush=True)
    OUT.append(text)


class LatitudeBasis:
    """The reference wind's basis as SPEC_23 section 1 item 4 states it: cubic B-splines in planetocentric latitude,
    clamped, the two polar functions left out so that the wind is zero at the poles (as `state.Basis` does)."""

    def __init__(self, step_deg):
        self.t = _clamped(np.linspace(-90.0, 90.0, int(round(180.0 / step_deg)) + 1))

    def matrix(self, latitude_deg):
        return _design(self.t, latitude_deg)[:, 1:-1]


def prior_on(basis, parts, fine_step=0.25, ridge=1e-8):
    """The covariance of the coefficients for a wind whose covariance is the sum of `parts` (amplitude, length in
    degrees), conditioned on zero at both poles, carried onto the basis by its least-squares projection from a
    fine grid, as `prior.temperature_prior` carries the shear's."""
    lat = np.arange(-90.0 + fine_step / 2, 90.0, fine_step)
    points = np.concatenate([lat, [-90.0, 90.0]])
    K = sum(a ** 2 * correlation(points[:, None] - points[None, :], length, FORM) for a, length in parts)
    n = lat.size
    K_c = K[:n, :n] - K[:n, n:] @ np.linalg.solve(K[n:, n:], K[n:, :n])
    A = basis.matrix(lat)
    P = np.linalg.solve(A.T @ A + ridge * np.eye(A.shape[1]), A.T)
    B = P @ K_c @ P.T
    return 0.5 * (B + B.T)


def posterior(basis, B, lat, y, R, at):
    """Mean and sd of the wind at `at` from rows at `lat`: a linear calculation."""
    A = basis.matrix(lat)
    S = A @ B @ A.T + R
    gain = np.linalg.solve(S, A @ B).T
    c = gain @ y
    cov = B - gain @ A @ B
    E = basis.matrix(at)
    return E @ c, np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", E, cov, E), 0.0)), c, cov


def function_space(parts, lat, y, R, at):
    """The same posterior with no basis: the covariance between the points themselves."""
    def k(a, b):
        ends = np.array([-90.0, 90.0])
        full = lambda p, q: sum(s ** 2 * correlation(p[:, None] - q[None, :], length, FORM) for s, length in parts)
        return full(a, b) - full(a, ends) @ np.linalg.solve(full(ends, ends), full(ends, b))
    S = k(lat, lat) + R
    w = np.linalg.solve(S, k(lat, at)).T
    return w @ y, np.sqrt(np.maximum(np.diag(k(at, at) - w @ k(lat, at)), 0.0))


def runs(mask):
    """The runs of True in `mask` as (first, last) index pairs."""
    edges = np.flatnonzero(np.diff(np.concatenate([[0], mask.astype(int), [0]])))
    return list(zip(edges[::2], edges[1::2] - 1))


def main() -> int:
    HERE.mkdir(parents=True, exist_ok=True)
    # ------------------------------------------------------------------ item 2: the data as rows
    with xr.open_dataset(SOURCE) as src:
        lat_c = np.asarray(src["latitude_planetocentric_deg"].values, dtype="float64")
        lat_g = np.asarray(src["latitude_planetographic_deg"].values, dtype="float64")
        p_src = np.asarray(src["pressure_Pa"].values, dtype="float64")
        level = float(src.attrs["observation_level_Pa"])
        k = int(np.argmin(np.abs(np.log(p_src / level))))
        flag = np.asarray(src["value_provenance"].values)[:, k]
        meanings = str(src["value_provenance"].attrs["flag_meanings"]).split()
        u_src = np.asarray(src["u_total_ms"].values, dtype="float64")[:, k]
        s_src = np.asarray(src["u_total_uncertainty_ms"].values, dtype="float64")[:, k]
        elsewhere = np.unique(np.delete(np.asarray(src["value_provenance"].values), k, axis=1))
    graphic = lambda c: np.interp(c, lat_c, lat_g)
    centric = lambda g: np.interp(g, lat_g, lat_c)
    both = lambda c: f"{graphic(c):+.1f} ({c:+.1f})"
    observed = flag == meanings.index("observed")
    rows = [line.split() for line in TABLE.read_text(encoding="utf-8").splitlines()[2:] if "!" not in line and line.strip()]
    table = np.array([[float(v) for v in row[:4]] for row in rows])
    say("SPEC_23 Step 0, items 2 to 5")
    say()
    say("Item 2. The data as rows")
    say(f"  the kind W file: {SOURCE.as_posix()}; its level column {p_src[k]:.6g} Pa (attribute observation_level_Pa); "
        f"flags there: " + ", ".join(f"{meanings[v]} {int((flag == v).sum())}" for v in np.unique(flag))
        + f"; at every other pressure: {', '.join(meanings[v] for v in elsewhere)}")
    say(f"  the table: {table.shape[0]} rows, planetographic {table[:, 1].min():+.1f} to {table[:, 1].max():+.1f}; the file's "
        f"grid is 0.5 deg planetocentric, so its {int(observed.sum())} observed values are the table's rows carried to the "
        "grid by the tool's interpolant inside each run of rows")
    order = np.argsort(table[:, 0])
    tc, tu, ts = table[order, 0], table[order, 2], table[order, 3]
    lo = np.clip(np.searchsorted(tc, lat_c[observed]) - 1, 0, tc.size - 2)
    bracket = tc[lo + 1] - tc[lo]
    nearest = np.abs(lat_c[observed][:, None] - tc[None, :]).min(axis=1)
    inside = (lat_c[observed] >= tc[0] - 1e-9) & (lat_c[observed] <= tc[-1] + 1e-9)
    say(f"  no bridged value among them: every observed value lies between two table rows no more than "
        f"{bracket.max():.2f} deg planetocentric apart (the table's own step is {np.median(np.diff(tc)):.2f}, largest inside "
        f"a run {np.diff(tc)[np.diff(tc) < 1.0].max():.2f}); nearest row at most {nearest.max():.2f} deg away; "
        f"{int(inside.sum())} of {int(observed.sum())} inside the table's range; the widest pair is at "
        f"{both(lat_c[observed][np.argmax(bracket)])}")
    used = np.array([np.any(np.abs(lat_c[observed] - c) <= 0.6) for c in tc])
    say(f"  table rows with no observed value within 0.6 deg: {int((~used).sum())}"
        + ("" if used.all() else " (" + ", ".join(both(c) for c in tc[~used]) + "), a row alone between two gaps"))
    near = np.array([np.argmin(np.abs(tc - c)) for c in lat_c[observed]])
    say(f"  observed value minus the nearest table row: largest |difference| {np.max(np.abs(u_src[observed] - tu[near])):.1f} m/s, "
        f"RMS {np.sqrt(np.mean((u_src[observed] - tu[near]) ** 2)):.1f} m/s (the interpolation between rows half a step apart)")
    say(f"  errors of the observed values: median {np.median(s_src[observed]):.1f} m/s, 10th to 90th percentile "
        f"{np.percentile(s_src[observed], 10):.1f} to {np.percentile(s_src[observed], 90):.1f}, smallest "
        f"{s_src[observed].min():.1f}, largest {s_src[observed].max():.1f}; every one finite: {bool(np.all(np.isfinite(s_src[observed])))}")
    say("  where there are no rows (planetographic, planetocentric in parentheses):")
    gaps = []
    for first, last in runs(~observed):
        kind = sorted({meanings[v] for v in flag[first:last + 1]})
        gaps.append({"from_c": float(lat_c[first]), "to_c": float(lat_c[last]), "nodes": int(last - first + 1), "flag": kind})
        say(f"    {both(lat_c[first])} to {both(lat_c[last])}: {last - first + 1} node(s), flagged {', '.join(kind)}")
    summary["rows"] = {"observed": int(observed.sum()), "table_rows": int(table.shape[0]), "gaps": gaps,
                       "median_error_ms": float(np.median(s_src[observed]))}
    lat_o, y_o, s_o = lat_c[observed], u_src[observed], s_src[observed]

    # ------------------------------------------------------------------ item 1's one number
    say()
    say("Item 1's number: the bins independent with u_rms, against the paper's own estimate of a bin mean's error")
    n_points, rejected = 2074, 16
    per_bin = (n_points - rejected) / table.shape[0]
    covered = 0.5 * table.shape[0]
    say(f"  {n_points} measurements less {rejected} rejected over {table.shape[0]} bins: {per_bin:.1f} per 0.5 deg bin on "
        f"average, {(n_points - rejected) / covered:.1f} per degree over the {covered:.0f} deg the table covers")
    say(f"  the loess window, 0.3 to 2.5 percent of the points: {0.003 * n_points:.0f} to {0.025 * n_points:.0f} points, which "
        f"at the mean density is {0.003 * n_points / ((n_points - rejected) / covered):.1f} to "
        f"{0.025 * n_points / ((n_points - rejected) / covered):.1f} deg full width")
    paper_box = float(np.hypot(3.0, 3.0))
    ours_box = float(np.median(s_o) / np.sqrt(2.0))
    say(f"  the paper's estimate for the mean of a 1 deg box: 3 m/s statistical (N = 20) and 3 m/s navigation (10 frames), "
        f"{paper_box:.1f} m/s together; two independent 0.5 deg bins at the median u_rms give {ours_box:.1f} m/s: "
        f"{ours_box / paper_box:.1f} times the paper's")
    summary["fairness"] = {"paper_1deg_box_ms": paper_box, "ours_1deg_box_ms": ours_box, "ratio": ours_box / paper_box,
                           "points_per_bin": per_bin}

    # ------------------------------------------------------------------ item 3: the basis
    say()
    say("Item 3. The cloud curve on the reference wind's basis (weighted least squares on the observed rows)")
    summary["basis"] = {}
    for step in (2.5, 1.5, 1.0, 0.75, 0.5):
        basis = LatitudeBasis(step)
        A = basis.matrix(lat_o)
        W = A / s_o[:, None]
        c = np.linalg.solve(W.T @ W + 1e-10 * np.eye(A.shape[1]), W.T @ (y_o / s_o))
        r = y_o - A @ c
        z = r / s_o
        summary["basis"][str(step)] = {"functions": int(A.shape[1]), "rms_ms": float(np.sqrt(np.mean(r ** 2))),
                                       "largest_ms": float(np.max(np.abs(r))), "rms_over_error": float(np.sqrt(np.mean(z ** 2))),
                                       "largest_over_error": float(np.max(np.abs(z)))}
        worst = int(np.argmax(np.abs(z)))
        say(f"  step {step:4.2f} deg, {A.shape[1]:3d} functions: residual RMS {np.sqrt(np.mean(r ** 2)):5.2f} m/s, largest "
            f"{np.max(np.abs(r)):5.1f} m/s; over the bins' errors RMS {np.sqrt(np.mean(z ** 2)):.2f}, largest "
            f"{np.max(np.abs(z)):.2f} at {both(lat_o[worst])} ({r[worst]:+.1f} m/s against {s_o[worst]:.1f}); "
            f"{int((np.abs(z) > 1).sum())} of {z.size} bins over their error")

    # ------------------------------------------------------------------ item 5: the level change
    with xr.open_dataset(FIT_WIND) as fit:
        p_fit = np.asarray(fit["pressure_Pa"].values, dtype="float64")
        rising = np.argsort(p_fit)
        u_fit = np.asarray(fit["u_total_ms"].values, dtype="float64")[:, rising]
        lat_fit = np.asarray(fit["latitude_planetocentric_deg"].values, dtype="float64")
        reference_Pa = float(fit["reference_level_pressure_Pa"])
        u_ref_fit = np.asarray(fit["u_reference_ms"].values, dtype="float64")
    assert np.allclose(lat_fit, lat_c)
    read = CubicSpline(np.log(p_fit[rising]), u_fit, axis=1, bc_type="not-a-knot")   # the spline reading
    nominal = float(np.sqrt(RANGE_Pa[0] * RANGE_Pa[1]))
    at = lambda p: read(np.log(p))
    to_nominal = at(nominal) - at(reference_Pa)          # the operator's shear part at the nominal level
    change = -to_nominal                                  # the change of the wind at every level, the shear held
    d = at(RANGE_Pa[1]) - at(RANGE_Pa[0])                 # the operator's change across the level's range
    level_sd = np.abs(d) / np.sqrt(12.0)
    say()
    say("Item 5. The level change, from voyager_fit_3's shear read with the spline")
    say(f"  the state's reference level {reference_Pa:.1f} Pa; the cloud level's range {RANGE_Pa[0]:.0f} to {RANGE_Pa[1]:.0f} Pa, "
        f"nominal {nominal:.1f} Pa, {np.log(nominal / reference_Pa):.3f} in ln p below the reference level; the range is "
        f"{np.log(RANGE_Pa[1] / RANGE_Pa[0]):.3f} in ln p")
    say("  with the shear held, the wind at every level changes by minus the shear's integral from the reference level to "
        "the nominal level, the same at every pressure, so the map is a curve in latitude")
    bands = (("within 10 deg of the equator", np.abs(lat_c) <= 10), ("10 to 30 deg", (np.abs(lat_c) > 10) & (np.abs(lat_c) <= 30)),
             ("30 to 60 deg", (np.abs(lat_c) > 30) & (np.abs(lat_c) <= 60)), ("60 to 85 deg", (np.abs(lat_c) > 60) & (np.abs(lat_c) <= 85)))
    summary["level_change"] = {}
    for name, band in bands:
        j = np.flatnonzero(band)[np.argmax(np.abs(change[band]))]
        summary["level_change"][name] = {"rms_ms": float(np.sqrt(np.mean(change[band] ** 2))), "largest_ms": float(change[j]),
                                         "level_sd_median_ms": float(np.median(level_sd[band])),
                                         "level_sd_largest_ms": float(level_sd[band].max())}
        say(f"    {name:29s}: change RMS {np.sqrt(np.mean(change[band] ** 2)):5.1f} m/s, mean {np.mean(change[band]):+6.1f}, largest "
            f"{change[j]:+6.1f} at {both(lat_c[j])}; level error |d| / sqrt(12): median {np.median(level_sd[band]):4.1f}, "
            f"largest {level_sd[band].max():4.1f} m/s")
    say(f"  the level error against the source's own at the observed bins: median {np.median(level_sd[observed]):.1f} m/s against "
        f"{np.median(s_o):.1f}; it exceeds u_rms at {int((level_sd[observed] > s_o).sum())} of {s_o.size} bins. It is one "
        "vector for every latitude (rank one), not a variance per bin")
    say("  how well the shear there is known: voyager_fit_3's posterior sd of the wind (the shear's part) at 1 bar, the "
        "reference wind held: " + ", ".join(f"{name} median {np.median(v):.1f} m/s" for name, v in (
            (b[0], _sigma_at(1.0e5)[b[1]]) for b in bands)))

    # ------------------------------------------------------------------ item 4: the gaps under the prior
    say()
    say("Item 4. The gaps under the prior, from the cloud rows alone (a linear calculation, no fit)")
    y = y_o - to_nominal[observed]            # what the rows say of the reference wind, the shear held at voyager_fit_3's
    R_plain = np.diag(s_o ** 2)
    R = R_plain + np.outer(d[observed], d[observed]) / 12.0
    basis = LatitudeBasis(STEP_DEG)
    grid = np.arange(-90.0, 90.0001, 0.25)
    both_parts, jet_only = ((BROAD_MS, BROAD_DEG), (JET_MS, JET_DEG)), ((JET_MS, JET_DEG),)
    cases = {}
    for name, parts in (("two scales", both_parts), ("the jet part alone", jet_only)):
        mean, sd, c, cov = posterior(basis, prior_on(basis, parts), lat_o, y, R, grid)
        f_mean, f_sd = function_space(parts, lat_o, y, R, grid)
        cases[name] = (mean, sd)
        A = basis.matrix(lat_o)
        z = (y - A @ c) / s_o
        say(f"  {name}: at the bins the residual over the source's error RMS {np.sqrt(np.mean(z ** 2)):.2f}; the posterior sd "
            f"at the bins median {np.median(np.interp(lat_o, grid, sd)):.1f} m/s; the basis against the same calculation "
            f"with no basis: mean within {np.max(np.abs(mean - f_mean)):.1f} m/s, sd within {np.max(np.abs(sd - f_sd)):.1f} m/s")
    plain_mean, plain_sd, _, _ = posterior(basis, prior_on(basis, both_parts), lat_o, y, R_plain, grid)
    say(f"  the level error's part: with it left out the posterior sd at the bins falls from a median "
        f"{np.median(np.interp(lat_o, grid, cases['two scales'][1])):.1f} to {np.median(np.interp(lat_o, grid, plain_sd)):.1f} m/s, "
        f"and the mean moves by at most {np.max(np.abs(plain_mean - cases['two scales'][0])):.1f} m/s")
    bridge = u_ref_fit - 0.0                   # the wind held now: the tool's bridge, at the reference level
    shadow = max(gaps, key=lambda g: g["nodes"] if g["flag"] == ["interpolated"] else 0)
    say(f"  the ring shadow, {both(shadow['from_c'])} to {both(shadow['to_c'])}; the reference wind at {reference_Pa / 100:.0f} mbar, "
        "mean and sd, m/s:")
    say("    planetographic (centric)   two scales        jet part alone    the bridge held now")
    summary["shadow"] = []
    for c in np.arange(shadow["from_c"] - 0.5, shadow["to_c"] + 0.51, 1.0):
        i = int(np.argmin(np.abs(grid - c)))
        j = int(np.argmin(np.abs(lat_c - c)))
        summary["shadow"].append({"centric": float(c), "two": [float(cases["two scales"][0][i]), float(cases["two scales"][1][i])],
                                  "jet": [float(cases["the jet part alone"][0][i]), float(cases["the jet part alone"][1][i])],
                                  "bridge": float(bridge[j])})
        say(f"    {both(c):24s}  {cases['two scales'][0][i]:6.1f} +- {cases['two scales'][1][i]:5.1f}   "
            f"{cases['the jet part alone'][0][i]:6.1f} +- {cases['the jet part alone'][1][i]:5.1f}   {bridge[j]:6.1f}")
    smith = np.genfromtxt(SMITH, delimiter=",", names=True)
    sc = centric(smith["latitude_planetographic_deg"])
    in_shadow = (sc > shadow["from_c"] - 0.25) & (sc < shadow["to_c"] + 0.25)
    if in_shadow.any():
        # A Smith point is a wind at the cloud level; the reference wind is at the reference level, so the shear's
        # part is taken off it as it is off the rows.
        mean_at = np.interp(sc[in_shadow], grid, cases["two scales"][0])
        sd_at = np.interp(sc[in_shadow], grid, cases["two scales"][1])
        jet_at = np.interp(sc[in_shadow], grid, cases["the jet part alone"][0])
        miss = smith["u_ms"][in_shadow] - np.interp(sc[in_shadow], lat_c, to_nominal) - mean_at
        say(f"  the Smith points in the shadow, not used ({int(in_shadow.sum())} points, planetographic "
            f"{smith['latitude_planetographic_deg'][in_shadow].min():+.1f} to {smith['latitude_planetographic_deg'][in_shadow].max():+.1f}): "
            f"point minus the two-scale mean, mean {np.mean(miss):+.1f} m/s, RMS {np.sqrt(np.mean(miss ** 2)):.1f} m/s, largest "
            f"{miss[np.argmax(np.abs(miss))]:+.1f}; over the posterior sd RMS {np.sqrt(np.mean((miss / sd_at) ** 2)):.2f}, "
            f"largest {np.max(np.abs(miss / sd_at)):.2f}; against the jet part alone RMS "
            f"{np.sqrt(np.mean((miss + mean_at - jet_at) ** 2)):.1f} m/s")
        summary["smith_in_shadow"] = {"points": int(in_shadow.sum()), "rms_ms": float(np.sqrt(np.mean(miss ** 2))),
                                      "mean_ms": float(np.mean(miss)), "rms_over_sd": float(np.sqrt(np.mean((miss / sd_at) ** 2)))}
        # The same difference where the table has rows, within 2.5 deg of the shadow's edges: the two reductions'
        # own offset, which the miss inside the shadow carries.
        beside = ~in_shadow & (sc > shadow["from_c"] - 2.75) & (sc < shadow["to_c"] + 2.75)
        if beside.any():
            off = (smith["u_ms"][beside] - np.interp(sc[beside], lat_c, to_nominal)
                   - np.interp(sc[beside], grid, cases["two scales"][0]))
            say(f"  the same Smith points' difference where the table has rows, within 2.5 deg of the shadow ({int(beside.sum())} "
                f"points, planetographic {smith['latitude_planetographic_deg'][beside].min():+.1f} to "
                f"{smith['latitude_planetographic_deg'][beside].max():+.1f}): mean {np.mean(off):+.1f} m/s, RMS "
                f"{np.sqrt(np.mean(off ** 2)):.1f} m/s. With that offset taken off, the points in the shadow miss by RMS "
                f"{np.sqrt(np.mean((miss - np.mean(off)) ** 2)):.1f} m/s, {np.sqrt(np.mean(((miss - np.mean(off)) / sd_at) ** 2)):.2f} "
                "of the posterior sd")
            summary["smith_beside_shadow"] = {"points": int(beside.sum()), "mean_ms": float(np.mean(off)),
                                              "shadow_rms_less_offset_ms": float(np.sqrt(np.mean((miss - np.mean(off)) ** 2)))}
    else:
        say("  no Smith point lies in the shadow")
    say("  the poleward ends, the reference wind, mean and sd, m/s:")
    say("    planetographic (centric)   two scales        jet part alone    the polar rule held now")
    summary["ends"] = []
    for c in (lat_o.max(), 80.0, 82.5, 85.0, 87.5, lat_o.min(), -70.0, -72.5, -75.0, -80.0, -85.0):
        i = int(np.argmin(np.abs(grid - c)))
        j = int(np.argmin(np.abs(lat_c - c)))
        summary["ends"].append({"centric": float(c), "two": [float(cases["two scales"][0][i]), float(cases["two scales"][1][i])],
                                "jet": [float(cases["the jet part alone"][0][i]), float(cases["the jet part alone"][1][i])]})
        say(f"    {both(c):24s}  {cases['two scales'][0][i]:6.1f} +- {cases['two scales'][1][i]:5.1f}   "
            f"{cases['the jet part alone'][0][i]:6.1f} +- {cases['the jet part alone'][1][i]:5.1f}   {bridge[j]:6.1f}")
    small = [g for g in gaps if g is not shadow and abs(g["from_c"]) < 60 and abs(g["to_c"]) < 60]
    for g in small:
        i = (grid >= g["from_c"]) & (grid <= g["to_c"])
        say(f"  the small gap {both(g['from_c'])} to {both(g['to_c'])}: two-scale sd at most {cases['two scales'][1][i].max():.1f} m/s, "
            f"mean against the bridge within {np.max(np.abs(np.interp(grid[i], lat_c, bridge) - cases['two scales'][0][i])):.1f} m/s")

    # ------------------------------------------------------------------ figures, absolute first
    ing = np.genfromtxt(INGERSOLL, delimiter=",", names=True)
    g_grid = graphic(grid)
    fig, axes = plt.subplots(2, 2, figsize=(15, 10))
    windows = (("The reference wind under the prior, cloud rows alone", (-90, 90), (-80, 520)),
               ("The ring shadow", (-16, 4), (200, 520)), ("The northern end", (72, 90), (-60, 160)),
               ("The southern end", (-90, -62), (-60, 160)))
    for ax, (title, xlim, ylim) in zip(axes.ravel(), windows):
        for name, color in (("the jet part alone", "C1"), ("two scales", "C0")):
            mean, sd = cases[name]
            ax.fill_between(g_grid, mean - sd, mean + sd, color=color, alpha=0.22, linewidth=0)
            ax.plot(g_grid, mean, color=color, linewidth=1.4, label=f"posterior mean and 1 sd, {name}")
        ax.plot(lat_g, bridge, color="0.35", linewidth=1.0, linestyle="--", label="held now: the tool's bridge and polar rule")
        ax.errorbar(graphic(lat_o), y, yerr=s_o, fmt=".", color="k", markersize=3, elinewidth=0.6,
                    label=f"observed bins less the shear's part, with u_rms ({lat_o.size})")
        ax.plot(smith["latitude_planetographic_deg"], smith["u_ms"] - np.interp(sc, lat_c, to_nominal), "x", color="C3",
                markersize=4, label="Smith et al. (1982) points, comparison only")
        ax.plot(ing["latitude_planetographic_deg"], ing["u_ms"] - np.interp(centric(ing["latitude_planetographic_deg"]), lat_c, to_nominal),
                color="C2", linewidth=0.8, alpha=0.8, label="Ingersoll and Pollard (1982) curve, comparison only")
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_title(title)
        ax.set_xlabel("planetographic latitude (deg)")
        ax.set_ylabel(f"zonal wind at {reference_Pa / 100:.0f} mbar (m/s)")
        ax.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=7, loc="upper left")
    fig.suptitle(f"SPEC_23 Step 0: broad {BROAD_MS:.0f} m/s over {BROAD_DEG:.0f} deg, jet {JET_MS:.0f} m/s over {JET_DEG:.0f} deg, "
                 f"Matern 5/2, zero mean; basis step {STEP_DEG} deg (planetocentric); the cloud rows at {nominal / 100:.0f} mbar", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGURES / "step23_0_reference_wind.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(3, 1, figsize=(12, 11), sharex=True)
    axes[0].plot(lat_g, at(reference_Pa), color="k", linewidth=1.2, label=f"voyager_fit_3 at {reference_Pa / 100:.0f} mbar (the cloud wind as held)")
    axes[0].plot(lat_g, at(nominal), color="C0", linewidth=1.2, label=f"voyager_fit_3 at {nominal / 100:.0f} mbar")
    axes[0].plot(lat_g, at(RANGE_Pa[0]), color="C1", linewidth=0.8, label="at 500 mbar")
    axes[0].plot(lat_g, at(RANGE_Pa[1]), color="C3", linewidth=0.8, label="at 1 bar")
    axes[0].set_ylabel("zonal wind (m/s)")
    axes[0].set_title("The wind of voyager_fit_3 across the cloud level's range, read with the spline")
    axes[1].plot(lat_g, change, color="C0", linewidth=1.3)
    axes[1].axhline(0.0, color="0.5", linewidth=0.6)
    axes[1].set_ylabel("change of the wind, every level (m/s)")
    axes[1].set_title(f"Placing the cloud wind at {nominal / 100:.0f} mbar in place of {reference_Pa / 100:.0f} mbar, the shear held")
    axes[2].plot(lat_g, level_sd, color="C3", linewidth=1.3, label="the level error, |d| / sqrt(12), common to every latitude")
    axes[2].plot(graphic(lat_o), s_o, ".", color="k", markersize=3, label="the source's u_rms at the observed bins")
    axes[2].set_ylabel("error (m/s)")
    axes[2].set_xlabel("planetographic latitude (deg)")
    axes[2].set_title("The error the uncertain level implies, beside the source's own")
    for ax in axes:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, loc="upper left") if ax.get_legend_handles_labels()[0] else None
        ax.set_xlim(-90, 90)
    fig.tight_layout()
    fig.savefig(FIGURES / "step23_0_level_change.png", dpi=150)
    plt.close(fig)

    (HERE / "sizing.log").write_bytes(("\n".join(OUT) + "\n").encode("utf-8"))
    (HERE / "sizing.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    np.savez(HERE / "sizing.npz", latitude_planetocentric_deg=lat_c, latitude_planetographic_deg=lat_g, change_ms=change,
             level_d_ms=d, grid_deg=grid, two_mean=cases["two scales"][0], two_sd=cases["two scales"][1],
             jet_mean=cases["the jet part alone"][0], jet_sd=cases["the jet part alone"][1])
    return 0


def _sigma_at(pressure_Pa):
    """`voyager_fit_3`'s posterior sd of the wind at one pressure, on the file's latitudes."""
    with xr.open_dataset(FIT_WIND) as fit:
        p = np.asarray(fit["pressure_Pa"].values, dtype="float64")
        return np.asarray(fit["u_total_uncertainty_ms"].values, dtype="float64")[:, int(np.argmin(np.abs(np.log(p / pressure_Pa))))]


if __name__ == "__main__":
    raise SystemExit(main())
