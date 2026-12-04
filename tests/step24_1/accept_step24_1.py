"""Acceptance for SPEC_24 v0.3 Step 1: the published figures read.

Reads every figure again with its ingest, and writes under `reports/step24_1/`: the log, every reading in
full (for the reviewer's spot check, acceptance 3, which is the reviewer's) and the timings. The overlays go to
`reports/figures/`. The check of the February 2010 limb squares against the contours of Guerlet et al. (2018)
Fig. 3 is here and nowhere else: it is a check, no table is made from it (SPEC_24 section 11a).

Latitudes are planetographic unless a column says otherwise.

Run from the repository root.
"""

import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np

from casspian.lib.io import read_csv
from casspian.tools.figures import calibrate, contours, pdf, vector
from casspian.tools.figures.overlay import page_axes
from casspian.tools.fletcher2016 import functional_derivatives
from casspian.tools.fletcher2016 import temperatures as fletcher
from casspian.tools.sayanagi2013 import cloud_winds as sayanagi
from casspian.tools.schinder2011 import radio_profiles as schinder
from casspian.tools.sinclair2014 import temperatures as sinclair
from casspian.tools.sylvestre2015 import temperatures as sylvestre

HERE = Path("reports/step24_1")
FIGURES = Path("reports/figures")
HERE.mkdir(parents=True, exist_ok=True)

#: What the sources state (acceptance 2).
SCHINDER_TOP = (0.1, 150.0, 2.0)                  # mbar, K, the allowance of section 11a
SINCLAIR_TABLE_2 = {"CIRS 2009": (140.1, 0.6), "CIRS 2010": (138.8, 0.7)}       # equator, 2.1 mbar
SAYANAGI_TEXT = (32.6, -12.0, 3.8)                # planetocentric deg N, m/s, the stated spread (p. 473)
SYLVESTRE_TABLE_2 = {10: (2.0, 1.0), 1: (0.9, 1.1)}                            # minus, plus, K

#: Guerlet et al. (2018) Fig. 3, the panel "Temperature in 2010": a point inside its frame, its ticks, and the
#: value of each contour piece, read by eye from the labels in the figure and given by a point the piece's
#: bounding box contains.
GUERLET_PDF = ("docs/Cassini Epoch/JGR Planets - 2018 - Guerlet - Equatorial Oscillation and Planetary Wave "
               "Activity in Saturn s Stratosphere Through the.pdf")
GUERLET_PAGE = 5
GUERLET_INSIDE = (388.0, 620.0)
GUERLET_PRESSURE_TICKS_HPA = (10.0, 1.0, 0.1, 0.01)
GUERLET_LATITUDE_TICKS_DEG = (-20.0, -10.0, 0.0, 10.0, 20.0)
GUERLET_PIECES = {(380.0, 560.0): 90.0, (425.0, 563.0): 100.0, (380.0, 569.0): 100.0, (424.0, 571.7): 110.0,
                  (380.0, 575.0): 110.0, (380.0, 582.0): 120.0, (425.0, 589.0): 130.0, (380.0, 589.0): 130.0,
                  (424.0, 604.2): 140.0, (355.0, 607.0): 140.0, (390.0, 620.0): 140.0}

results = []
log = []
timings = []


def say(text=""):
    log.append(str(text))


def record(number, description, passed, detail=""):
    results.append((number, description, passed))
    say(f"[{'PASS' if passed else 'FAIL'}] {number}. {description}")
    for line in str(detail).splitlines():
        say("    " + line)


def timed(name, function, *args):
    start = time.perf_counter()
    out = function(*args)
    timings.append((name, time.perf_counter() - start))
    return out


def write_rows(name, header, rows):
    text = header + "\n" + "\n".join(",".join(str(v) for v in row) for row in rows) + "\n"
    (HERE / name).write_bytes(text.encode("utf-8"))


def guerlet():
    """The 2010 panel's contours on its axes: `(latitude axis, pressure axis, frame, [(value, centerline)])`."""
    paths = pdf.painted_paths(GUERLET_PDF, GUERLET_PAGE)
    black = [p for p in paths if p.fill is not None and max(p.fill) < 0.2]
    x, y = GUERLET_INSIDE
    box = [p for p in black if len(p.points) <= 5]
    left = max(p.high[0] for p in box if p.high[1] - p.low[1] > 100.0 and p.high[0] < x and p.low[1] < y < p.high[1])
    right = min(p.low[0] for p in box if p.high[1] - p.low[1] > 100.0 and p.low[0] > x and p.low[1] < y < p.high[1])
    bottom = max(p.high[1] for p in box if p.high[0] - p.low[0] > 80.0 and p.high[1] < y and p.low[0] < x < p.high[0])
    top = min(p.low[1] for p in box if p.high[0] - p.low[0] > 80.0 and p.low[1] > y and p.low[0] < x < p.high[0])
    # The ticks are filled rectangles; the long ones carry the labels.
    p_ticks = sorted(0.5 * (p.low[1] + p.high[1]) for p in box
                     if abs(p.low[0] - left) < 0.5 and 1.5 < p.high[0] - p.low[0] < 2.5
                     and bottom < p.low[1] < top)
    l_ticks = sorted(0.5 * (p.low[0] + p.high[0]) for p in box
                     if abs(p.low[1] - bottom) < 0.3 and 2.5 < p.high[1] - p.low[1] < 3.5
                     and left < p.low[0] < right)
    pressure = calibrate.fit_axis(p_ticks, GUERLET_PRESSURE_TICKS_HPA, scale="log")
    latitude = calibrate.fit_axis(l_ticks, GUERLET_LATITUDE_TICKS_DEG)
    pieces = []
    for (px, py), value in GUERLET_PIECES.items():
        found = [p for p in black if len(p.points) > 8 and left < p.low[0] and p.high[0] < right
                 and p.low[0] <= px <= p.high[0] and p.low[1] <= py <= p.high[1]]
        found.sort(key=lambda p: float(np.prod(p.high - p.low)))
        if not found:
            raise ValueError(f"no contour piece holds ({px}, {py})")
        pieces.append((value, np.vstack([found[0].points, found[0].points[:1]])))
    return latitude, pressure, (left, bottom, right, top), pieces


def centers(crossing, gap):
    """A contour is stored as the outline of its stroke, so a line meets it twice a stroke's width apart; the
    pairs' middles."""
    out = []
    for position, value in crossing:
        if out and out[-1][2] == value and position - out[-1][1] < gap:
            out[-1] = (out[-1][0], position, value)
        else:
            out.append((position, position, value))
    return [(0.5 * (a + b), value) for a, b, value in out]


def main() -> int:
    start_all = time.perf_counter()

    # The readings.
    sch = timed("Schinder 2011 Fig. 1", schinder.read)
    sin = timed("Sinclair 2014 Fig. 8", sinclair.read)
    sin_w = timed("Sinclair 2014 Fig. 5", sinclair.widths)
    sin_T, sin_pa, sin_p = timed("Sinclair 2014 Fig. 9", sinclair.equatorial_profiles)
    fle = timed("Fletcher 2016 Fig. 4", fletcher.read)
    fd = timed("Fletcher 2007 Fig. 1 (600 dpi render)", functional_derivatives.read)
    say_ = timed("Sayanagi 2013 Fig. 15a", sayanagi.read)
    syl = timed("Sylvestre 2015 Fig. 7", sylvestre.read)
    g_lat, g_p, g_frame, g_pieces = timed("Guerlet 2018 Fig. 3", guerlet)

    # 1. Calibration.
    lines = []
    worst = {}

    def axis(name, a, unit, group):
        lines.extend(calibrate.report(name, a, unit))
        worst[group] = max(worst.get(group, 0.0), float(np.max(np.abs(a.residual_figure))))

    axis("Schinder Fig. 1 temperature", sch.temperature, "K", "vector (page units)")
    axis("Schinder Fig. 1 pressure", sch.pressure, "mbar", "vector (page units)")
    for level in sin.latitude:
        axis(f"Sinclair Fig. 8 {level} mbar latitude", sin.latitude[level], "deg", "vector (page units)")
        axis(f"Sinclair Fig. 8 {level} mbar temperature", sin.temperature[level], "K", "vector (page units)")
    axis("Sinclair Fig. 5 pressure", sin_w.pressure, "mbar", "vector (page units)")
    axis("Sinclair Fig. 5 functional derivative", sin_w.kernel, "", "vector (page units)")
    axis("Sinclair Fig. 9 temperature", sin_T, "K", "vector (page units)")
    axis("Sinclair Fig. 9 pressure", sin_pa, "mbar", "vector (page units)")
    for level in fle.latitude:
        axis(f"Fletcher Fig. 4 {level} mbar latitude", fle.latitude[level], "deg", "vector (page units)")
        axis(f"Fletcher Fig. 4 {level} mbar temperature", fle.temperature[level], "K", "vector (page units)")
    axis("Fletcher Fig. 4 key, solar longitude from the equinox", fle.key_ls, "deg", "vector (page units)")
    axis("Sayanagi Fig. 15a wind", say_.wind, "m/s", "vector (page units)")
    axis("Sayanagi Fig. 15a latitude (planetocentric)", say_.latitude, "deg", "vector (page units)")
    axis("Guerlet 2018 Fig. 3 latitude", g_lat, "deg", "vector (page units)")
    axis("Guerlet 2018 Fig. 3 pressure", g_p, "hPa", "vector (page units)")
    for level in syl.latitude:
        axis(f"Sylvestre Fig. 7 {level} hPa latitude", syl.latitude[level], "deg", "raster (px)")
        axis(f"Sylvestre Fig. 7 {level} hPa temperature", syl.temperature[level], "K", "raster (px)")
    axis("Fletcher 2007 Fig. 1 pressure", fd.pressure, "bar", "raster (px)")
    axis("Fletcher 2007 Fig. 1 wavenumber", fd.wavenumber, "cm-1", "raster (px)")
    (HERE / "calibration.txt").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    record(1, "Calibration: every axis's tick residuals, figure and data units (calibration.txt)",
           worst["vector (page units)"] < 0.05 and worst["raster (px)"] < 1.5,
           "\n".join(f"largest residual, {k}: {v:.4f}" for k, v in worst.items())
           + "\npass: vector under 0.05 page units, raster under 1.5 px\n"
           + "\n".join(line for line in lines if not line.startswith("    ")))

    # 2. What the sources state.
    detail, ok = [], True
    for name, curve in sch.curves.items():
        p = sch.pressure.value(curve[:, 1])
        T = sch.temperature.value(curve[:, 0])
        top = int(np.argmin(p))
        good = abs(T[top] - SCHINDER_TOP[1]) <= SCHINDER_TOP[2]
        ok &= good
        detail.append(f"Schinder {name}: curve's top {T[top]:.2f} K at {p[top]:.4f} mbar; stated "
                      f"{SCHINDER_TOP[1]:.0f} K at {SCHINDER_TOP[0]} mbar; difference {T[top] - SCHINDER_TOP[1]:+.2f} K, "
                      f"allowed {SCHINDER_TOP[2]:.0f} K (reading error {sch.reading_error_K:.2f} K)"
                      f"{'' if good else '  FAIL'}")
    for series, (stated, sigma) in SINCLAIR_TABLE_2.items():
        p9, T9 = sin_p[series]
        order = np.argsort(p9)
        fig9 = float(np.interp(np.log(2.1), np.log(p9[order]), T9[order]))
        good = abs(fig9 - stated) <= sigma
        ok &= good
        detail.append(f"Sinclair {series}, equator, 2.1 mbar: Fig. 9's solid curve gives {fig9:.2f} K; Table 2 "
                      f"{stated} +/- {sigma} K; difference {fig9 - stated:+.2f} K, against the table's rounding "
                      f"0.05 K and its error{'' if good else '  FAIL'}")
        point = [q for q in sin.points if q.series == series and q.level_mbar == 2.1 and abs(q.latitude_deg) < 0.1]
        if len(point) != 1:
            ok = False
            detail.append(f"Sinclair {series}: {len(point)} equatorial points at 2.1 mbar in Fig. 8  FAIL")
            continue
        q = point[0]
        good = abs(q.temperature_K - stated) <= sigma
        ok &= good
        detail.append(f"    Fig. 8's equatorial point, the row: {q.temperature_K:.2f} -{q.minus_K:.2f} "
                      f"+{q.plus_K:.2f} K; difference from the table {q.temperature_K - stated:+.2f} K, from "
                      f"Fig. 9 {q.temperature_K - fig9:+.2f} K (reading error {sin.reading_error_K[2.1]:.3f} K)"
                      f"{'' if good else '  FAIL'}")
    lat_c, u_text, spread = SAYANAGI_TEXT
    u_read = float(np.interp(lat_c, say_.latitude_deg, say_.u_ms))
    near = (say_.latitude_deg > lat_c - 1.5) & (say_.latitude_deg < lat_c + 1.5)
    good = abs(u_read - u_text) <= spread
    ok &= good
    detail.append(f"Sayanagi, {lat_c} N planetocentric: read {u_read:.1f} m/s; the text gives {u_text:.0f} +/- "
                  f"{spread} m/s; difference {u_read - u_text:+.1f} m/s, inside the stated spread and "
                  f"{abs(u_read - u_text) / say_.reading_error_ms:.0f} reading errors ({say_.reading_error_ms:.2f} m/s)."
                  f" Within 1.5 deg the curve runs {say_.u_ms[near].min():.1f} to {say_.u_ms[near].max():.1f} m/s"
                  f"{'' if good else '  FAIL'}")
    for level, (minus, plus) in SYLVESTRE_TABLE_2.items():
        pts = [q for q in syl.points if q.level_hPa == level]
        m, s = float(np.median([q.minus_K for q in pts])), float(np.median([q.plus_K for q in pts]))
        larger = np.array([max(q.minus_K, q.plus_K) for q in pts])
        allowed = np.sqrt(2.0) * syl.trace_K[level]
        good = abs(larger.max() - max(minus, plus)) <= allowed and abs(larger.min() - max(minus, plus)) <= allowed
        ok &= good
        detail.append(f"Sylvestre {level} hPa: drawn bars' medians -{m:.2f} +{s:.2f} K; Table 2 -{minus} +{plus} K; "
                      f"the larger half over the {len(pts)} points {larger.min():.2f} to {larger.max():.2f} K against "
                      f"{max(minus, plus)} K; a half is the difference of two positions each traced to a pixel, "
                      f"{allowed:.2f} K"
                      f"{'' if good else '  FAIL'}")
    record(2, "What the sources state, reproduced", ok, "\n".join(detail))

    # 3. Every reading in full, for the reviewer.
    for name, (p, T) in sch.profiles.items():
        write_rows(f"readings_schinder_{name}.csv", "pressure_mbar,temperature_K",
                   [(f"{a:.5g}", f"{b:.3f}") for a, b in zip(p, T)])
    write_rows("readings_schinder_bars.csv", "pressure_mbar,half_length_K,center_K",
               [(f"{a:.5g}", f"{b:.3f}", f"{c:.3f}") for a, b, c in sch.bars])
    kept = {id(q) for q in sinclair.rows(sin)}
    write_rows("readings_sinclair_fig8.csv",
               "level_mbar,series,latitude_planetographic_deg,temperature_K,minus_K,plus_K,in_gray_band,row",
               [(q.level_mbar, q.series, f"{q.latitude_deg:.2f}", f"{q.temperature_K:.3f}", f"{q.minus_K:.3f}",
                 f"{q.plus_K:.3f}", int(q.shaded), int(id(q) in kept)) for q in sin.points])
    kept = {id(q) for q in fletcher.rows(fle)}
    write_rows("readings_fletcher_fig4.csv",
               "level_mbar,cell,ls_start_deg,ls_end_deg,latitude_planetographic_deg,temperature_K,row",
               [(q.level_mbar, q.cell, *(f"{v:.2f}" for v in fle.cell_ls(q.cell)), f"{q.latitude_deg:.2f}",
                 f"{q.temperature_K:.3f}", int(id(q) in kept)) for q in fle.points])
    write_rows("readings_sayanagi_fig15a.csv", "latitude_planetocentric_deg,u_ms",
               [(f"{a:.3f}", f"{b:.2f}") for a, b in zip(say_.latitude_deg, say_.u_ms)])
    write_rows("readings_sylvestre_fig7.csv",
               "level_hPa,date,latitude_planetographic_deg,temperature_K,minus_K,plus_K,x_px,y_px,cap_top_px,"
               "cap_bottom_px",
               [(q.level_hPa, q.date, f"{q.latitude_deg:.2f}", f"{q.temperature_K:.2f}", f"{q.minus_K:.2f}",
                 f"{q.plus_K:.2f}", f"{q.x:.1f}", f"{q.y:.1f}", q.top, q.bottom) for q in syl.points])
    record(3, "The reviewer's spot check: every reading written in full (readings_*.csv); the check is the "
              "reviewer's", True,
           "\n".join(sorted(p.name for p in HERE.glob("readings_*.csv"))))

    # 4. Counts.
    detail = []
    for name, (p, T) in sch.profiles.items():
        detail.append(f"Schinder {name}: {p.size} levels, {p.min():.3g} to {p.max():.4g} mbar")
    detail.append(f"Schinder error bars: {len(sch.bars)} at "
                  + ", ".join(f"{b[0]:.3g} mbar ({b[1]:.3f} K)" for b in sch.bars))
    table = sinclair.rows(sin)
    detail.append(f"Sinclair: {len(sin.points)} points read, {sin.not_points} markers without a point's structure, "
                  f"{sum(q.shaded for q in sin.points)} in the gray bands, {len(table)} rows")
    for key, n in sorted(Counter((q.series, q.level_mbar) for q in table).items()):
        detail.append(f"    {key[0]} ({sinclair.SERIES[key[0]]['date']}), {key[1]} mbar: {n} rows")
    table = fletcher.rows(fle)
    window = [c for c in range(len(fle.cells)) if fle.in_window(c)]
    in_window = [q for q in fle.points if fle.in_window(q.cell)]
    detail.append(f"Fletcher: {len(fle.points)} discs read, {fle.dropped} dropped by the color rule, "
                  f"{len(fle.cells)} key cells; cells {window[0]} to {window[-1]} wholly inside Ls "
                  f"{fletcher.WINDOW_LS[0]:g} to {fletcher.WINDOW_LS[1]:g}; {len(in_window)} discs in them, "
                  f"{len(table)} discs on bins at multiples of {fletcher.BIN_WIDTH_DEG:g} deg, averaged by level, "
                  f"cell and latitude into {len(fletcher.places(fle))} rows")
    for level in sorted({q.level_mbar for q in table}):
        per = Counter(q.cell for q in table if q.level_mbar == level)
        detail.append(f"    {level} mbar: {sum(per.values())} discs, "
                      f"{sum(q[0] == level for q in fletcher.places(fle))} rows; discs by cell "
                      + ", ".join(f"{c}: {per.get(c, 0)}" for c in window))
    for c in window:
        a, b = fle.cell_dates(c)
        detail.append(f"    cell {c}: Ls {fle.cell_ls(c)[0]:.2f} to {fle.cell_ls(c)[1]:.2f}, {a} to {b}")
    multiplicity = fletcher.duplicates(table)
    detail.append("    discs sharing level, cell and latitude: "
                  + ", ".join(f"{multiplicity[k]} places with {k}" for k in sorted(multiplicity)))
    groups = {}
    for q in table:
        groups.setdefault((q.level_mbar, q.cell, round(q.latitude_deg)), []).append(q.temperature_K)
    spread = np.array([max(v) - min(v) for v in groups.values() if len(v) > 1])
    detail.append(f"    within those places the discs differ by {np.median(spread):.2f} K (median), "
                  f"{spread.max():.2f} K at most")
    grid, u = sayanagi.rows(say_)
    detail.append(f"Sayanagi: {say_.latitude_deg.size} vertices, {say_.latitude_deg[0]:.1f} to "
                  f"{say_.latitude_deg[-1]:.1f} N planetocentric; {len(say_.bridges)} bridged stretches "
                  f"({sum(b[1] - b[0] > 1.0 for b in say_.bridges)} over a degree); {grid.size} rows every "
                  f"{sayanagi.ROW_SPACING_DEG} deg")
    detail.append(f"Sylvestre: {len(syl.points)} points; {syl.mismatched} markers of the wrong shape for their "
                  f"set, {syl.hidden_caps} caps hidden, {syl.from_cores} markers found with the curves removed")
    for key, n in sorted(Counter((q.level_hPa, q.date) for q in syl.points).items(), reverse=True):
        detail.append(f"    {key[0]} hPa, {key[1]}: {n} rows")
    for level, w in fd.widths.items():
        detail.append(f"Fletcher 2007 Fig. 1, {level} mbar: column at {w.wavenumber_cm:.0f} cm-1, "
                      f"{len(w.crossings_mbar)} contour crossings, peak {w.peak_mbar:.0f} mbar, width "
                      f"{w.ln_p:.2f} in ln p ({w.ln_p_range[0]:.2f} to {w.ln_p_range[1]:.2f})")
    for (level, style), w in sin_w.ln_p.items():
        low, high = sin_w.half_mbar[level, style]
        detail.append(f"Sinclair Fig. 5, {level} mbar, {style}: width {w:.2f} in ln p ({low:.3g} to {high:.3g} mbar)")

    # The limb squares against Guerlet's contours.
    stroke = 1.0
    february = {level: sorted((q.latitude_deg, q.temperature_K, max(q.minus_K, q.plus_K)) for q in syl.points
                              if q.level_hPa == level and q.date == "2010-02-13") for level in (10, 1)}
    check_ok = True
    for level, squares in february.items():
        lat = np.array([s[0] for s in squares])
        T = np.array([s[1] for s in squares])
        found = centers(contours.on_isobar(g_pieces, float(g_p.position(level))), stroke)
        detail.append(f"Guerlet 2018 Fig. 3 (2010), {level} hPa isobar: {len(found)} contour crossings")
        for position, value in found:
            where = float(g_lat.value(position))
            square = float(np.interp(where, lat, T))
            sigma = float(np.interp(where, lat, [s[2] for s in squares]))
            good = abs(square - value) <= 2.0 * sigma
            check_ok &= good
            detail.append(f"    {value:.0f} K at {where:+.1f} deg; the squares, joined linearly, give {square:.1f} K "
                          f"there (difference {square - value:+.1f} K, error {sigma:.1f} K)"
                          f"{'' if good else '  outside 2 errors'}")
        for where, value, sigma in squares:
            column = centers(contours.on_isobar(g_pieces, float(g_lat.position(where)), pressure_axis=0), stroke)
            ln_p = np.log([float(g_p.value(position)) for position, _ in column])
            values = np.array([v for _, v in column])
            order = np.argsort(ln_p)
            ln_p, values = ln_p[order], values[order]
            target = np.log(level)
            above, below = ln_p < target, ln_p > target
            if not above.any() or not below.any():
                detail.append(f"    square at {where:+.1f} deg, {value:.1f} K: no contour on one side")
                continue
            i, j = np.nonzero(above)[0][-1], np.nonzero(below)[0][0]
            head = (f"    square at {where:+.1f} deg, {value:.1f} +/- {sigma:.1f} K: between the map's "
                    f"{values[j]:.0f} K ({np.exp(ln_p[j]):.2f} hPa) and {values[i]:.0f} K ({np.exp(ln_p[i]):.2f} hPa) "
                    "contours")
            if values[i] == values[j]:
                detail.append(head + "; the same contour on both sides, so the map gives no value here")
                continue
            between = values[i] + (values[j] - values[i]) * (target - ln_p[i]) / (ln_p[j] - ln_p[i])
            broken = "; a contour between these two is interrupted by its label here"                 if abs(values[i] - values[j]) > 10.0 else ""
            detail.append(head + f"; linear in ln p between them {between:.1f} K (square minus map "
                          f"{value - between:+.1f} K){broken}")
    detail.append("Guerlet check, crossings on the isobars within 2 errors of the squares: "
                  + ("yes" if check_ok else "no; reported, the check is not a pass condition"))
    record(4, "Counts: rows per dataset, date and level; markers dropped; contour crossings per isobar",
           True, "\n".join(detail))

    # 5. Lindal's traced files through the general raster tool.
    start = time.perf_counter()
    run = subprocess.run([sys.executable, "-m", "casspian.tools.lindal.radio_profiles"], capture_output=True,
                         text=True)
    timings.append(("Lindal Figs. 5 and 6 traced again", time.perf_counter() - start))
    detail, ok = [], run.returncode == 0
    if run.returncode:
        detail.append(run.stderr[-2000:])
    for name in ("occul_data/lindal/voyager1_ingress.csv", "occul_data/lindal/voyager1_egress.csv"):
        committed = subprocess.run(["git", "show", f"HEAD:{name}"], capture_output=True).stdout
        made = Path(name).read_bytes()
        same = committed.replace(b"\r\n", b"\n") == made.replace(b"\r\n", b"\n")
        ok &= same
        detail.append(f"{name}: {len(made)} bytes, {'equal to' if same else 'DIFFERS from'} the committed file")
    record(5, "The SPEC_15 tracing unchanged through the general raster tool", ok, "\n".join(detail))

    # 6. The overlays.
    FIGURES.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    made = []

    def figure(name, function, *args):
        out = FIGURES / name
        function(*args, out)
        made.append(out)

    figure("step24_1_schinder2011_fig1.png", schinder.overlay, sch, schinder.PDF)
    figure("step24_1_sinclair2014_fig8.png", sinclair.overlay, sin, sinclair.PDF)
    figure("step24_1_fletcher2016_fig4.png", fletcher.overlay, fle, fletcher.PDF)
    figure("step24_1_fletcher2007_fig1.png", functional_derivatives.overlay, fd)
    figure("step24_1_sayanagi2013_fig15a.png", sayanagi.overlay, say_, sayanagi.PDF)
    figure("step24_1_sylvestre2015_fig7.png", sylvestre.overlay, syl)

    def sinclair_widths(out):
        x0, y0, x1, y1 = sin_w.frame
        fig, axes = page_axes(sinclair.PDF, sinclair.WIDTH_PAGE, (x0 - 30, y0 - 25, x1 + 10, y1 + 10), dpi=600,
                              scale=5.0)
        for (level, style), line in sin_w.curves.items():
            axes.plot(line[:, 0], line[:, 1], ".", ms=1.5, color="red" if style == "solid" else "magenta")
            peak = line[np.argmax(sin_w.kernel.value(line[:, 0]))]
            for p in sin_w.half_mbar[level, style]:
                axes.plot([peak[0] - 8, peak[0] + 8], [sin_w.pressure.position(p)] * 2, "-", lw=1.5,
                          color="blue" if style == "solid" else "cyan")
        fig.savefig(out, dpi=150)

    def guerlet_overlay(out):
        left, bottom, right, top = g_frame
        fig, axes = page_axes(GUERLET_PDF, GUERLET_PAGE, (left - 30, bottom - 20, right + 10, top + 15), dpi=600,
                              scale=6.0)
        for value, points in g_pieces:
            axes.plot(points[:, 0], points[:, 1], "-", lw=0.6, color="white")
            axes.annotate(f"{value:.0f}", points[len(points) // 4], color="white", fontsize=12)
        for level, squares in february.items():
            for where, value, sigma in squares:
                axes.plot(g_lat.position(where), g_p.position(level), "s", ms=9, mfc="none", mec="black", mew=1.5)
                axes.annotate(f"{value:.0f}", (g_lat.position(where), g_p.position(level) + 2.5), ha="center",
                              fontsize=9)
            for position, value in centers(contours.on_isobar(g_pieces, float(g_p.position(level))), stroke):
                axes.plot(position, g_p.position(level), "x", ms=12, mew=2, color="magenta")
        fig.savefig(out, dpi=150)

    figure("step24_1_sinclair2014_fig5.png", sinclair_widths)
    figure("step24_1_guerlet2018_fig3.png", guerlet_overlay)
    timings.append(("the eight overlays", time.perf_counter() - start))
    record(6, "For the author: every figure with every reading drawn over it", all(p.exists() for p in made),
           "\n".join(f"{p.as_posix()} ({p.stat().st_size} bytes)" for p in made))

    # The tables on disk are the ingests' own output: read back and counted.
    detail = []
    for path in ("occul_data/schinder2011/rev123e.csv", "occul_data/schinder2011/rev125e.csv",
                 "occul_data/schinder2011/rev125i.csv", sinclair.OUTPUT, fletcher.OUTPUT, sylvestre.OUTPUT,
                 sayanagi.OUTPUT):
        table = read_csv(path)
        detail.append(f"{path}: {len(table)} rows, columns {', '.join(table.dtype.names)}")
    say()
    say("Tables on disk, read with lib.io.read_csv:")
    for line in detail:
        say("    " + line)

    timings.append(("the whole script", time.perf_counter() - start_all))
    say()
    say("Timings, s:")
    for name, seconds in timings:
        say(f"    {name}: {seconds:.1f}")
    failed = [r for r in results if not r[2]]
    say()
    say(f"{len(results) - len(failed)} of {len(results)} passed")
    (HERE / "acceptance.log").write_bytes(("\n".join(log) + "\n").encode("utf-8"))
    print(f"{len(results) - len(failed)} of {len(results)} passed; log in {HERE / 'acceptance.log'}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
