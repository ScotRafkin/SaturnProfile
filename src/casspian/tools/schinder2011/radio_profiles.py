"""Three radio profiles of the first Cassini epoch: Schinder et al. (2011) Fig. 1, read. SPEC_24 Step 1.

**Schinder, P. J., et al. 2011, GRL 38, L08205**, page 3 of the PDF. Fig. 1: temperature against pressure for six
equatorial soundings, overlaid with no offsets. The three inside the window (Table 1; latitudes planetocentric at
the 1 bar level, note b and paragraph 5):

    rev123e  Rev 123 egress   26 December 2009   1.5 N   Ls 4.7   short dashes
    rev125e  Rev 125 egress   27 January 2010    2.1 N   Ls 5.8   dash-dot
    rev125i  Rev 125 ingress  27 January 2010    1.5 S   Ls 5.8   long dashes

The figure's legend labels the 26 December 2009 profile 1.5 S; Table 1's 1.5 N governs (SPEC_24 section 11a).
The profiles are computed for He/H2 = 0.11 by number and start from T = 150 K at 0.1 mbar (paragraphs 8 and 13);
nothing is rescaled here.

**The reading**, every step coded so that running this reproduces the files:

1. The page's drawing commands are read (`tools.figures.pdf`). The frame is the rectangle of four stroked
   lines; temperature is linear through the long ticks every 10 K from 90 to 170 K, and pressure logarithmic
   through the long ticks at 1, 10, 100 and 1000 mbar and the frame's top at 0.1 mbar.
2. **Each profile is one stroked path, known by its dash pattern** (`PROFILES`): the three share a line width
   and color, and their dash patterns differ, so they separate exactly where they overlap.
3. Each is read at the centers of `BIN_DEX` bins of log10 p, linearly along its own polyline, as Lindal's
   traces are binned (SPEC_15). The polyline's own vertices are 0.001 to 0.013 dex apart. Rev 125 ingress is
   drawn to 160 mbar only.
4. **Error bars** (`BAR_WIDTH`): the thin capped bars, six, are centered on the 26 December 2009 profile; the
   thick ones belong to a 2005 profile. Half a bar's length is the temperature uncertainty at the pressure where
   it is drawn, NaN elsewhere (SPEC_15 section 2 ruling 3). The paper draws none on the two profiles of
   27 January 2010; by SPEC_24 section 11a item C the 26 December bars serve all three, which each profile's
   scalars file says.

The reading error of a profile is half its line width, `reading_error_K`.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass

import numpy as np

from casspian.tools.figures import calibrate, pdf, vector
from casspian.tools.figures.table import number_or_blank, write_table


PDF = ("docs/Cassini Epoch/Geophysical Research Letters - 2011 - Schinder - Saturn s equatorial oscillation  "
       "Evidence of descending thermal structure.pdf")
PAGE = 3
BIN_DEX = 0.01
#: The long ticks, by their length in page units, and what they are labeled.
LONG_TICK = (3.0, 5.0)
TEMPERATURE_TICKS_K = np.arange(90.0, 170.0 + 1e-9, 10.0)
PRESSURE_TICKS_MBAR = (1000.0, 100.0, 10.0, 1.0, 0.1)
#: The profiles' line width in page units, and each one's dash pattern.
PROFILE_WIDTH = 0.305
PROFILES = {
    "rev123e": (1.8319, 1.8319),
    "rev125e": (1.8319, 1.2212, 0.61062, 1.2212),
    "rev125i": (3.0531, 3.0531),
}
#: The error bars of the 26 December 2009 profile: solid, of the profiles' own width.
BAR_WIDTH = 0.305
BAR_PROFILE = "rev123e"
#: A bar belongs to the profile if its center lies within this many line widths of it.
BAR_ON_PROFILE_WIDTHS = 2.0

_COMMON = [
    "Schinder et al. (2011), GRL 38, L08205, Fig. 1, read from the figure's drawing commands by",
    "src/casspian/tools/schinder2011/radio_profiles.py (SPEC_24 Step 1). Computed by its authors for",
    "He/H2 = 0.11 by number, starting from T = 150 K at 0.1 mbar; nothing is rescaled.",
    "temperature_uncertainty_K is half a drawn error bar (thermal noise, Monte Carlo), at the pressure",
    "where it is drawn; NaN elsewhere.",
]
OUTPUTS = {
    "rev123e": ("occul_data/schinder2011/rev123e.csv",
                ["Cassini Rev 123 egress, 26 December 2009 (Ls 4.7), 1.5 N planetocentric at 1 bar (Table 1)."]),
    "rev125e": ("occul_data/schinder2011/rev125e.csv",
                ["Cassini Rev 125 egress, 27 January 2010 (Ls 5.8), 2.1 N planetocentric at 1 bar (Table 1).",
                 "The figure draws no error bar on this profile."]),
    "rev125i": ("occul_data/schinder2011/rev125i.csv",
                ["Cassini Rev 125 ingress, 27 January 2010 (Ls 5.8), 1.5 S planetocentric at 1 bar (Table 1).",
                 "Drawn to 160 mbar only. The figure draws no error bar on this profile."]),
}


@dataclass
class Reading:
    temperature: calibrate.Axis
    pressure: calibrate.Axis          #: mbar
    frame: tuple                      #: x0, y0, x1, y1 in page units
    curves: dict                      #: name to the polyline, page units
    profiles: dict                    #: name to (pressure mbar, temperature K), on `BIN_DEX` bins
    bars: list                        #: (pressure mbar, half length K, center K)
    bar_segments: list                #: (y, x start, x end), page units
    reading_error_K: float


def frame_of(paths):
    """The plot's frame: the two longest horizontal and the two longest vertical stroked segments."""
    horizontal = sorted(vector.segments(paths, "horizontal"), key=lambda s: s[2] - s[1])[-2:]
    vertical = sorted(vector.segments(paths, "vertical"), key=lambda s: s[2] - s[1])[-2:]
    ys = sorted(s[0] for s in horizontal)
    xs = sorted(s[0] for s in vertical)
    return xs[0], ys[0], xs[1], ys[1]


def read(pdf_path=PDF) -> Reading:
    paths = pdf.painted_paths(pdf_path, PAGE)
    x0, y0, x1, y1 = frame = frame_of(paths)
    t_ticks = vector.ticks(paths, "vertical", y0, length=LONG_TICK, tolerance=0.2)
    p_ticks = vector.ticks(paths, "horizontal", x0, length=LONG_TICK, tolerance=0.2)
    if t_ticks.size != TEMPERATURE_TICKS_K.size or p_ticks.size != len(PRESSURE_TICKS_MBAR):
        raise ValueError(f"found {t_ticks.size} temperature and {p_ticks.size} pressure ticks; the figure has "
                         f"{TEMPERATURE_TICKS_K.size} and {len(PRESSURE_TICKS_MBAR)}")
    temperature = calibrate.fit_axis(t_ticks, TEMPERATURE_TICKS_K)
    pressure = calibrate.fit_axis(p_ticks, PRESSURE_TICKS_MBAR, scale="log")

    curves, profiles = {}, {}
    for name, dash in PROFILES.items():
        found = vector.select(paths, operator="S", width=PROFILE_WIDTH, dash=dash, points=(50, 10**6),
                              tolerance=2e-3)
        if len(found) != 1:
            raise ValueError(f"{name}: {len(found)} paths with dash pattern {dash}; the figure has one")
        for piece in found[0].subpaths:
            step = np.diff(piece[:, 1])
            if np.any(step < 0.0) and np.any(step > 0.0):
                raise ValueError(f"{name}: the drawn curve is not single valued in pressure")
        line = vector.polyline(found[0])
        log_p = np.log10(pressure.value(line[:, 1]))
        rising = np.argsort(log_p, kind="stable")
        grid = np.arange(np.ceil(log_p.min() / BIN_DEX), np.floor(log_p.max() / BIN_DEX) + 1) * BIN_DEX
        curves[name] = line
        profiles[name] = (10.0 ** grid, temperature.value(np.interp(grid, log_p[rising], line[rising, 0])))

    bars, bar_segments = [], []
    target = curves[BAR_PROFILE]
    for y, start, end, path in vector.segments(vector.select(paths, operator="S", width=BAR_WIDTH, dash=()),
                                               "horizontal"):
        if not (x0 < start and end < x1 and y0 < y < y1):
            continue
        caps = [s for s in vector.segments(paths, "vertical")
                if s[1] < y < s[2] and min(abs(s[0] - start), abs(s[0] - end)) < 1e-2]
        if len(caps) != 2:
            continue
        on = vector.crossings(target, y, axis=1)
        if on.size == 0 or np.min(np.abs(on - 0.5 * (start + end))) > BAR_ON_PROFILE_WIDTHS * PROFILE_WIDTH:
            continue
        low, high = temperature.value([start, end])
        bars.append((float(pressure.value(y)), 0.5 * float(high - low), 0.5 * float(high + low)))
        bar_segments.append((y, start, end))
    order = np.argsort([b[0] for b in bars])
    return Reading(temperature, pressure, frame, curves, profiles, [bars[i] for i in order],
                   [bar_segments[i] for i in order], float(temperature.span(0.5 * PROFILE_WIDTH)))


def write(reading: Reading) -> list:
    out = []
    for name, (path, header) in OUTPUTS.items():
        p, T = reading.profiles[name]
        sigma = np.full(p.shape, np.nan)
        if name == BAR_PROFILE:
            for p_bar, half, _ in reading.bars:
                sigma[int(np.argmin(np.abs(np.log10(p / p_bar))))] = half
        out.append(write_table(path, header + _COMMON,
                               ["pressure_mbar", "temperature_K", "temperature_uncertainty_K"],
                               zip(p, T, sigma), [".5g", ".2f", number_or_blank(".3f")]))
    return out


def overlay(reading: Reading, pdf_path, out):
    from casspian.tools.figures.overlay import page_axes

    x0, y0, x1, y1 = reading.frame
    figure, axes = page_axes(pdf_path, PAGE, (x0 - 30, y0 - 25, x1 + 10, y1 + 10), dpi=600, scale=5.0)
    for (name, (p, T)), color in zip(reading.profiles.items(), ("tab:red", "tab:blue", "tab:green")):
        axes.plot(reading.temperature.position(T), reading.pressure.position(p), ".", ms=1.5, color=color,
                  label=name)
    for y, start, end in reading.bar_segments:
        axes.plot([start, end], [y, y], "|", ms=14, color="magenta")
    axes.legend(loc="lower left", fontsize=14, markerscale=8)
    figure.savefig(out, dpi=150)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pdf", default=PDF)
    args = parser.parse_args(argv)
    reading = read(args.pdf)
    for path, (name, (p, T)) in zip(write(reading), reading.profiles.items()):
        print(f"wrote {path}: {p.size} levels, {p.min():.3g} to {p.max():.4g} mbar")
    print(f"{len(reading.bars)} error bars on {BAR_PROFILE}; reading error {reading.reading_error_K:.3f} K")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
