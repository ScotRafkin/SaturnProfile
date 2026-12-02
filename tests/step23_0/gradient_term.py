"""SPEC_23 Step 0, beside item 6: how much the temperature gradient rows see a change of the reference wind.

Run from the repository root: `python tests/step23_0/gradient_term.py`. The gradient rows' operator is
`(d ln T / dphi)_p = w s + a`, with `a = -(2 Omega_abs cos(phi) / g)(du/dphi)_p` (`gradient.wind_term`): `a` holds the
wind's own latitude derivative, so a change of the reference wind enters it at first order, with no column in `H`.
Sized here for the same changes as `reference_wind_runs.py`, against each row's error. No code is changed. Writes
`reports/step23_0/gradient_term.log`.
"""

import sys
import tomllib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reference_wind_runs import CASES  # noqa: E402

from casspian.tools.wind.estimation import driver  # noqa: E402
from casspian.tools.wind.estimation.gradient import read_levels, wind_term  # noqa: E402

HERE = Path("reports/step23_0")
CONTROL = Path("fits/voyager_fit_3/voyager_fit_3.toml")


def main() -> int:
    out = []

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    with open(CONTROL, "rb") as handle:
        c = tomllib.load(handle)
    base = Path("forward") / c["base"]["run"] / "inputs"
    gravity = driver._read(base / f"{c['base']['run']}_gravity.nc", "gravity")
    rotation = driver._read(base / f"{c['base']['run']}_rotation.nc", "rotation")
    wind = driver._read(Path("fits/voyager_fit_3/voyager_fit_3_wind.nc"), "wind")
    lat_c = np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")
    lat_g = np.asarray(wind["latitude_planetographic_deg"].values, dtype="float64")
    g = c["gradient"]
    table = np.genfromtxt(g["data"], delimiter=",", names=True)
    levels = read_levels(table, {int(k): float(v) for k, v in g["levels_Pa"].items()}, lat_c, lat_g, g["sample_deg"], g["gap_deg"])
    say("SPEC_23 Step 0: the gradient rows and the reference wind. The change of the rows' wind term `a` for a change of the "
        "reference wind, the shear held, over each row's error (the fit's standard error of the gradient)")
    for name, make in CASES.items():
        other = wind.copy(deep=True)
        delta = np.where(np.abs(lat_c) >= 90.0, 0.0, make(lat_c))
        other["u_total_ms"].values[...] = other["u_total_ms"].values + delta[:, None]
        parts = []
        for level in levels:
            da = (wind_term(other, gravity, rotation, level.pressure_Pa) - wind_term(wind, gravity, rotation, level.pressure_Pa))[level.indices]
            z = da / level.sigma
            k = int(np.argmax(np.abs(z)))
            parts.append(f"{level.name}: largest {np.max(np.abs(z)):.2f} of the row's error at {lat_g[level.indices][k]:+.1f} "
                         f"({lat_c[level.indices][k]:+.1f}), {da[k] * level.temperature_K[k] * np.pi / 180:+.4f} K/deg against "
                         f"{level.sigma[k] * level.temperature_K[k] * np.pi / 180:.4f}; RMS {np.sqrt(np.mean(z ** 2)):.3f} over {z.size} rows")
        say(f"  {name}:")
        for part in parts:
            say(f"    {part}")
    (HERE / "gradient_term.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
