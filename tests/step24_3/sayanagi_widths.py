"""SPEC_24 section 11f item 3 and REVIEW_24_widths_stop (the Step 1 addendum, reported with Step 3): Sayanagi's
table made again with the general width rule on the map's vector fills, every row whose error changed, and the
widths drawn over Fig. 14b.

Two tables before: the one committed at Step 2's acceptance (`ACCEPTED`, read from git: the old rule on the
rendered page), and the one of REPORT_24_widths (`RENDERED`, a copy kept beside this script's output: the general
rule on the rendered page). Run from the repository root; writes the table and its property file,
`reports/step24_3/sayanagi_widths.csv` and `.log`, and `reports/figures/step24_3_sayanagi2013_fig14b_widths.png`.
"""

import subprocess
import time
from pathlib import Path

import numpy as np

from casspian.tools.sayanagi2013 import cloud_table as ct

ACCEPTED = "83c076c"
OUT = Path("reports/step24_3")
RENDERED = OUT / "table_rendered_page.csv"
FIGURE = Path("reports/figures/step24_3_sayanagi2013_fig14b_widths.png")


def table(text):
    """`{planetographic latitude: (wind, error)}` of a wind table's text."""
    body = [line for line in text.splitlines() if line and not line.startswith("#")][1:]
    return {round(float(a), 3): (float(b), float(c)) for a, b, c in (line.split(",") for line in body)}


def main():
    started = time.time()
    accepted = table(subprocess.run(["git", "show", f"{ACCEPTED}:{ct.OUTPUT}"], capture_output=True, check=True).stdout.decode("utf-8"))
    rendered = table(RENDERED.read_text(encoding="utf-8"))
    reading = ct.read()
    ct.write(reading)
    ct.overlay(reading, ct.PDF, FIGURE)
    made = table(Path(ct.OUTPUT).read_text(encoding="utf-8"))
    flattening = 1.0 - ct.POLAR_RADIUS_KM / ct.EQUATORIAL_RADIUS_KM
    graphic = np.round(np.degrees(ct.planetographic_from_ellipsoid(np.radians(reading.latitude_deg), flattening)), 3)
    kept = reading.kept
    nan = (np.nan, np.nan)
    rows = ["latitude_planetographic_deg,latitude_planetocentric_deg,u_ms,u_rms_accepted_ms,u_rms_rendered_ms,u_rms_ms,sides_at_half_depth"]
    changed = []
    for g, c, u, sides in zip(graphic, reading.latitude_deg, reading.u_ms, reading.sides):
        a, r, m = accepted.get(g, nan)[1], rendered.get(g, nan)[1], made.get(g, nan)[1]
        rows.append(f"{g:.3f},{c:.1f},{u:.1f},{a:.1f},{r:.1f},{m:.1f},{sides:.0f}")
        if not (r == m or (np.isnan(r) and np.isnan(m))):
            changed.append((c, a, r, m, sides))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "sayanagi_widths.csv").write_bytes("\n".join(rows).encode("utf-8"))
    error = np.array([made[g][1] for g in graphic[kept]])
    step = np.array([abs(m - r) for c, a, r, m, s in changed if np.isfinite(r) and np.isfinite(m)])
    near = (reading.latitude_deg[kept] >= 39.4) & (reading.latitude_deg[kept] <= 42.1)
    edge = (reading.latitude_deg <= 16.01) | (reading.latitude_deg >= 68.99)
    offset = np.abs(reading.minimum_ms[kept] - reading.u_ms[kept])
    lines = [f"rows: accepted {len(accepted)}, rendered page with the general rule {len(rendered)}, vector fills {len(made)}; "
             f"no width at (planetocentric): " + (", ".join(f"{v:.1f}" for v in reading.latitude_deg[~kept]) or "none"),
             f"wind equal to the accepted table at every shared row: {all(made[g][0] == accepted[g][0] for g in made if g in accepted)}",
             *(f"error, {name}: median {np.median(v):.1f} m/s, {v.min():.1f} to {v.max():.1f}"
               for name, v in (("accepted", np.array([e for _, e in accepted.values()])),
                               ("rendered", np.array([e for _, e in rendered.values()])), ("vector fills", error))),
             f"sides at half depth: both {int((reading.sides[kept] == 2).sum())}, one {int((reading.sides[kept] == 1).sum())}",
             f"trough's minimum against the table's speed: median {np.median(offset):.1f} m/s, largest {offset.max():.1f}",
             "from 39.5 to 42 N (planetocentric): " + ", ".join(f"{v:.1f}" for v in error[near]) + " m/s",
             "rows within a long tick of the frame (planetocentric, accepted, rendered, vector, sides): "
             + "; ".join(f"{c:.1f}: {accepted.get(g, nan)[1]:.1f}, {rendered.get(g, nan)[1]:.1f}, {made.get(g, nan)[1]:.1f}, {s:.0f}"
                         for g, c, s in zip(graphic[edge], reading.latitude_deg[edge], reading.sides[edge])),
             f"{len(changed)} rows whose error changed against the rendered-page table; of those with a row in both, "
             f"the change has median {np.median(step):.1f} m/s, {int((step > 1.0).sum())} above 1 m/s, largest {step.max():.1f}",
             "  planetocentric  accepted  rendered  vector  sides"]
    lines += [f"  {c:5.1f}  {a:5.1f}  {r:5.1f} -> {m:5.1f}  {s:.0f}" for c, a, r, m, s in changed]
    lines.append(f"elapsed {time.time() - started:.0f} s")
    (OUT / "sayanagi_widths.log").write_bytes("\n".join(lines).encode("utf-8"))
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
