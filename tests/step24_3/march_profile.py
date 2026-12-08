"""SPEC_24 section 11k item 4, report only: one hemisphere march of the fit under a profiler.

Run from the repository root: `python tests/step24_3/march_profile.py <run directory> <fit control file>`. The march
is `casspian-section`'s own, to the fit's delivered latitudes on the run's side of its anchor. Writes
`reports/step24_3/march_profile.txt`.
"""

import cProfile
import io
import pstats
import sys
import tomllib
from pathlib import Path

import numpy as np

from casspian.tools.section import section as section_tool


def main(argv) -> int:
    run = Path(argv[0])
    control = tomllib.loads(Path(argv[1]).read_bytes().decode("utf-8"))
    namelist = tomllib.loads((run / f"{run.name}.toml").read_bytes().decode("utf-8"))
    limit = float(namelist["target"]["latitude_planetocentric_deg"])
    anchor = float(control["radio"]["reference"]["latitude_planetocentric_deg"])
    step = float(control["stability"].get("latitude_step_deg", 2.5)) if len(argv) < 3 else float(argv[2])
    latitudes = np.arange(-abs(limit), abs(limit) + 1e-9, step)
    latitudes = latitudes[latitudes < anchor] if limit < 0 else latitudes[latitudes >= anchor]
    profiler = cProfile.Profile()
    profiler.runcall(section_tool.march, run / f"{run.name}.toml", latitudes)
    text = io.StringIO()
    text.write(f"{run}: {latitudes.size} latitudes, {latitudes[0]} to {latitudes[-1]} deg\n")
    pstats.Stats(profiler, stream=text).sort_stats("cumulative").print_stats(60)
    Path("reports/step24_3/march_profile.txt").write_bytes(text.getvalue().encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
