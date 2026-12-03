"""SPEC_R2 Step 1 acceptance (v0.4 section 3): the tools named for what they are. Run from the repository root after
the regression's chunks (`tests/run_regression.sh`, kept as `reports/regression/regression_R2_chunk*.txt`),
`tests/stepR2_1/fit4_unchanged.py` (make, make, compare) and `tests/stepR2_1/runs_stepR2_1.py`:

    python tests/stepR2_1/accept_stepR2_1.py

It builds nothing. It reads the regression's logs, the equality log, the two runs and the tree, and writes
`reports/stepR2_1/acceptance.log`.
"""

from __future__ import annotations

import compileall
import importlib
import pkgutil
import re
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_2"))
import accept_step22_2 as base  # noqa: E402

HERE = Path("reports/stepR2_1")
REGRESSION = Path("reports/regression")
say, record, run_profile = base.say, base.record, base.run_profile
#: What names an old path: the retired package, and the two modules that left `tools/lindal/`.
OLD = re.compile(r"tools[./]wind\b|tools[./]lindal[./](iris_temperatures|lindal_wind)\b"
                 r"|tools\.lindal import [^\n]*\b(iris_temperatures|lindal_wind)\b")


def main() -> int:
    say("SPEC_R2 Step 1 acceptance: the moves, and casspian-new-run writing the spline")
    say()

    # ---- 1. the full regression ----------------------------------------------------------------------------
    reference = {}
    for line in Path("tests/run_regression.sh").read_text(encoding="utf-8").split('SUITES="')[1].split('"')[0].splitlines():
        if len(line.split()) == 2:
            reference[line.split()[0]] = int(line.split()[1])
    seen, restored, logs = {}, [], sorted(REGRESSION.glob("regression_R2_*.txt"), key=lambda p: p.stat().st_mtime)
    for log in logs:
        for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
            found = re.match(r"\s*(MISMATCH)?\s*(\S+) of (\S+) checks pass, reference (\d+), (\d+) s\s+<- (\S+)", line)
            if found:
                seen[found.group(6)] = (found.group(2), found.group(3), int(found.group(4)), int(found.group(5)), log.name)
            if "restored" in line:
                restored.append(line.rstrip().endswith("yes"))
    good = {s for s, (k, n, ref, _, _) in seen.items() if k == n == str(ref) == str(reference.get(s))}
    lines = [f"{len(logs)} logs: " + ", ".join(log.name for log in logs),
             f"{len(good)} of {len(reference)} suites at their reference counts; time {sum(v[3] for v in seen.values())} s",
             "not at its count or not run: " + (", ".join(sorted(set(reference) - good)) or "none"),
             f"the registered kind N and the closure and transfer files restored after every chunk: "
             f"{sum(restored)} of {len(restored)} statements say equal"]
    lines += [f"    {s}: {seen[s][0]} of {seen[s][1]}, reference {seen[s][2]}, {seen[s][3]} s ({seen[s][4]})" for s in reference if s in seen]
    record(1, "the full regression, every suite of the driver at its reference count",
           good == set(reference) and all(restored) and bool(restored), "\n".join(lines))

    # ---- 2. voyager_fit_4 unchanged ------------------------------------------------------------------------
    unchanged = (HERE / "fit4_unchanged.log").read_text(encoding="utf-8").strip().splitlines()
    record(2, "voyager_fit_4 unchanged: one linearization at its final state and its solve, every array equal in every value "
              "under the code before and after", unchanged[-1] == "every array equal: yes", "\n".join(unchanged))

    # ---- 3. Lindal --------------------------------------------------------------------------------------------
    before = dict(line.split()[::-1] for line in Path("reports/step22_1/lindal_md5_before.txt").read_text().splitlines())
    now = subprocess.run("md5sum occul_data/lindal/lindal_*.nc occul_data/lindal/lindal_*.toml occul_data/lindal/lindal_temperature_uncertainty.csv",
                         shell=True, capture_output=True, text=True).stdout
    after = dict(line.split()[::-1] for line in now.splitlines())
    changed = [k for k in before if after.get(k) != before[k]]
    status = subprocess.run(["git", "status", "--short", "occul_data"], capture_output=True, text=True).stdout.strip()
    again, was = run_profile("stepR2_1_lindal_check"), run_profile("lindal_voyager_fit_2")
    same = again["p"].size == was["p"].size and bool(np.array_equal(again["T"], was["T"])) and bool(np.array_equal(again["p"], was["p"]))
    check_text = Path("forward/stepR2_1_lindal_check/stepR2_1_lindal_check.toml").read_text(encoding="utf-8")
    record(3, "Lindal's registered files unchanged, and his single-anchor run made again equal",
           not changed and not status and same and "wind" not in tomllib.loads(check_text),
           f"{len(before)} registered Lindal files by md5, before SPEC_22 and now: {len(changed)} changed; git status of occul_data/: "
           f"{status or 'clean'}\nhis full-resolution single-anchor run of hypothesis 4 (lindal_voyager_fit_2) made again "
           f"({again['made']}), its control files copied without casspian-new-run and naming no reading: {again['p'].size} levels, T "
           f"and p equal in every value: {same}")

    # ---- 4. every command starts ---------------------------------------------------------------------------
    with open("pyproject.toml", "rb") as handle:
        scripts = tomllib.load(handle)["project"]["scripts"]
    failed = [name for name in scripts if subprocess.run([name, "--help"], capture_output=True).returncode != 0]
    record(4, "every command starts (--help) after the reinstall", not failed,
           f"{len(scripts)} commands in pyproject.toml, each run with --help: {len(scripts) - len(failed)} start"
           + (f"; failed: {failed}" if failed else "") + "\nthe four whose module moved: "
           + ", ".join(f"{k} = {v}" for k, v in scripts.items() if re.search(r"voyager_clouds|tools\.shear|tools\.estimation", v)))

    # ---- 5. the reading ------------------------------------------------------------------------------------
    new_text = Path("forward/stepR2_1_new/stepR2_1_new.toml").read_text(encoding="utf-8")
    reading = tomllib.loads(new_text).get("wind", {}).get("vertical_reading")
    new = run_profile("stepR2_1_new")
    d = np.interp(np.log(was["p"]), np.log(new["p"]), new["T"]) - was["T"]
    record(5, "a new run made by casspian-new-run carries the spline reading; a run without the key gives the linear answer it gave",
           reading == "spline" and same and float(np.max(np.abs(d))) > 0.0,
           f"forward/stepR2_1_new, made by casspian-new-run from lindal_voyager_fit_2: [wind] vertical_reading = {reading!r}; its "
           f"delivered T against the registered run's, largest |difference| {np.max(np.abs(d)):.3f} K at "
           f"{was['p'][np.argmax(np.abs(d))] / 100:.1f} mbar: the key is read\n"
           f"the run without the key (check 3): equal to the registered run in every value: {same}")

    # ---- 6. tools/wind/ is gone ----------------------------------------------------------------------------
    files = [p for root in ("src", "tests", "data_static") for p in Path(root).rglob("*.py")] + [Path("pyproject.toml")]
    # Two files name an old path on purpose and are left out of the search: this one (the pattern above) and the
    # equality test, which imports the driver from the old path when it runs under the code before the moves.
    own = {Path("tests/stepR2_1/accept_stepR2_1.py"), Path("tests/stepR2_1/fit4_unchanged.py")}
    files = [p for p in files if p not in own]
    naming = [str(p) for p in files if OLD.search(p.read_text(encoding="utf-8", errors="replace"))]
    compiled = all(bool(compileall.compile_dir(root, quiet=2)) for root in ("src", "tests", "data_static"))
    import casspian.tools as tools
    modules, broken = [], []
    for module in pkgutil.walk_packages(tools.__path__, "casspian.tools."):
        modules.append(module.name)
        try:
            importlib.import_module(module.name)
        except Exception as error:  # noqa: BLE001
            broken.append(f"{module.name}: {error!r}")
    tracked = subprocess.run(["git", "ls-files", "src/casspian/tools/wind", "src/casspian/tools/lindal/lindal_wind.py",
                              "src/casspian/tools/lindal/iris_temperatures.py"], capture_output=True, text=True).stdout.split()
    present = sorted(p.name for p in Path("src/casspian/tools").iterdir() if p.is_dir() and p.name != "__pycache__")
    record(6, "tools/wind/ is gone and nothing imports from it; every file under tests/ compiles and names no old path; every "
              "module under casspian.tools imports",
           not Path("src/casspian/tools/wind").exists() and not tracked and not naming and compiled and not broken,
           f"src/casspian/tools/wind exists: {Path('src/casspian/tools/wind').exists()}; old paths still tracked: {tracked or 'none'}\n"
           f"the tool directories: {', '.join(present)}\n"
           f"{len(files)} files under src/, tests/, data_static/ and pyproject.toml searched for an old path: "
           f"{len(naming)} name one" + (f": {naming}" if naming else "") + "\n(left out, naming one on purpose: this script's "
           "pattern, and tests/stepR2_1/fit4_unchanged.py, which imports the driver from the old path under the code before "
           f"the moves)\nevery .py file compiles: {compiled}\n"
           f"{len(modules)} modules under casspian.tools imported: {len(modules) - len(broken)} import" + (f"; {broken}" if broken else ""))

    say()
    bounded = [(n, p) for n, p in base.results if p is not None]
    say(f"{sum(1 for _, p in bounded if p)} of {len(bounded)} checks pass" + (
        "" if all(p for _, p in bounded) else "; failed: " + ", ".join(str(n) for n, p in bounded if not p)))
    (HERE / "acceptance.log").write_bytes(("\n".join(base.LINES) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
