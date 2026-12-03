"""SPEC_R2 Step 1, the two runs acceptance 3 and 5 need. Run from the repository root:

    python tests/stepR2_1/runs_stepR2_1.py

* `forward/stepR2_1_lindal_check`: Lindal's full-resolution single-anchor run of hypothesis 4
  (`lindal_voyager_fit_2`) made again by the code as it now is. Its two control files are copied with the name
  changed and nothing else, not by `casspian-new-run` (REVIEW_R2_step0 ruling 1), so its namelist names no reading
  and it is read linearly, as the registered run was.
* `forward/stepR2_1_new`: the same run made by `casspian-new-run`, whose namelist therefore carries the spline.
"""

import shutil
import subprocess
from pathlib import Path

from casspian.tools.run import new_run

BASE = Path("forward/lindal_voyager_fit_2")


def build(name):
    for command in (["casspian-run-inputs", f"forward/{name}/{name}_build.toml"], ["casspian-forward", f"forward/{name}/{name}.toml"]):
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f"{name}: {done.stderr[-2000:]}")
    print(f"ran {name}", flush=True)


if __name__ == "__main__":
    for name in ("stepR2_1_lindal_check", "stepR2_1_new"):
        if (Path("forward") / name).exists():
            shutil.rmtree(Path("forward") / name)
    name = "stepR2_1_lindal_check"
    (Path("forward") / name).mkdir()
    for kind in ("_build.toml", ".toml"):
        text = (BASE / f"{BASE.name}{kind}").read_bytes().decode("utf-8")
        (Path("forward") / name / f"{name}{kind}").write_bytes(new_run.renamed(text, BASE.name, name).encode("utf-8"))
    build(name)
    new_run.new_run("stepR2_1_new", BASE)
    build("stepR2_1_new")
