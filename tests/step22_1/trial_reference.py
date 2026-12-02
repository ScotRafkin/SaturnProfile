"""SPEC_22 Step 1, a trial before the fit's rerun: the level file and the derived reference from Step 0's
linearization, under reports/step22_1/trial/. Run from the repository root."""
import pickle
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr

from casspian.tools.wind.estimation import driver, reference
from casspian.tools.wind.estimation.gradient import Systematic

TRIAL = Path("reports/step22_1/trial").resolve()


def main():
    kept = pickle.load(open("reports/step22_0/linearization.pkl", "rb"))
    problem = driver.read_control(Path("fits/voyager_fit_2/voyager_fit_2.toml"))
    problem.gradients.systematic = {k: Systematic(v, problem.systematic_length_deg, problem.systematic_form)
                                    for k, v in kept["iris_systematic"].items() if v > 0.0}
    problem.radio.layer_block(kept["delivered"], problem.pressure)
    final = SimpleNamespace(blocks=kept["blocks"], shared=kept["shared"], reference_term=problem.radio.reference_term)
    fit = SimpleNamespace(state=kept["state"], final=final)
    shutil.rmtree(TRIAL, ignore_errors=True)
    TRIAL.mkdir(parents=True)
    problem.directory = TRIAL
    level = driver.write_level(problem, fit)
    print("wrote", level)
    for offset, suffix in ((True, "reference"), (False, "smoothed")):
        out = reference.build(level, "occul_data/lindal/lindal_reduction.toml", offset=offset, suffix=suffix)
        margin = out["stability"]["margin"]
        print(suffix, {k: v.name for k, v in out["paths"].items()}, f"{out['pressure_Pa'].size} levels; smallest margin {margin.min():.4f} at "
              f"{out['stability']['pressure_top_Pa'][int(np.argmin(margin))] / 100:.1f} mbar")
        n = xr.open_dataset(out["paths"]["refractivity"])
        print("  kind N:", dict(n.sizes), "latitude", float(n["latitude_planetocentric_deg"]))


if __name__ == "__main__":
    main()
