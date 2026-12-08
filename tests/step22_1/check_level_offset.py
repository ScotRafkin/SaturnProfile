"""SPEC_22 Step 1: `driver.level_offset` on Step 0's linearization against Step 0's own figures. Run from the root."""
import json
import pickle
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from casspian.tools.estimation import driver
from casspian.tools.estimation.gradient import Systematic


def main():
    kept = pickle.load(open("reports/step22_0/linearization.pkl", "rb"))
    step0 = json.load(open("reports/step22_0/sizing.json"))
    problem = driver.read_control(Path("fits/voyager_fit_2/voyager_fit_2.toml"))
    # The sizes by the levels' order: each dataset has its own length and form, and a group's label is its data
    # file's stem (SPEC_24 section 5; restated at SPEC_24 Step 3, values unchanged).
    problem.gradients.size(dict(zip([v.name for v in problem.gradients.levels], kept["iris_systematic"].values())))
    problem.radio.layer_block(kept["delivered"], problem.pressure)
    assert np.array_equal(problem.radio.shared, kept["shared"])
    final = SimpleNamespace(blocks=kept["blocks"], shared=kept["shared"], reference_term=problem.radio.reference_term)
    fit = SimpleNamespace(state=kept["state"], final=final)
    level = driver.level_offset(problem, fit)
    old = np.array(step0["C"]["C_K"])
    sd = np.sqrt(np.diag(level["covariance_K2"]))
    print(f"{level['level_offset_K'].size} layers; against Step 0's C times the layer's temperature: offset, largest |difference| "
          f"{np.max(np.abs(level['level_offset_K'] - old)):.2e} K; sd {np.max(np.abs(sd - np.array(step0['C']['posterior_sd_K']))):.2e} K")
    for name in [problem.radio.reference.name] + [t.name for t in problem.radio.targets]:
        out = driver.level_offset(problem, fit, withheld=name)
        d = out["level_offset_K"] - level["level_offset_K"]
        print(f"withheld {name}: offset moves by at most {np.max(np.abs(d)):.2f} K, sd {np.sqrt(np.diag(out['covariance_K2'])).min():.2f} to "
              f"{np.sqrt(np.diag(out['covariance_K2'])).max():.2f} K")


if __name__ == "__main__":
    main()
