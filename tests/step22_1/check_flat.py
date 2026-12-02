"""SPEC_22 Step 1: the reference withheld (`solver.leave_out_shared`) against the factor that stands for a flat prior.
Run from the repository root after the acceptance script, whose final.pkl it reads."""
import pickle
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from casspian.tools.wind.estimation import driver, solver
from casspian.tools.wind.estimation.gradient import Systematic


def main():
    kept = pickle.load(open("reports/step22_1/final.pkl", "rb"))
    problem = driver.read_control(Path("fits/voyager_fit_2/voyager_fit_2.toml"))
    problem.gradients.systematic = {k: Systematic(v, problem.systematic_length_deg, problem.systematic_form)
                                    for k, v in kept["sizes"].items() if v > 0.0}
    problem.radio.layer_block(kept["delivered"], problem.pressure)
    fit = SimpleNamespace(state=kept["state"], final=SimpleNamespace(blocks=kept["blocks"], shared=kept["shared"],
                                                                     reference_term=problem.radio.reference_term))
    used = solver.FLAT
    out = {}
    for factor in (1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6):
        solver.FLAT = factor
        out[factor] = driver.level_offset(problem, fit, withheld=problem.radio.reference.name)
    solver.FLAT = used
    base = out[used]
    for factor, level in out.items():
        print(f"factor {factor:g}: the offset with the reference withheld, largest |difference| from the factor {used:g} "
              f"{np.max(np.abs(level['level_offset_K'] - base['level_offset_K'])):.2e} K; its sd "
              f"{np.max(np.abs(np.sqrt(np.diag(level['covariance_K2'])) - np.sqrt(np.diag(base['covariance_K2'])))):.2e} K")
    sd = np.sqrt(np.diag(base["covariance_K2"]))
    print(f"at the factor {used:g}: the offset {base['level_offset_K'].min():.2f} to {base['level_offset_K'].max():.2f} K, sd {sd.min():.2f} to {sd.max():.2f} K")


if __name__ == "__main__":
    main()
