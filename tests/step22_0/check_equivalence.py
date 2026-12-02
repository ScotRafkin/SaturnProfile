"""SPEC_22 Step 0: where the shared anchor term departs from a common level per layer. Run from the repository root."""
import pickle, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import size_step22_0 as s0
from casspian.tools.wind.estimation import driver, solver
from casspian.tools.wind.estimation.radio import layer_mean


def main():
    kept = pickle.load(open(s0.OUT / "linearization.pkl", "rb"))
    problem = driver.read_control(s0.CONTROL)
    radio = s0.Radio(problem, kept["delivered"])
    weighted, innovation = kept["weighted"], kept["innovation"]
    aug = s0.Augmented(problem, radio, weighted, innovation, kept["shared"])
    m = radio.m
    P = aug.P[:m]
    layered = P @ aug.R_ref @ P.T
    shared = kept["shared"]
    d = layered - shared
    scale = np.sqrt(np.outer(np.diag(shared), np.diag(shared)))
    print(f"shared term against P R_ref P^T: largest |difference| {np.abs(d).max():.3e}, relative to the diagonal's scale {np.abs(d / scale).max():.3f}")
    for name, s in radio.sets.items():
        dl = np.log(s["p"] / s["labels"])
        k = int(np.argmax(np.abs(dl)))
        print(f"{name}: ln(p / label) largest {dl[k]:+.2e} at label {s['labels'][k] / 100:.3f} mbar; at 1000, 100, 10, 1 mbar "
              + " ".join(f"{np.interp(np.log(q), np.log(s['labels']), dl):+.2e}" for q in (1e5, 1e4, 1e3, 1e2)))
        rows = aug.rows[name]
        rel = np.abs(np.diag(d)[rows] / np.diag(shared)[rows])
        pc = np.exp(0.5 * (radio.edges[s["layers"]] + radio.edges[s["layers"] + 1]))
        print(f"   the diagonal's relative difference: largest {rel.max():.3f} at {pc[int(np.argmax(rel))] / 100:.2f} mbar; median {np.median(rel):.4f}")
    # The same solve with the shared term replaced by the layered one: is the whole difference this?
    R = weighted.R.copy()
    R[:m, :m] += layered - shared
    alt = solver.solve(problem.prior, weighted.H, R, innovation)
    flat = aug.solve(s0.FLAT)
    base = solver.solve(problem.prior, weighted.H, weighted.R, innovation)
    print(f"wind, largest |change|: layered shared term against the fit's {np.abs(s0.wind_change(problem, alt.state - base.state)).max():.3f} m/s; "
          f"C in the state (flat) against the layered shared term {np.abs(s0.wind_change(problem, flat['x'] - alt.state)).max():.3e} m/s")
    dT = {t: float(np.max(np.abs((weighted.H[aug.rows[t]] @ (alt.state - base.state)) * np.exp(radio.sets[t]["y"])))) for t in aug.rows}
    print(f"delivered layer-mean T, largest |change|, layered against the fit's: {dT}")
    du = s0.wind_change(problem, alt.state - base.state)
    i, j = np.unravel_index(np.argmax(np.abs(du)), du.shape)
    own = problem.pressure_out[problem.pressure_out >= problem.pressure.min() * (1 - 1e-12)]
    print(f"the largest wind change is at planetocentric {problem.lat[i]:.1f} deg, {own[j] / 100:.3f} mbar; between 1 mbar and 1.3 bar "
          f"{np.abs(du[:, (own >= 100) & (own <= 1.3e5)]).max():.3f} m/s; posterior sd there (file) see the wind file")
    # which rows: reference levels against the layers
    W_ref, cov = layer_mean(np.log(radio.ap), radio.edges)
    for name, s in radio.sets.items():
        Wl, covl = layer_mean(np.log(s["labels"]), radio.edges)
        print(f"{name}: layers kept {s['layers'].size}; W over delivered p against W over labels, largest |difference| "
              f"{np.abs(s['W'] - Wl[s['layers']]).max():.3f}; delivered levels {s['p'].size}, reference levels {radio.ap.size}")


if __name__ == "__main__":
    main()
