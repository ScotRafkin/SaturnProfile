"""SPEC_24 Step 3, section 11a item G: the wind term's change with the state, checked against the wind term itself.

No forward run: at `voyager_fit_4`'s final state the state is moved by a random step sized by the prior, the wind
term `a` is remade from the moved wind (`gradient.wind_term`), integrated along each target's path, and compared
with `WindTermChange.rows @ step`. What is left is the second order in the step and, at first order, the change of
gravity and of the surface with the wind, which the rows hold as `balance_weight` does: about 1e-3 of the term at
a point, more of a path's integral because the derivative's part nearly cancels along a path.
"""
import sys, time, warnings
from pathlib import Path
import numpy as np

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
from casspian.tools.estimation import driver  # noqa: E402
from casspian.tools.estimation.gradient import WindTermChange, wind_term, wind_term_parts  # noqa: E402


def path_mean(lat_wind, a, start, end):
    lo, hi = min(start, end), max(start, end)
    nodes = np.concatenate([[lo], lat_wind[(lat_wind > lo) & (lat_wind < hi)], [hi]])
    out = np.trapezoid(np.interp(nodes, lat_wind, a), np.radians(nodes))
    return out if end > start else -out


def main():
    problem = driver.read_control(ROOT / "fits/voyager_fit_4/voyager_fit_4.toml")
    kept = np.load(ROOT / "fits/voyager_fit_4/work_anchors/checkpoint.npz", allow_pickle=True)
    state = np.asarray(kept["state"], dtype="float64")
    basis = problem.basis
    levels = np.array([200.0, 1000.0, 1.0e4, 3.0e4, 1.0e5])
    wind = driver.wind_dataset(problem, state)
    t = time.time()
    parts = [wind_term_parts(wind, problem.gravity, problem.rotation, p) for p in levels]
    seconds = (time.time() - t) / levels.size
    change = WindTermChange.build(basis, problem.lat, levels, problem.pressure_out, parts)
    rng = np.random.default_rng(24)
    sd = np.sqrt(np.diag(problem.prior.covariance()))
    direction = rng.standard_normal(basis.total) * sd
    lines = [f"state {basis.total} ({basis.size} shear, {basis.n_ref} reference wind); wind_term_parts {seconds:.2f} s a level",
             "target, step (prior sd), max |change of int a dphi|, max |change - rows @ step|, ratio"]
    worst = {}
    for scale in (1.0, 0.1, 0.01):
        step = scale * direction
        moved = driver.wind_dataset(problem, state + step)
        for target in problem.radio.targets:
            a0 = np.array([path_mean(problem.lat, v[0], problem.radio.anchor_latitude_deg, target.latitude_deg) for v in parts])
            a1 = np.array([path_mean(problem.lat, wind_term(moved, problem.gravity, problem.rotation, p),
                                     problem.radio.anchor_latitude_deg, target.latitude_deg) for p in levels])
            linear = change.rows(basis, problem.radio.anchor_latitude_deg, target.latitude_deg) @ step
            left = np.max(np.abs(a1 - a0 - linear))
            worst[(target.name, scale)] = left / np.max(np.abs(a1 - a0))
            lines.append(f"{target.name}, {scale:g}, {np.max(np.abs(a1 - a0)):.3e}, {left:.3e}, {worst[(target.name, scale)]:.2e}")
    ok = all(v < 0.05 for v in worst.values())
    lines.append(("PASS" if ok else "FAIL") + ": the remainder is under 5 percent of the change at every step")
    out = ROOT / "reports/step24_3"
    out.mkdir(parents=True, exist_ok=True)
    (out / "wind_term_algebra.log").write_bytes(("\n".join(lines) + "\n").encode())
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
