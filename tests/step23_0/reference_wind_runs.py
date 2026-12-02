"""SPEC_23 Step 0, items 6 and 8: how much the temperature rows see a change of the reference wind, by forward runs,
and what a pass of the fit costs at the tabulation the spline reading asks for.

Run from the repository root: `python tests/step23_0/reference_wind_runs.py`. No code of the package is changed.
`voyager_fit_3`'s final state (`reports/step22_2/fit.pkl`) gives its wind as a pass makes it; the reference wind is
then changed, with the shear held, and the three targets' runs made again from the fit's own anchor at 2 points per
layer with `vertical_reading = "spline"` written into each run's namelist. The differences in layer mean temperature
are what the radio rows would see. A pass is timed as the driver makes one now (`driver.linearize` and
`driver.settle`, the linear reading, 2 points per layer). Runs under `reports/step23_0/work_runs`; writes
`reports/step23_0/reference_wind_runs.log` and `reference_wind_runs.json`.
"""

import json
import pickle
import shutil
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casspian.tools.wind.estimation import driver

HERE = Path("reports/step23_0")
CONTROL = Path("fits/voyager_fit_3/voyager_fit_3.toml")
POINTS = 2      # what the tabulation rule picks with the spline at 0.2 K (REPORT_22_step2c section 4)
TOP_Pa = 100.0


def bump(lat, center, width):
    return np.exp(-0.5 * ((lat - center) / width) ** 2)


#: The changes of the reference wind, m/s against planetocentric latitude; the poles stay at zero.
CASES = {
    "uniform, 10 m/s at every latitude": lambda lat: np.full(lat.shape, 10.0),
    "a jet of 10 m/s at the equator, 3 deg wide (sd)": lambda lat: 10.0 * bump(lat, 0.0, 3.0),
    "a jet of 10 m/s at 45 S, 3 deg wide (sd)": lambda lat: 10.0 * bump(lat, -45.0, 3.0),
    "a jet of 50 m/s in the ring shadow, 5 S, 3 deg wide (sd)": lambda lat: 50.0 * bump(lat, -5.0, 3.0),
}


def changed(problem, wind, delta):
    out = wind.copy(deep=True)
    delta = np.where(np.abs(problem.lat) >= 90.0, 0.0, delta)
    out["u_reference_ms"].values[...] = out["u_reference_ms"].values + delta
    out["u_total_ms"].values[...] = out["u_total_ms"].values + delta[:, None]
    return out


def submit(problem, wind, work, pool, tag):
    """The targets' runs under `wind` from the fit's anchor, each namelist given the spline reading."""
    anchor = problem.tabulation.anchors[POINTS]
    jobs = []
    for i, target in enumerate(problem.radio.targets):
        namelist = driver.copy_run(target.run, f"step23_0_{tag}_{i}", wind, work, problem.root, anchor)
        text = namelist.read_text(encoding="utf-8")
        assert text.count("\n[target]") == 1 and "[wind]" not in text
        namelist.write_bytes(text.replace("\n[target]", '\n[wind]\nvertical_reading = "spline"\n\n[target]').encode("utf-8"))
        jobs.append(pool.submit(driver._run_job, namelist))
    return jobs


def main() -> int:
    out, summary = [], {}

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    HERE.mkdir(parents=True, exist_ok=True)
    kept = pickle.load(open("reports/step22_2/fit.pkl", "rb"))
    problem = driver.read_control(CONTROL)
    problem.tabulation.points = POINTS
    state = kept["state"]
    wind = driver.wind_dataset(problem, state)
    work = (HERE / "work_runs").resolve()
    shutil.rmtree(work, ignore_errors=True)
    nodes = np.sort(problem.pressure)
    centers = np.sqrt(nodes[:-1] * nodes[1:])
    names = [t.name for t in problem.radio.targets]
    say("SPEC_23 Step 0, items 6 and 8")
    say()
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        driver.ensure_anchors(problem, pool, (POINTS,))
        gather = lambda jobs: driver.layer_means(problem, {n: driver.tree(j.result()) for n, j in zip(names, jobs)})
        start = time.time()
        base = gather(submit(problem, wind, work, pool, "base"))
        runs_s = time.time() - start
        say(f"Item 8. The three targets' runs at {POINTS} points per layer with the spline reading, started together on "
            f"{driver.WORKERS} workers: {runs_s:.0f} s")
        say()
        say(f"Item 6. The change in delivered layer mean temperature for a change of the reference wind, the shear held "
            f"(voyager_fit_3's final state; runs at {POINTS} points per layer, the spline reading)")
        started = {name: submit(problem, changed(problem, wind, make(problem.lat)), work, pool, f"case{k}")
                   for k, (name, make) in enumerate(CASES.items())}
        summary["cases"] = {}
        for name, jobs in started.items():
            means = gather(jobs)
            summary["cases"][name] = {}
            parts = []
            for target in names:
                d = means[target] - base[target]
                good = np.isfinite(d)
                band = good & (centers >= TOP_Pa)
                k = int(np.nanargmax(np.where(band, np.abs(d), np.nan)))
                summary["cases"][name][target] = {"largest_to_1mbar_K": float(np.max(np.abs(d[band]))),
                                                  "at_Pa": float(centers[k]), "largest_all_K": float(np.max(np.abs(d[good]))),
                                                  "rms_to_1mbar_K": float(np.sqrt(np.mean(d[band] ** 2)))}
                parts.append(f"{target} largest {np.max(np.abs(d[band])):.4f} K at {centers[k] / 100:.0f} mbar (RMS "
                             f"{np.sqrt(np.mean(d[band] ** 2)):.4f} K; over all layers {np.max(np.abs(d[good])):.4f} K)")
            say(f"  {name}:")
            for part in parts:
                say(f"    {part}")
        say("  the linear operator's part: the radio rows' H has one column per shear coefficient and none for the reference "
            "wind, so it predicts zero for each of these; the balance weight is remade from the pass's wind at every pass, so "
            "the runs above are what a pass sees")

        # A pass as the driver makes one now, at the same tabulation: the runs, the product's reference, the section's
        # two marches, the weights, the rows; then the solve.
        start = time.time()
        current = driver.linearize(problem, state, (HERE / "work_pass").resolve(), pool, offset_K=kept["offset_at_final_K"])
        linearize_s = time.time() - start
        start = time.time()
        solution, _, _ = driver.settle(problem, current)
        settle_s = time.time() - start
        say()
        say(f"Item 8. A pass as the driver makes one now at {POINTS} points per layer (the linear reading; the reading does "
            f"not change the work): the linearization {linearize_s:.0f} s (three runs, the product's reference, two marches to "
            f"{problem.everywhere.latitudes_deg.size} latitudes, the weights), the solve {settle_s:.0f} s; "
            f"{current.blocks.y.size} rows, {state.size} coefficients")
        say(f"  the solve's change of the state from voyager_fit_3's final state at this tabulation and reading: largest "
            f"change in the wind {np.max(np.abs(problem.basis.wind_change(solution.state - state, problem.lat, problem.pressure))):.2f} m/s")
        summary["pass"] = {"runs_s": runs_s, "linearize_s": linearize_s, "settle_s": settle_s, "rows": int(current.blocks.y.size),
                           "state": int(state.size)}
    shutil.rmtree(HERE / "work_pass", ignore_errors=True)
    (HERE / "reference_wind_runs.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    (HERE / "reference_wind_runs.json").write_bytes((json.dumps(summary, indent=1, default=float) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
