"""SPEC_22 Step 2c item 5, for closure against the fit's prediction taken to its limit (REVIEW_22_step2c_stop ruling
2): the fit's own runs at its final state, made again at the level file's points per layer and at half of them.

Run from the repository root: `python tests/step22_2c/fit_runs_at_half.py`. The fit's final tabulation test made
the runs at half the points per layer, but the fit's `work_tabulation` directory was not kept, so they are made
again here: `voyager_fit_3`'s final state (`reports/step22_2/fit.pkl`), its wind as a pass makes it, the fit's own
anchors at 8 and 4 points per layer, the targets' base runs, the linear reading (the fit's). The runs at 8 are made
too, to show that these are the fit's runs: their layer means against the ones the fit kept. Nothing of the fit is
changed. Writes `reports/step22_2c/fit_runs_at_half.log` and `fit_final_half.npz`.
"""

import pickle
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casspian.tools.wind.estimation import driver

HERE = Path("reports/step22_2c")
CONTROL = Path("fits/voyager_fit_3/voyager_fit_3.toml")


def main() -> int:
    out = []

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    kept = pickle.load(open("reports/step22_2/fit.pkl", "rb"))
    problem = driver.read_control(CONTROL)
    points = int(kept["tabulation"]["points"])
    problem.tabulation.points = points
    wind = driver.wind_dataset(problem, kept["state"])
    work = HERE / "work_fit_runs"
    means = {}
    with ProcessPoolExecutor(max_workers=6) as pool:
        driver.ensure_anchors(problem, pool, (points, points // 2))
        jobs = {n: driver.submit_runs(problem, wind, work.resolve(), pool, n, f"_p{n}") for n in (points, points // 2)}
        for n, started in jobs.items():
            means[n] = driver.layer_means(problem, {t.name: driver.tree(job.result()) for t, job in zip(problem.radio.targets, started)})
    say(f"voyager_fit_3's runs at its final state made again, the linear reading, {points} and {points // 2} points per layer")
    saved = {}
    for name in means[points]:
        was = kept["final_layer_means"][name]
        d = means[points][name] - was
        same = np.array_equal(np.isfinite(d), np.isfinite(was))
        test = means[points][name] - means[points // 2][name]
        say(f"    {name}: at {points}, against the layer means the fit kept: largest |difference| {np.nanmax(np.abs(d)):.2e} K "
            f"({int(np.isfinite(d).sum())} layers, the same layers: {same}); {points} against {points // 2}: "
            f"{np.nanmax(np.abs(test)):.4f} K, where the fit's last test gave {kept['tabulation']['tests'][-1]['estimate_K'][name]:.4f} K")
        saved[f"p{points}_{name}"] = means[points][name]
        saved[f"p{points // 2}_{name}"] = means[points // 2][name]
    np.savez(HERE / "fit_final_half.npz", **saved)
    (HERE / "fit_runs_at_half.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
