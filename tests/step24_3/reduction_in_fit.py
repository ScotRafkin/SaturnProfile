"""SPEC_24 section 11i item 1: the radio profiles as the fit reduces them, before any fit.

1. Each Cassini profile as `driver.read_control` holds it for `cassini_fit_1`, reduced from its kind N under the
   base run's composition, gravity, rotation and wind, against Step 2's run of the same profile under the model's
   composition (`forward/<slug>_model`): pressure and temperature at every level, and the source's uncertainty at
   the same level against its kind T.
2. The rows each profile gives: the lowest pressure of its rows (section 11a item J) and the layers.
3. The fit's own anchor, the reference tabulated at 1, 2 and 4 points per layer by `reference.derive` under the same
   run, carried back to the reference's own latitude under the base wind: what the derivation and a forward run
   return against the reduced profile, on the wind grid's layer means.
4. Every run made names the model's composition file.

Run from the repository root: `python tests/step24_3/reduction_in_fit.py`. Log: `reports/step24_3/reduction_in_fit.log`.
"""

import re
import time
import tomllib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path("reports/step24_3")
CONTROL = Path("fits/cassini_fit_1/cassini_fit_1.toml")


def main() -> int:
    from casspian.lib import control as ctl
    from casspian.tools.estimation import driver
    from casspian.tools.estimation.radio import layer_mean

    t = time.time()
    problem = driver.read_control(CONTROL)
    lines = [f"cassini_fit_1 read, its radio profiles reduced inside the fit: {time.time() - t:.0f} s", ""]
    with open(CONTROL, "rb") as handle:
        c = tomllib.load(handle)
    root = problem.root
    entries = {e["name"]: e for e in (c["radio"]["reference"], *c["radio"]["target"])}
    ok = True

    lines.append("1. Reduced inside the fit against Step 2's run under the model's composition, every level:")
    for name, e in entries.items():
        manifest = ctl.read_reduction_manifest(root / e["manifest"])
        p, T, s = problem.radio.profiles[name]
        with xr.open_dataset(root / "forward" / f"{manifest.slug}_model" / "output" / f"{manifest.slug}_model_profile.nc") as step2:
            p2 = np.asarray(step2["pressure_Pa"].values, dtype="float64")
            T2 = np.asarray(step2["temperature_K"].values, dtype="float64")
        with xr.open_dataset(manifest.inputs["thermo"]) as th:
            p0 = np.asarray(th["pressure_Pa"].values, dtype="float64")
            T0 = np.asarray(th["temperature_K"].values, dtype="float64")
            s0 = np.asarray(th["temperature_uncertainty_K"].values, dtype="float64")
        order, order0 = np.argsort(p2), np.argsort(p0)
        equal = p.shape == p2.shape and np.array_equal(p, p2[order]) and np.array_equal(T, T2[order])
        same_sigma = np.array_equal(s, s0[order0])
        ok &= bool(equal and same_sigma)
        worst = "" if equal else (f"; largest |d ln p| {np.max(np.abs(np.log(p / p2[order]))):.3e}, largest |dT| "
                                  f"{np.max(np.abs(T - T2[order])):.3e} K")
        lines.append(f"  {name} ({manifest.slug}): {p.size} levels, {p[0] / 100:.5f} to {p[-1] / 100:.1f} mbar; pressure and "
                     f"temperature {'equal in every value' if equal else 'DIFFER'}{worst}; the source's uncertainty at the same "
                     f"level {'equal in every value' if same_sigma else 'DIFFERS'}")
        change = 100.0 * (T / T0[order0] - 1.0)
        lines.append(f"      against its kind T at the same level: temperature {change.min():+.3f} to {change.max():+.3f} percent, "
                     f"top level {T[0]:.3f} K against {T0[order0][0]:.3f} K")

    lines += ["", "2. The rows each profile gives:"]
    edges = np.log(np.sort(problem.pressure))
    reference = problem.radio.reference.name
    for name in entries:
        p = problem.radio.profiles[name][0]
        _, covered = layer_mean(np.log(p), edges)
        limit = max(problem.radio.limit_Pa[name], problem.radio.limit_Pa[reference])
        keep = covered & (np.exp(edges[:-1]) >= limit)
        k = np.flatnonzero(keep)
        lines.append(f"  {name}: no row below {problem.radio.limit_Pa[name]:.3f} Pa (e p_b); layers it spans {int(covered.sum())}, "
                     f"of them below the limit of it and the reference {int(keep.sum())}, "
                     f"{np.exp(edges[k[0]]) / 100:.4g} to {np.exp(edges[k[-1] + 1]) / 100:.5g} mbar")

    lines += ["", "3. The fit's anchor, derived under the same run, carried back to the reference's own latitude under the "
                  "base wind:"]
    p, T, _ = problem.radio.profiles[reference]
    W, covered = layer_mean(np.log(p), edges)
    wind = driver.wind_dataset(problem, np.concatenate([
        problem.basis.project(driver.base_shear(problem), problem.lat, problem.pressure),
        problem.basis.project_reference(np.asarray(problem.wind["u_reference_ms"].values, dtype="float64"), problem.lat)]))
    work = problem.directory / "work_reduction_check"
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        driver.ensure_anchors(problem, pool, (1, 2, 4))
        jobs = {}
        for n, anchor in problem.tabulation.anchors.items():
            for label, w in (("the base run's wind", problem.wind), ("the wind of the start, on the basis", wind)):
                namelist = driver.copy_run(problem.radio.targets[0].run, f"own_p{n}_{len(jobs)}", w, work, root, anchor,
                                           float(problem.radio.reference.latitude_deg), reading=problem.basis.reading)
                jobs[(n, label)] = (namelist, pool.submit(driver._run_job, namelist))
        for (n, label), (namelist, job) in jobs.items():
            with xr.open_dataset(job.result()) as made:
                q = np.asarray(made["pressure_Pa"].values, dtype="float64")
                Tq = np.asarray(made["temperature_K"].values, dtype="float64")
            o = np.argsort(q)
            Wq, cq = layer_mean(np.log(q[o]), edges)
            both = covered & cq
            d = (Wq @ Tq[o] - W @ T)[both]
            anchor = problem.tabulation.anchors[n]
            lines.append(f"  {n} point(s) per layer ({anchor['pressure_Pa'].size} levels), {label}: delivered minus reduced on "
                         f"{int(both.sum())} layer means, RMS {np.sqrt(np.mean(d ** 2)):.4f} K, largest {np.max(np.abs(d)):.4f} K "
                         f"at {np.exp(0.5 * (edges[:-1] + edges[1:]))[both][int(np.argmax(np.abs(d)))] / 100:.4g} mbar; top level "
                         f"{Tq[o][0]:.3f} K at {q[o][0]:.4f} Pa (reduced {T[0]:.3f} K at {p[0]:.4f} Pa)")
            text = Path(namelist).read_text(encoding="utf-8")
            named = re.findall(r'(?m)^composition\s*=\s*"([^"]*)"', text)[0]
            ok &= (Path(namelist).parent / named).resolve() == (root / "data_static/composition/model_composition.nc").resolve()
        margins = {n: float(np.min(a["margin"])) for n, a in problem.tabulation.anchors.items()}
        lines.append("  the anchors' own smallest stability margin: " + ", ".join(f"{n} point(s) {m:+.4f}" for n, m in margins.items()))

    lines += ["", "4. The composition every run names:"]
    for path in sorted((problem.directory / "reduced").glob("*/*.toml")):
        named = re.findall(r'(?m)^composition\s*=\s*"([^"]*)"', path.read_text(encoding="utf-8"))[0]
        shared = (path.parent / named).resolve() == (root / "data_static/composition/model_composition.nc").resolve()
        ok &= shared
        lines.append(f"  {path.name}: {named} ({'the model composition file' if shared else 'NOT the model composition file'})")
    lines.append("  the runs of part 3: " + ("the model composition file, every one" if ok else "see above"))
    lines += ["", f"all checks: {'PASS' if ok else 'FAIL'}; {time.time() - t:.0f} s in all"]
    (HERE / "reduction_in_fit.log").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
