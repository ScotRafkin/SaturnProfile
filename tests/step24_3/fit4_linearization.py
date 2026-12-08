"""SPEC_24 Step 3, acceptance 1 and the finite-difference check of section 11a item G, on `voyager_fit_4`.

Run from the repository root:

    PYTHONPATH=<a checkout of the commit before Step 3>/src python tests/step24_3/fit4_linearization.py before
    python tests/step24_3/fit4_linearization.py after
    python tests/step24_3/fit4_linearization.py moved
    python tests/step24_3/fit4_linearization.py compare

`before`, with the code before the step: one linearization at `voyager_fit_4`'s final state (its checkpoint: state,
points per layer, level offset; its systematic sizes from its wind file) and its solve, every array kept.
`after`, with the code now, the same linearization
  * without the wind term's change (`wind_term_change=False`), which must equal `before` in every value;
  * with it, and its solve;
  * and the forward runs alone at two moved states, one moved in the reference wind and one in the shear, each by
    0.3 of a draw from the prior.
`moved`: the forward runs alone at four more states, the same draw's reference wind part and shear part each
taken both ways at a small fraction (`SMALL`), for central differences inside the linear range.
`compare` writes `reports/step24_3/fit4_linearization.log`: the equality; the change in the rows and in the solve
step; and the forward runs' own change of every radio row and one-sided row against the rows' prediction of it, with
the wind term's change and without.

Group labels are compared as the pattern of their rows, not as text (SPEC_24 section 5).
"""

import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path("reports/step24_3")
FIT = Path("fits/voyager_fit_4")
MOVE = 0.3
#: The central differences: the part of the state moved, and the fraction of the same draw, each way. Sized to
#: move the wind by under 20 m/s.
SMALL = (("reference", 0.03), ("shear", 0.003))


def problem_at_final():
    import xarray as xr
    from casspian.tools.estimation import driver

    kept = np.load(FIT / "work_anchors" / "checkpoint.npz", allow_pickle=True)
    problem = driver.read_control(FIT / "voyager_fit_4.toml")
    problem.tabulation.points = int(kept["points"])
    with xr.open_dataset(FIT / "voyager_fit_4_wind.nc") as wind:
        sizes = [float(part.rsplit(" ", 1)[1]) for part in wind.attrs["iris_systematic_per_rad"].split(", ")]
    named = {level.name: size for level, size in zip(problem.gradients.levels, sizes)}
    if hasattr(problem.gradients, "size"):
        problem.gradients.size(named)
    else:
        from casspian.tools.estimation.gradient import Systematic
        problem.gradients.systematic = {k: Systematic(v, problem.systematic_length_deg, problem.systematic_form)
                                        for k, v in named.items() if v > 0.0}
    return driver, problem, np.asarray(kept["state"], dtype="float64"), np.asarray(kept["offset_K"], dtype="float64")


def arrays(problem, current, solution, weights, weighted):
    _, pattern = np.unique(current.observed.groups.astype(str), return_inverse=True)
    first = {}
    order = np.array([first.setdefault(v, len(first)) for v in pattern])
    return dict(prior=problem.prior.covariance(), u_total=current.wind["u_total_ms"].values,
                u_reference=current.wind["u_reference_ms"].values, y=current.observed.y, h=current.observed.h,
                H=current.observed.H, R=current.observed.R, group_pattern=order, radio_rows=np.array(current.radio_block.y.size),
                z=current.constraint.z, D=current.constraint.D, excess=current.excess, rows=current.rows,
                reference_margin=current.reference_margin, settled_y=current.blocks.y, settled_h=current.blocks.h,
                settled_H=current.blocks.H, settled_R=current.blocks.R, state=solution.state, weights=weights,
                weighted_R=weighted.R, start=current.state)


def make(tag) -> int:
    import casspian

    driver, problem, state, offset = problem_at_final()
    problem.directory = (HERE / f"fit4_{tag}").resolve()
    points = problem.tabulation.points
    cases = {"before": [("before", {})], "now": [("now", {})], "moved": [],
             "after": [("without", {"wind_term_change": False}), ("with", {"wind_term_change": True})]}[tag]
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        driver.ensure_anchors(problem, pool, (points,))
        for name, keys in cases:
            t = time.time()
            current = driver.linearize(problem, state, problem.directory / "work", pool, offset_K=offset, **keys)
            t_lin = time.time() - t
            solution, weighted, weights = driver.settle(problem, current)
            np.savez(HERE / f"fit4_{name}.npz", code=np.array(str(Path(casspian.__file__).resolve())),
                     seconds=np.array([t_lin, time.time() - t - t_lin]), **arrays(problem, current, solution, weights, weighted))
            print(f"{name}: linearization {t_lin:.0f} s, solve {time.time() - t - t_lin:.0f} s", flush=True)
        if tag in ("after", "moved"):
            B = problem.prior.covariance()
            L = np.linalg.cholesky(B + 1e-10 * np.max(np.diag(B)) * np.eye(B.shape[0]))
            draw = L @ np.random.default_rng(24).standard_normal(B.shape[0])
            size = problem.basis.size
            masks = {"reference": np.arange(B.shape[0]) >= size, "shear": np.arange(B.shape[0]) < size}
            moves = ([(f"moved_{part}", part, MOVE) for part in masks] if tag == "after" else
                     [(f"small_{part}_{way}", part, sign * scale) for part, scale in SMALL for way, sign in (("plus", 1.0), ("minus", -1.0))])
            for name, part, scale in moves:
                step = np.where(masks[part], scale * draw, 0.0)
                t = time.time()
                current = driver.linearize(problem, state + step, problem.directory / "work", pool, offset_K=offset,
                                           wind_term_change=False)
                np.savez(HERE / f"fit4_{name}.npz", step=step, h=current.observed.h, z=current.constraint.z,
                         radio_rows=np.array(current.radio_block.y.size), field_start=np.array(current.field_start),
                         u_total=current.wind["u_total_ms"].values, seconds=np.array([time.time() - t]))
                print(f"{name}: linearization {time.time() - t:.0f} s", flush=True)
    return 0


def unchanged() -> int:
    """SPEC_24 section 11i item 1: `voyager_fit_4`'s linearization and solve under the code as it stands, by its
    defaults, against the code before Step 3. Mode `now` makes the arrays; this compares them."""
    before, now = np.load(HERE / "fit4_before.npz"), np.load(HERE / "fit4_now.npz")
    lines = ["voyager_fit_4's linearization at its final state and its solve, the code now by its defaults against the "
             "code before Step 3 (SPEC_24 section 11i item 1)",
             f"  before: {before['code']}", f"  now:    {now['code']}",
             "  seconds, linearization and solve: before {:.0f} and {:.0f}; now {:.0f} and {:.0f}".format(
                 *before["seconds"], *now["seconds"]), ""]
    same = True
    for key in before.files:
        if key in ("code", "seconds"):
            continue
        x, y = before[key], now[key]
        equal = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y))
        same &= bool(equal)
        worst = "" if equal or x.shape != y.shape or x.dtype.kind != "f" else f", largest |difference| {np.nanmax(np.abs(x - y)):.3e}"
        lines.append(f"  {key:16s} {str(x.shape):14s} {'equal in every value' if equal else 'DIFFERS'}{worst}")
    lines.append("  every array equal: " + ("yes" if same else "NO"))
    (HERE / "fit4_unchanged.log").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    print("\n".join(lines))
    return 0 if same else 1


def compare() -> int:
    load = lambda name: np.load(HERE / f"fit4_{name}.npz")
    before, without, with_ = load("before"), load("without"), load("with")
    lines = ["voyager_fit_4's linearization at its final state and its solve (SPEC_24 Step 3, acceptance 1)",
             f"  before: {before['code']}", f"  now:    {with_['code']}",
             "  seconds, linearization and solve: before {:.0f} and {:.0f}; now without the wind term's change {:.0f} and "
             "{:.0f}; with it {:.0f} and {:.0f}".format(*before["seconds"], *without["seconds"], *with_["seconds"]),
             "", "1. Every part other than the wind term's change, the code now against the code before:"]
    same = True
    for key in before.files:
        if key in ("code", "seconds"):
            continue
        x, y = before[key], without[key]
        equal = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y))
        same &= bool(equal)
        worst = "" if equal or x.shape != y.shape or x.dtype.kind != "f" else f", largest |difference| {np.nanmax(np.abs(x - y)):.3e}"
        lines.append(f"  {key:16s} {str(x.shape):14s} {'equal in every value' if equal else 'DIFFERS'}{worst}")
    lines.append("  every array equal: " + ("yes" if same else "NO"))

    n_radio, size = int(with_["radio_rows"]), int(np.sum(np.any(without["H"] != 0.0, axis=0)))
    lines += ["", "2. What the wind term's change adds:"]
    for key in ("y", "h", "R", "z", "excess", "u_total", "prior"):
        equal = np.array_equal(with_[key], without[key], equal_nan=True)
        same &= bool(equal)
        lines.append(f"  {key:16s} {'equal in every value' if equal else 'DIFFERS'}")
    dH, dD = with_["H"] - without["H"], with_["D"] - without["D"]
    norm = lambda a: float(np.sqrt(np.sum(a ** 2)))
    shear = np.any(without["H"][:n_radio] != 0.0, axis=0)
    lines += [f"  radio rows ({n_radio}): |change of H| / |H| = {norm(dH[:n_radio]) / norm(without['H'][:n_radio]):.3f} "
              f"(on the shear's columns {norm(dH[:n_radio][:, shear]) / norm(without['H'][:n_radio]):.3f}, on the "
              f"reference wind's {norm(dH[:n_radio][:, ~shear]) / norm(without['H'][:n_radio]):.3f})",
              f"  the other observation rows: largest |change of H| {np.max(np.abs(dH[n_radio:])):.3e}",
              f"  one-sided rows ({with_['z'].size}): |change of D| / |D| = {norm(dD) / norm(without['D']):.3f}"]
    B = with_["prior"]
    sd = np.sqrt(np.diag(B))
    moved_before, moved_now = without["state"] - without["start"], with_["state"] - with_["start"]
    diff = with_["state"] - without["state"]
    part = lambda v, a: float(np.max(np.abs(v[a] / sd[a])))
    is_shear = np.arange(B.shape[0]) < B.shape[0] - int(np.sum(~shear))
    lines += ["  the solve step from the final state, largest |step| in prior sd: "
              f"before, shear {part(moved_before, is_shear):.3f}, reference wind {part(moved_before, ~is_shear):.3f}; "
              f"now, shear {part(moved_now, is_shear):.3f}, reference wind {part(moved_now, ~is_shear):.3f}",
              f"  the two solves differ by at most {part(diff, is_shear):.3f} prior sd in the shear and "
              f"{part(diff, ~is_shear):.3f} in the reference wind"]

    lines += ["", "3. The forward runs' own change against the rows' prediction (finite difference, section 11a item G):",
              f"  the state moved by {MOVE:g} of a draw from the prior; rms over rows; the radio rows are layer means of ln T",
              "  case, rows, change by the runs, left by the rows without the wind term's change, left with it"]
    rms = lambda a: float(np.sqrt(np.mean(a ** 2)))
    for name in ("moved_reference", "moved_shear"):
        moved = load(name)
        step = moved["step"]
        actual = moved["h"][:n_radio] - without["h"][:n_radio]
        lines.append(f"  {name}, radio, {rms(actual):.3e}, {rms(actual - without['H'][:n_radio] @ step):.3e}, "
                     f"{rms(actual - with_['H'][:n_radio] @ step):.3e}")
        actual = moved["z"] - without["z"]
        for label, rows in (("one-sided at the targets", slice(0, int(moved["field_start"]))),
                            ("one-sided at every latitude", slice(int(moved["field_start"]), None))):
            lines.append(f"  {name}, {label}, {rms(actual[rows]):.3e}, {rms((actual - without['D'] @ step)[rows]):.3e}, "
                         f"{rms((actual - with_['D'] @ step)[rows]):.3e}")
    lines += ["", "4. The same by central differences at small steps (the two ways' difference halved):",
              "  case, rows, largest |wind change| (m/s), change by the runs, left without the wind term's change, left with it, "
              "the part the rows leave regressed on the wind term's part (slope, correlation)"]
    for part, scale in SMALL:
        plus, minus = load(f"small_{part}_plus"), load(f"small_{part}_minus")
        step = plus["step"]
        moved_ms = float(np.max(np.abs(plus["u_total"] - without["u_total"])))
        first = int(plus["field_start"])
        sets = (("radio", 0.5 * (plus["h"] - minus["h"])[:n_radio], without["H"][:n_radio] @ step, with_["H"][:n_radio] @ step),
                ("one-sided at the targets", 0.5 * (plus["z"] - minus["z"])[:first], (without["D"] @ step)[:first], (with_["D"] @ step)[:first]),
                ("one-sided at every latitude", 0.5 * (plus["z"] - minus["z"])[first:], (without["D"] @ step)[first:], (with_["D"] @ step)[first:]))
        for label, actual, old, new in sets:
            term, left = new - old, actual - old
            lines.append(f"  {part} {scale:g}, {label}, {moved_ms:.1f}, {rms(actual):.3e}, {rms(left):.3e}, {rms(actual - new):.3e}, "
                         f"{float(np.sum(left * term) / np.sum(term ** 2)):.2f}, {float(np.corrcoef(left, term)[0, 1]):.2f}")
        pattern = without["group_pattern"][:n_radio]
        for k in np.unique(pattern):
            a = pattern == k
            actual, old, new = sets[0][1][a], sets[0][2][a], sets[0][3][a]
            term, left = new - old, actual - old
            lines.append(f"    radio target {k + 1}: {rms(actual):.3e}, {rms(left):.3e}, {rms(actual - new):.3e}, "
                         f"{float(np.sum(left * term) / np.sum(term ** 2)):.2f}, {float(np.corrcoef(left, term)[0, 1]):.2f}")
        second = 0.5 * (plus["h"] + minus["h"])[:n_radio] - without["h"][:n_radio]
        lines.append(f"    radio, the second order (the two ways' mean less the middle): {rms(second):.3e}")
    lines += ["", "acceptance 1 (every other part equal in every value): " + ("PASS" if same else "FAIL")]
    print("\n".join(lines))
    (HERE / "fit4_linearization.log").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return 0 if same else 1


if __name__ == "__main__":
    raise SystemExit({"compare": compare, "unchanged": unchanged}.get(sys.argv[1], lambda: make(sys.argv[1]))())
