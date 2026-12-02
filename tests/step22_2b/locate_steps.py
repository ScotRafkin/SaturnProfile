"""SPEC_22 Step 2b item 1: where the steps in delivered temperature sit, against the wind file's nodes.

Run from the repository root: `python tests/step22_2b/locate_steps.py`. Reads only: the product's runs of
`voyager_fit_3` at 3.0 S and 31.2 S (and the other two for the record), the derived reference they transfer, and the
wind file. For each run, the transferred change `D = T delivered - T reference` at the run's levels, and its change
between adjacent levels, sorted into the pairs of levels that have a node of the wind file between them and those
that do not. Writes `reports/step22_2b/steps.log` and `steps.npz`.
"""

from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path("reports/step22_2b")
RUNS = {"3.0 S": "03s", "31.2 S": "31s", "74.2 S": "74s", "36.3 N": "36n"}
TOUCH = 1.0e-3
BANDS = ((1.0, 3.0), (3.0, 30.0), (30.0, 300.0), (300.0, 1300.0))


def main() -> int:
    HERE.mkdir(parents=True, exist_ok=True)
    out = []

    def say(text=""):
        print(text, flush=True)
        out.append(text)

    with xr.open_dataset("fits/voyager_fit_3/voyager_fit_3_wind.nc") as wind:
        nodes = np.sort(np.asarray(wind["pressure_Pa"].values, dtype="float64"))
    with xr.open_dataset("fits/voyager_fit_3/voyager_fit_3_reference_thermo.nc") as ref:
        p_ref = np.asarray(ref["pressure_Pa"].values, dtype="float64")
        T_ref = np.asarray(ref["temperature_K"].values, dtype="float64")
    order = np.argsort(p_ref)
    p_ref, T_ref = p_ref[order], T_ref[order]
    spacing = np.diff(np.log(nodes))
    say(f"the wind file: {nodes.size} pressure nodes, {nodes[0]:.4g} to {nodes[-1]:.6g} Pa, spacing in ln p "
        f"{spacing.min():.5f} to {spacing.max():.5f}")
    say(f"the derived reference: {p_ref.size} levels, spacing in ln p {np.diff(np.log(p_ref)).min():.5f} to "
        f"{np.diff(np.log(p_ref)).max():.5f}")
    kept = {}
    for name, tag in RUNS.items():
        path = f"forward/voyager_fit_3_product_{tag}/output/voyager_fit_3_product_{tag}_profile.nc"
        with xr.open_dataset(path) as run:
            label = np.asarray(run["pressure_label_Pa"].values, dtype="float64")
            p = np.asarray(run["pressure_Pa"].values, dtype="float64")
            T = np.asarray(run["temperature_K"].values, dtype="float64")
        order = np.argsort(label)
        label, p, T = label[order], p[order], T[order]
        # The reference's temperature at the run's labels: the labels are the reference's own (reduced) pressures,
        # so this is an interpolation over at most 5e-4 in ln p.
        base = np.interp(np.log(label), np.log(p_ref), T_ref)
        D = T - base
        step = np.diff(D)
        # A pair of levels has a node between them when a node lies in (p_i, p_(i+1)] of the produced pressures,
        # which are what the model reads the wind at on the target's column.
        count = np.searchsorted(nodes, p[1:], side="right") - np.searchsorted(nodes, p[:-1], side="right")
        strict = count > 0
        # The reference's levels sit on the wind grid's nodes to 5e-4 in ln p (8 points per layer from each node),
        # so the level at a node falls to either side of it by its produced pressure. The pairs that touch a node:
        # either end within TOUCH of one, or one between them.
        near = np.min(np.abs(np.log(p)[:, None] - np.log(nodes)[None, :]), axis=1) < TOUCH
        across = strict | near[1:] | near[:-1]
        say(f"{name}: by produced pressure alone, {int(strict.sum())} pairs have a node between; pairs inside a layer by "
            f"that rule with a step over 0.05 K: {int((np.abs(step[~strict & (np.sqrt(p[1:] * p[:-1]) >= 100.0)]) > 0.05).sum())}; "
            f"levels within {TOUCH} in ln p of a node: {int(near.sum())}")
        mid = np.sqrt(p[1:] * p[:-1]) / 100.0
        say()
        say(f"{name}: {T.size} levels; largest |label / reference level - 1| "
            f"{np.max(np.abs(label / p_ref[np.argmin(np.abs(np.log(p_ref)[:, None] - np.log(label)[None, :]), axis=0)] - 1)):.1e}; "
            f"pairs of adjacent levels {step.size}, of them {int(across.sum())} touching a wind node")
        say("    band (mbar)     touching a wind node: pairs, largest |step|, RMS (K)    inside a wind layer: pairs, largest |step|, RMS (K)")
        for lo, hi in BANDS:
            band = (mid >= lo) & (mid < hi)
            a, b = step[band & across], step[band & ~across]
            say(f"    {lo:6.0f} to {hi:5.0f}   {a.size:5d}  {np.max(np.abs(a)) if a.size else 0:8.3f}  "
                f"{np.sqrt(np.mean(a ** 2)) if a.size else 0:8.3f}                          {b.size:5d}  "
                f"{np.max(np.abs(b)) if b.size else 0:8.4f}  {np.sqrt(np.mean(b ** 2)) if b.size else 0:8.4f}")
        whole = (mid >= 1.0) & (mid < 1300.0)
        a, b = np.abs(step[whole & across]), np.abs(step[whole & ~across])
        say(f"    1 to 1300 mbar: the largest step inside a wind layer {b.max():.4f} K; at a node, the smallest "
            f"{a.min():.4f} K, the largest {a.max():.3f} K; pairs inside a layer with a step over 0.05 K: {int((b > 0.05).sum())}")
        # The largest steps of all, and whether each is at a node.
        worst = np.argsort(-np.abs(np.where(whole, step, 0.0)))[:12]
        say("    the twelve largest steps: " + ", ".join(
            f"{step[i]:+.2f} K at {mid[i]:.2f} mbar ({'node' if across[i] else 'no node'})" for i in worst))
        # The node nearest each of them, in ln p, in units of the level spacing.
        say("    their distance to the nearest wind node, in ln p: " + ", ".join(
            f"{np.min(np.abs(np.log(nodes) - np.log(mid[i] * 100.0))):.4f}" for i in worst))
        kept[tag] = {"label": label, "p": p, "T": T, "D": D, "step": step, "across": across}
    np.savez(HERE / "steps.npz", nodes=nodes, **{f"{tag}_{k}": v for tag, d in kept.items() for k, v in d.items()})
    (HERE / "steps.log").write_bytes(("\n".join(out) + "\n").encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
