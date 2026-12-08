"""SPEC_24 Step 3, acceptance 2 as section 11l restates it: the synthetic test, before real data.

Run from the repository root: `python tests/step24_3/synthetic.py`.

- **Part (a), coverage over many truths.** One linearization of `cassini_fit_1`'s problem at the prior mean, as a
  pass makes it (2 points per layer). `TRUTHS` truths drawn from the prior (the mean plus a draw of the deviation,
  shear and reference wind), each with its own draw of every row's error, the rows taken as linear in the state about
  that linearization, each solved as a pass solves it without the one-sided rows. Pass: over the wind's latitude grid
  and the truths, the RMS of (recovered minus truth) over the posterior sd no more than 1 and no more than 5 percent
  beyond two sd, at the reference level and at 1 bar, 100, 10 and 1 mbar, overall and in each gap of section 0a.
  Truths drawn from the solve's own prior give an expected RMS of exactly 1 and share of 4.55 percent, so both
  bounds are read with their sampling tolerance, two standard errors from the truth-to-truth spread, which is stated.
- **Part (b), real winds through the full model, reported.** `voyager_fit_4`'s final state on this basis, the prior
  draw `draw` (seed `TRUTH_SEED`) and the stress case `stress` (the same with the equatorial reference wind two
  broad spreads below the prior mean), each through its own linearization with `DRAWS` draws of the rows' errors,
  beside the linear solve of part (a) for the same truth and draws. The pass conditions where rows reach (15 to 70 N
  planetocentric); in the gaps the error and sd beside the truth's departure from the prior mean.
- **Section 11l item 6:** in 15 to 70 N the mean error against the scatter, and the mean error the linear solve
  predicts from the truth alone, `(K H - I)(truth - mean)`, against the one found through the truth's own
  linearization.

A linearization is kept as `reports/step24_3/synthetic_<tag>_linear.npz` and read again if it is there; `draw` and
`stress` were linearized before the kept form existed and are read from `synthetic_<tag>.npz` (Step 3d).
Writes `reports/step24_3/synthetic.log`, `synthetic_many.npz`, `reports/figures/step24_3_synthetic_many.png` and
`step24_3_synthetic_<truth>.png`.
"""

import time
import tomllib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import cho_solve

HERE = Path("reports/step24_3")
CONTROL = Path("fits/cassini_fit_1/cassini_fit_1.toml")
VOYAGER = Path("fits/voyager_fit_4/work_anchors/checkpoint.npz")
POINTS, DRAWS, SEED, TRUTH_SEED, TRUTHS, MANY_SEED = 2, 20, 2403, 241207, 400, 241208
LEVELS_Pa = (None, 1.0e5, 1.0e4, 1.0e3, 1.0e2)
LIMIT_DEG = 87.5
NEWLINE = chr(10)
SHOWN = (-60.0, -30.0, -15.0, -10.0, -5.0, 0.0, 5.0, 10.0, 12.5, 14.0, 15.0, 16.0, 17.5, 20.0, 30.0, 40.0, 47.5, 55.0,
         65.0, 68.0, 69.0, 70.0, 71.0, 72.5, 75.0, 80.0, 83.5, 85.0, 87.5)


def linear_at(problem, driver, solver, tag, state, say):
    """The linearization at `state`, made or read: `Blocks` with no observed values."""
    kept = HERE / f"synthetic_{tag}_linear.npz"
    if not kept.exists():
        problem.directory = (HERE / f"synthetic_{tag}").resolve()
        problem.tabulation.points = POINTS
        began = time.time()
        with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
            current = driver.linearize(problem, state, problem.directory / "work", pool)
        o = current.observed
        np.savez(kept, h=o.h, H=o.H, R=o.R, groups=o.groups.astype(str), state=state, seconds=time.time() - began)
    d = np.load(kept)
    say(f"  the linearization at {tag!r}, {POINTS} points per layer: {float(d['seconds']):.0f} s; rows: "
        + ", ".join(f"{g} {int((d['groups'] == g).sum())}" for g in dict.fromkeys(d["groups"].tolist())))
    return solver.Blocks(d["h"], d["h"], d["H"], d["R"], d["groups"])


def main() -> int:
    from casspian.tools.estimation import driver, solver
    from casspian.tools.estimation.prior import correlation

    out = []

    def say(text=""):
        print(text, flush=True)
        out.append(text)
        (HERE / "synthetic.log").write_bytes((NEWLINE.join(out) + NEWLINE).encode("utf-8"))

    problem = driver.read_control(CONTROL)
    basis, lat_c, prior = problem.basis, problem.lat, problem.prior
    lat_g = np.asarray(problem.wind["latitude_planetographic_deg"].values, dtype="float64")
    control = tomllib.loads(CONTROL.read_bytes().decode("utf-8"))
    rw = control["reference_wind"]
    spread, length = float(rw["broad_amplitude_ms"]), float(rw["broad_latitude_correlation_deg"])
    n, mean, B_ref = basis.size, prior.mean, prior.B_ref
    L_ref = np.linalg.cholesky(B_ref + 1e-10 * np.max(np.diag(B_ref)) * np.eye(B_ref.shape[0]))

    # The three truths of part (b); `draw` and `stress` as Step 3d made them.
    rng = np.random.default_rng(TRUTH_SEED)
    shear = prior.shear.draw(rng)[0]
    deviation = L_ref @ rng.standard_normal(B_ref.shape[0])
    truths = {"voyager": np.asarray(np.load(VOYAGER)["state"], dtype="float64"), "draw": mean + np.concatenate([shear, deviation])}
    at_equator = float((basis.ref_matrix(np.array([0.0])) @ deviation)[0])
    bump = (-2.0 * spread - at_equator) * correlation(lat_c, length, control["prior"]["latitude_form"])
    truths["stress"] = truths["draw"] + np.concatenate([np.zeros(n), basis.project_reference(bump, lat_c)])

    inside = np.abs(lat_c) <= LIMIT_DEG
    lat_part, reference = basis.lat_matrix(lat_c), basis.ref_matrix(lat_c)
    operators, names = [], []
    for level in LEVELS_Pa:
        if level is None:
            part = np.zeros((lat_c.size, n))
            names.append("the reference level")
        else:
            part = basis.row(lat_part, np.repeat(basis.x_integral(np.array([level])), lat_c.size, axis=0))
            names.append(f"{level / 100:g} mbar")
        operators.append(np.hstack([part, reference])[inside])
    lat, graphic = lat_c[inside], lat_g[inside]
    both = lambda i: f"{graphic[i]:+6.1f} ({lat[i]:+6.1f})"
    gaps = {"overall": lambda k: np.ones(lat.size, dtype=bool),
            "south of 15 N (no cloud wind)": lambda k: lat < 15.0,
            "north of 70 N (no cloud wind)": lambda k: lat > 70.0,
            "the southern hemisphere at 1 mbar": lambda k: (lat < 0.0) if LEVELS_Pa[k] == 1.0e2 else np.zeros(lat.size, dtype=bool)}
    reached = (lat >= 15.0) & (lat <= 70.0)

    say("SPEC_24 Step 3, acceptance 2 (section 11l): the synthetic test")
    say(f"  the prior: the reference wind's mean the base run's, broad part {spread:g} m/s over {length:g} deg")

    # ---- part (a) -------------------------------------------------------------------------------------------
    say("part (a): coverage over many truths, about the linearization at the prior mean")
    lin = linear_at(problem, driver, solver, "mean", mean, say)
    sol = solver.solve(prior, lin.H, lin.R, np.zeros(lin.h.size))
    L = np.linalg.cholesky(lin.R)
    sd = np.array([np.sqrt(np.maximum(solver.posterior_variance(prior, sol, E), 0.0)) for E in operators])
    prior_sd = np.array([np.sqrt(np.maximum(np.einsum("mi,mi->m", prior.apply(E), E), 0.0)) for E in operators])
    recover = lambda d, e: sol.BHt @ cho_solve(sol.factor, lin.H @ d + e) - d   # recovered minus truth, in state
    rng = np.random.default_rng(MANY_SEED)
    shears = prior.shear.draw(rng, TRUTHS) - prior.shear.mean
    z = np.empty((TRUTHS, len(operators), lat.size))
    for i in range(TRUTHS):
        d = np.concatenate([shears[i], L_ref @ rng.standard_normal(B_ref.shape[0])])
        err = recover(d, L @ rng.standard_normal(lin.h.size))
        for k, E in enumerate(operators):
            z[i, k] = (E @ err) / sd[k]
    say(f"  {TRUTHS} truths drawn from the prior, seed {MANY_SEED}, each with its own draw of the rows' errors; the wind on "
        f"{lat.size} latitudes to {LIMIT_DEG} deg at {len(operators)} levels; tolerance two standard errors over truths")
    passed = True
    for name, pick in gaps.items():
        say(f"  {name}:")
        for k, level in enumerate(names):
            where = pick(k)
            if not where.any():
                continue
            zz = z[:, k, where]
            square, share = np.mean(zz ** 2, axis=1), np.mean(np.abs(zz) > 2.0, axis=1)
            rms, beyond = float(np.sqrt(square.mean())), float(share.mean())
            se_rms = float(square.std(ddof=1) / np.sqrt(TRUTHS) / (2.0 * rms))
            se_share = float(share.std(ddof=1) / np.sqrt(TRUTHS))
            good = rms <= 1.0 + 2.0 * se_rms and beyond <= 0.05 + 2.0 * se_share
            passed &= good
            say(f"    [{'PASS' if good else 'FAIL'}] the wind at {level}: RMS of (recovered - truth) / sd {rms:.3f} (standard error "
                f"{se_rms:.3f}; without tolerance {'within' if rms <= 1.0 else 'over'} 1), beyond two sd {beyond:.2%} (standard error "
                f"{se_share:.2%}; without tolerance {'within' if beyond <= 0.05 else 'over'} 5 percent); posterior sd median "
                f"{np.median(sd[k, where]):.0f}, largest {sd[k, where].max():.0f} m/s")
    by_lat = np.sqrt(np.mean(z ** 2, axis=0))
    say(f"  by latitude at the reference level, the RMS over truths of the normalized error: smallest {by_lat[0].min():.2f}, largest "
        f"{by_lat[0].max():.2f} at {both(int(np.argmax(by_lat[0])))}; standard error of one latitude's RMS {1 / np.sqrt(2 * TRUTHS):.3f}")
    say(f"part (a): {'PASS' if passed else 'FAIL'}")
    np.savez(HERE / "synthetic_many.npz", rms_by_latitude=by_lat, share_by_latitude=np.mean(np.abs(z) > 2.0, axis=0), sd=sd,
             prior_sd=prior_sd, latitude_planetocentric_deg=lat, latitude_planetographic_deg=graphic)
    fig, axes = plt.subplots(3, 1, figsize=(13, 11), sharex=True)
    for k, level in enumerate(names[1:], start=1):
        axes[0].plot(graphic, sd[k], linewidth=1.1, label=f"posterior sd at {level}")
        axes[1].plot(graphic, by_lat[k], linewidth=0.9, label=level)
        axes[2].plot(graphic, 100 * np.mean(np.abs(z[:, k]) > 2.0, axis=0), linewidth=0.9, label=level)
    axes[0].plot(graphic, prior_sd[1], color="k", linestyle="--", linewidth=0.9, label="prior sd at 1000 mbar")
    axes[0].set_ylabel("sd of the zonal wind (m/s)")
    axes[0].set_yscale("log")
    axes[1].axhline(1.0, color="k", linewidth=0.6)
    axes[1].set_ylabel("RMS over truths of (recovered - truth) / sd")
    axes[2].axhline(4.55, color="k", linewidth=0.6)
    axes[2].set_ylabel("share of truths beyond two sd (percent)")
    axes[2].set_xlabel("planetographic latitude (deg)")
    for ax in axes:
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, ncol=5)
    axes[0].set_title(f"SPEC_24 Step 3, the synthetic test, part (a): {TRUTHS} truths drawn from the prior, absolute sd first, "
                      "then the normalized error by latitude", fontsize=10)
    fig.tight_layout()
    fig.savefig("reports/figures/step24_3_synthetic_many.png", dpi=130)
    plt.close(fig)

    # ---- part (b) -------------------------------------------------------------------------------------------
    say()
    say("part (b), reported: real winds through the full model, each beside the linear solve of part (a)")
    noise = lambda Lk, i, m: Lk @ np.random.default_rng([SEED, i]).standard_normal(m)
    for tag, truth in truths.items():
        d = truth - mean
        depart = np.array([E @ d for E in operators])
        if tag == "voyager":
            own = linear_at(problem, driver, solver, tag, truth, say)
            Lk = np.linalg.cholesky(own.R)
            own_sol = solver.solve(prior, own.H, own.R, np.zeros(own.h.size))
            own_sd = np.array([np.sqrt(np.maximum(solver.posterior_variance(prior, own_sol, E), 0.0)) for E in operators])
            error = np.empty((DRAWS, len(operators), lat.size))
            for i in range(DRAWS):
                state = solver.linearized(prior, truth, solver.Blocks(own.h + noise(Lk, i, own.h.size), own.h, own.H, own.R, own.groups)).state
                error[i] = [E @ (state - truth) for E in operators]
        else:
            kept = np.load(HERE / f"synthetic_{tag}.npz")
            error, own_sd = kept["error"], kept["sd"]
        linear = np.empty_like(error)
        for i in range(DRAWS):
            err = recover(d, noise(L, i, lin.h.size))
            linear[i] = [E @ err for E in operators]
        predicted = np.array([E @ recover(d, np.zeros(lin.h.size)) for E in operators])   # (K H - I)(truth - mean)
        say(f"truth {tag!r}: its departure from the prior mean at the reference level RMS {np.sqrt(np.mean(depart[0] ** 2)):.0f}, "
            f"largest {np.abs(depart[0]).max():.0f} m/s at {both(int(np.argmax(np.abs(depart[0]))))}")
        say("  where rows reach, 15 to 70 N (the pass conditions; through its own linearization, then the linear solve):")
        for k, level in enumerate(names[1:], start=1):
            a, b = error[:, k, reached] / own_sd[k, reached], linear[:, k, reached] / sd[k, reached]
            good = np.sqrt(np.mean(a ** 2)) <= 1.0 and np.mean(np.abs(a) > 2.0) <= 0.05
            say(f"    [{'within' if good else 'OVER'}] {level}: RMS {np.sqrt(np.mean(a ** 2)):.3f}, beyond two sd {np.mean(np.abs(a) > 2.0):.1%}; "
                f"the linear solve RMS {np.sqrt(np.mean(b ** 2)):.3f}, beyond {np.mean(np.abs(b) > 2.0):.1%}")
        for k in (1, 2):
            say(f"  at {names[k]}, m/s: latitude; the truth's departure from the prior mean; mean error and scatter over {DRAWS} draws "
                "through its own linearization; the posterior sd; the linear solve's mean error; the prior's sd")
            for c in SHOWN:
                i = int(np.argmin(np.abs(lat - c)))
                say(f"    {both(i)}  {depart[k, i]:+7.1f}   {error[:, k, i].mean():+7.1f} {error[:, k, i].std():5.1f}   {own_sd[k, i]:6.1f}   "
                    f"{linear[:, k, i].mean():+7.1f}   {prior_sd[k, i]:6.1f}")
        # Section 11l item 6: the mean error where rows reach, against what the linear solve predicts from the truth alone.
        m_own, m_lin = error[:, 1, reached].mean(axis=0), predicted[1, reached]
        scatter = error[:, 1, reached].std(axis=0)
        say(f"  15 to 70 N at 1000 mbar: the mean error RMS {np.sqrt(np.mean(m_own ** 2)):.1f} m/s against the scatter's RMS "
            f"{np.sqrt(np.mean(scatter ** 2)):.1f}; (K H - I)(truth - mean) from the linear solve RMS {np.sqrt(np.mean(m_lin ** 2)):.1f}; "
            f"their difference RMS {np.sqrt(np.mean((m_own - m_lin) ** 2)):.1f}, largest {np.abs(m_own - m_lin).max():.1f} m/s; "
            f"correlation {np.corrcoef(m_own, m_lin)[0, 1]:.3f}")
        fig, axes = plt.subplots(len(operators) - 1, 2, figsize=(15, 3.2 * (len(operators) - 1)), sharex=True)
        for row, k in enumerate(range(1, len(operators))):
            true = operators[k] @ truth
            for i in range(DRAWS):
                axes[row, 0].plot(graphic, true + error[i, k], color="C0", linewidth=0.4, alpha=0.5)
                axes[row, 1].plot(graphic, error[i, k], color="C0", linewidth=0.4, alpha=0.5)
            axes[row, 0].plot(graphic, true, color="k", linewidth=1.1)
            axes[row, 0].plot(graphic, operators[k] @ mean, color="C3", linewidth=0.8, linestyle="--")
            axes[row, 0].fill_between(graphic, true - 2 * own_sd[k], true + 2 * own_sd[k], color="0.6", alpha=0.3, linewidth=0)
            axes[row, 0].set_ylabel(f"wind at {names[k]} (m/s)")
            axes[row, 1].plot(graphic, 2 * own_sd[k], color="k", linewidth=0.9)
            axes[row, 1].plot(graphic, -2 * own_sd[k], color="k", linewidth=0.9)
            axes[row, 1].plot(graphic, -depart[k], color="C3", linewidth=0.8, linestyle="--")
            axes[row, 1].plot(graphic, predicted[k], color="C1", linewidth=0.8)
            axes[row, 1].set_ylabel("recovered minus truth (m/s)")
            for ax in axes[row]:
                ax.grid(alpha=0.3)
        axes[0, 0].set_title(f"The truth (black), the prior mean (red dashes), {DRAWS} recoveries (blue), the truth and 2 posterior sd (gray)",
                             fontsize=10)
        axes[0, 1].set_title("Recovered minus truth (blue), 2 posterior sd (black), prior mean minus truth (red dashes),\n"
                             "the linear solve's mean error (orange)", fontsize=10)
        for ax in axes[-1]:
            ax.set_xlabel("planetographic latitude (deg)")
        fig.suptitle(f"SPEC_24 Step 3, the synthetic test, part (b), truth {tag!r}: through its own linearization")
        fig.tight_layout()
        fig.savefig(f"reports/figures/step24_3_synthetic_{tag}.png", dpi=130)
        plt.close(fig)
    say(f"acceptance 2, part (a): {'PASS' if passed else 'FAIL'}")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
