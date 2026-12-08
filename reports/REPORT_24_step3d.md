# REPORT 24, Step 3d: the ruled prior built; the synthetic test fails again. Stopped before the fit

SPEC_24 v0.13 §11k. Follows `REPORT_24_step3c.md`. **Acceptance 2 fails for both truths, so by
§11k item 3 and the message's item 2 I stop. `cassini_fit_1` has not been run.** Nothing of Step 3
is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. What was built (§11k item 2)

- **The prior mean, without a key.** The reference wind's prior mean is the base run's reference
  wind on the basis (`JointPrior.mean_ref`, set in `read_control`), for every fit. For
  `cassini_base` that is the Sanchez-Lavega profile at 1 bar, 429 m/s at the equator on the basis.
  The start is unchanged.
- **The broad part** is 77 m/s over 30 deg in `cassini_fit_1.toml`, the basis in its comment. The
  narrow part is unchanged.
- **`voyager_fit_4.toml` is left at 200 m/s:** it records what the delivered product was made with.
  Say if it should be restated.
- **A consequence for acceptance 1.** `voyager_fit_4` now has a prior mean too, so its solve under
  this code is no longer equal to the code before. At the commit I will check equality with the
  mean set to zero and report the mean's effect from one solve. Not yet run.

## 2. The synthetic test (§11k item 3)

`tests/step24_3/synthetic.py`; log `reports/step24_3/synthetic.log`; figures
`reports/figures/step24_3_synthetic_draw.png` and `step24_3_synthetic_stress.png`.

- **Truth `draw`:** the prior mean plus one draw of the prior's deviation, shear and reference wind,
  seed 241207. Equatorial reference wind 440 m/s against the mean's 429; truth minus mean RMS
  70 m/s, largest 228 m/s.
- **Truth `stress`:** the same, with the equatorial reference wind set 154 m/s below the mean
  (275 m/s), the change spread in latitude by the broad part's own correlation.
- One linearization at each truth, 20 draws of every row's error, pass conditions unchanged.

| where | level | `draw`: RMS; beyond two sd | | `stress`: RMS; beyond two sd | |
|---|---|---|---|---|---|
| overall | 1 bar | 0.916; 3.3 % | pass | 1.062; 8.4 % | **FAIL** |
| | 100 mbar | 0.909; 3.6 % | pass | 0.966; 5.6 % | **FAIL** |
| | 10 mbar | 0.895; 0.8 % | pass | 0.930; 2.3 % | pass |
| | 1 mbar | 0.863; 1.2 % | pass | 0.881; 2.2 % | pass |
| south of 15 N | 1 bar | 0.744; 0.1 % | pass | 1.024; 8.8 % | **FAIL** |
| | 100 mbar | 0.718; 0.3 % | pass | 0.832; 3.8 % | pass |
| | 10 and 1 mbar | 0.85, 0.86; 1 % | pass | 0.91, 0.89; 3 % | pass |
| north of 70 N | 1 bar | 1.519; 22.9 % | **FAIL** | 1.535; 23.1 % | **FAIL** |
| | 100 mbar | 1.460; 22.9 % | **FAIL** | 1.473; 22.9 % | **FAIL** |
| | 10 mbar | 1.142; 0.1 % | **FAIL** | 1.149; 0.1 % | **FAIL** |
| | 1 mbar | 0.727; 0.0 % | pass | 0.728; 0.0 % | pass |
| southern hemisphere | 1 mbar | 0.805; 1.2 % | pass | 0.796; 2.5 % | pass |

## 3. Where, measured (1 bar)

| latitude | `draw`: mean error; scatter; sd (m/s) | beyond | `stress`: mean error; scatter; sd (m/s) | beyond |
|---|---|---|---|---|
| 35.4 S (30.0 S) | -102; 2; 96 | 0 % | -41; 2; 96 | 0 % |
| 12.3 S (10.0 S) | +105; 4; 89 | 0 % | +199; 4; 89 | 100 % |
| 6.2 S (5.0 S) | +101; 4; 86 | 0 % | +195; 4; 86 | 100 % |
| equator | +20; 4; 82 | 0 % | +107; 4; 82 | 0 % |
| 6.2 N (5.0 N) | +8; 4; 78 | 0 % | +83; 4; 78 | 0 % |
| 12.3 N (10.0 N) | +116; 5; 72 | 0 % | +171; 5; 72 | 100 % |
| 18.4 N (15.0 N) | -25; 13; 24 | 5 % | -18; 13; 24 | 5 % |
| 45.8 N (40.0 N) | +20; 13; 15 | 15 % | the same | 15 % |
| 77.5 N (75.0 N) | -23; 5; 68 | 0 % | -22; 5; 68 | 0 % |
| 81.7 N (80.0 N) | -37; 3; 71 | 0 % | -35; 3; 71 | 0 % |
| 83.8 N (82.5 N) | +182; 3; 71 | 100 % | +184; 3; 71 | 100 % |
| 85.9 N (85.0 N) | +187; 3; 71 | 100 % | +189; 3; 71 | 100 % |
| 87.9 N (87.5 N) | -16; 2; 60 | 0 % | -12; 2; 60 | 0 % |

- **North of 70 N, both truths:** every value beyond two sd is between 83.1 N (82.0 N) and
  86.7 N (86.0 N). It is one narrow feature of the truth's draw, about 185 m/s, where the posterior
  sd is 71 m/s (2.6 sd). The scatter over the 20 draws is 3 m/s: the data say nothing there, so
  the error is the truth's own deviation from the prior mean, the same in every draw.
- **The stress case south of 15 N:** beyond two sd from 13.0 S (10.5 S) to 15.4 N (12.5 N), where
  the truth is 170 to 200 m/s from the mean against a posterior sd of 72 to 89 m/s. The equator
  itself (107 m/s against 82) is inside two sd.
- **Where there are cloud winds** the test passes: 15 to 70 N is inside the overall figures, the
  misfit ratios are 0.76 to 1.37, all 0.90.

## 4. What I can and cannot say about the cause

Measured: in both failing bands the scatter over the data's draws is 3 to 5 m/s against a posterior
sd of 60 to 90 m/s. So the test's 20 draws do not sample the error there. Each latitude holds one
value, the truth's deviation from the prior mean, repeated 20 times.

That bears on how the test reads, and I leave the reading to you:

- **With one truth, the share beyond two sd in a gap is not a 5 percent statistic.** North of
  70 N the gap holds about nine jet lengths. One of them 2.6 sd out fails the test; over about 90
  jet lengths on the globe one such value in a draw from the prior is not rare. I have not shown
  the posterior sd is right or wrong there; one truth cannot show either.
- **The stress case departs by two spreads by construction** where no row sees the reference
  wind, so its normalized error is near 2 before any data act: 154 m/s against 82 at the equator
  is 1.9, and the draw's own deviation adds to it at 10 S and 10 N.
- **Not examined:** many truths. The solves are cheap (20 solves in under 2 minutes), but each
  truth here costs a linearization (2300 s). Truths sampled about one linearization, with the rows
  taken as linear in the state, would cost seconds each; that is a different test from the one
  ruled and I did not run it.

## 5. For ruling

1. How acceptance 2 is read with truths drawn from the prior: many truths (and whether about one
   linearization), a statistic over truths in place of the share at fixed latitudes, or other.
2. What the stress case must show, given that a two-spread departure in an unobserved band stands
   near two sd by construction.
3. Whether `cassini_fit_1` runs before this is settled. Not started.
4. `voyager_fit_4.toml`'s 200 m/s, and acceptance 1 under a prior mean (§1).

## 6. The linearization under a profiler (§11k item 4, report only)

`reports/step24_3/linearize_profile.txt`: the first linearization, at truth `draw`, 2318 s (the
second, not profiled, 2340 s).

| part | seconds |
|---|---|
| waiting on the pool's forward runs | about 1990 |
| the anchors made again (`ensure_anchors`) | 204 |
| the three reductions (`reduce_again`) | 68 |
| reading the runs' output files (`driver.tree`, 8 files) | 58 |
| everything else in the parent (rows, constraint, solve inputs) | under 2 |

- **The time is in the two hemisphere runs** (`cassini_fit_1_north`, `_south`): written at 13:05:50
  and the linearization ended at 13:35, about 1750 s of the 2318 s. The profiler sees the parent
  only, so inside those runs I have their logs, not a profile.
- **Their logs:** meshes of 1760 by 93 and 1785 by 88, and **11 and 16 passes of the outer loop**
  where `voyager_fit_4`'s runs (meshes of 668 to 2374 by 82) converge in 5 or 6. In the 16-pass
  run the last five passes stand between 0.8e-8 and 1.8e-8 in `d ln p`, just above where the loop
  stops.
- Why Cassini's hemisphere runs need two to three times the passes I have not examined.

## 7. Timings

- `read_control` with the three reductions: about 240 s. The two linearizations: 2318 s, 2340 s.
- The 40 solves and two figures: about 3 minutes.

## 8. Files since REPORT_24_step3c

New: `reports/figures/step24_3_synthetic_draw.png`, `step24_3_synthetic_stress.png`;
`reports/step24_3/linearize_profile.txt`; this note.
Changed: `src/casspian/tools/estimation/prior.py`, `driver.py`;
`fits/cassini_fit_1/cassini_fit_1.toml`; `tests/step24_3/synthetic.py`.
