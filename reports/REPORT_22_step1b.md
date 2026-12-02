# REPORT 22, Step 1b: the tabulation of a run's anchor, and the stability change sized

SPEC_22 v0.5, Step 1b (REVIEW_22_step1 §3, §6 and §7). 1 December 2026. For the author and the reviewing
agent. `main` is at `a6ecefd`. Nothing is committed. No change to the forward model or the fit.

Scripts are under `tests/step22_1b/`; their output is `reports/step22_1b/tabulation.log`, `stability.log` and
the two `.json` files beside them. Figure: `reports/figures/step22_1b_tabulation.png`. Everything is on layer
means of `T` over the forward wind grid's layers unless said otherwise. Latitudes are planetographic with
planetocentric in parentheses; "to 1 mbar" is 1 mbar to 1.3 bar. "The fitted wind" is `voyager_fit_2`.

**In short.**
- **Both failures of Step 1 are the forward run's vertical truncation, and it converges at first order.**
  Doubling the anchor's points per layer halves the error and halves the pressure identity (§1).
- **No tabulation tried is converged to 0.1 K at the equator.** At 3.0 S the run from 8 points per layer is
  still 0.15 K from the extrapolated limit; Step 1's 2 per layer is 0.63 K from it; Lindal's own 66 levels
  are 1.21 K from it (§1, §2).
- **Closure passes when both sides use the same tabulation:** 0.034 K at 3.0 S and 0.043 K at 74.2 S, against
  0.1 K (§3).
- **The reference swap at 3.0 S falls from 2.02 K to 1.19 K at 8 per layer, and to 0.92 K at the limit,**
  against 1 K. What remains is not tabulation (§3).
- **The stability change is small.** Strict against the normal adiabat there are 52 superadiabatic layers, all
  between 45 and 77.5 N below 708 mbar. A linear estimate removes all of them with 0.9 m/s of wind there and
  0.4 K at the three targets (§4).
- **Three points for a ruling** are in §6.

## 1. The product's reference at 2, 4 and 8 points per layer

`casspian-level-reference` now takes `--points-per-layer`, default 2. With the default it writes Step 1's file
again, equal in every level and value. The product's reference (smoothed, with the level offset) was
tabulated at 4 and 8 points per layer, for both fits, and run to 3.0 S and 74.2 S under each fit's own wind.

| Product, target | Levels | Pressure identity at 2, 4, 8 per layer | 4 minus 2 (K) | 8 minus 4 (K) | Ratio of RMS |
|---|---|---|---|---|---|
| Lindal's reference, 3.0 S (2.4 S) | 153, 303, 603 | 2.71e-3, 1.35e-3, 6.58e-4 | 0.323 at 18.8 mbar | 0.153 | 2.08 |
| Lindal's reference, 74.2 S (71.1 S) | 153, 303, 603 | 1.12e-3, 5.59e-4, 2.72e-4 | 0.091 | 0.040 | 2.16 |
| The swap's reference, 3.0 S (2.4 S) | 157, 307, 607 | 1.99e-3, 9.97e-4, 4.93e-4 | 0.257 at 16.8 mbar | 0.134 | 1.97 |
| The swap's reference, 74.2 S (71.1 S) | 157, 307, 607 | 6.15e-4, 3.09e-4, 1.54e-4 | 0.083 | 0.027 | 2.48 |

Differences are the largest to 1 mbar; they are no larger above it.

- **First order.** Each doubling halves the difference between successive tabulations (ratio 2.0 to 2.5) and
  halves the pressure identity (a factor of 4.0 to 4.1 from 2 to 8 per layer). So the error falls as one over
  the points per layer, and the limit is the 8-per-layer run plus (8 minus 4).
- **Each run against that limit, largest to 1 mbar (K):**

  | | 2 per layer | 4 per layer | 8 per layer |
  |---|---|---|---|
  | Lindal's reference, 3.0 S | 0.628 | 0.305 | 0.153 |
  | Lindal's reference, 74.2 S | 0.172 | 0.080 | 0.040 |
  | The swap's reference, 3.0 S | 0.524 | 0.267 | 0.134 |
  | The swap's reference, 74.2 S | 0.112 | 0.054 | 0.027 |

- **So the answer to the review's question:** the 153-level run of Step 1 is in error by 0.63 K at 3.0 S and
  0.17 K at 74.2 S. The converged answer is known to about 0.15 K at 3.0 S only by extrapolation; a run that
  reaches 0.1 K there needs about 16 points per layer, about 1200 levels.
- The error is largest between 30 and 5 mbar at 3.0 S, where the fitted shear is strongest, and under 0.06 K
  below 100 mbar at every tabulation.
- **Cost.** A reduction to kind N takes 3.5 to 7 minutes at these sizes, and a pair of runs 2.5 to 5 minutes,
  with three jobs sharing the machine. It is minutes, not seconds, to regenerate a derived reference.

## 2. Lindal's own profile, tabulated more finely

His profile as it is, not smoothed and without the offset: `ln T` linear in `ln p` between his rows, as the
fit reads it, his own rows kept, at 4 and 8 points per layer (363 and 663 levels). Run to both targets, the
second added to the one the review asked for.

| | 3.0 S (2.4 S) | 74.2 S (71.1 S) |
|---|---|---|
| Pressure identity at 66 levels, 4 and 8 per layer | 4.53e-3, 1.35e-3, 6.57e-4 | 7.13e-4, 5.56e-4, 2.70e-4 |
| 4 per layer minus his 66 levels, largest to 1 mbar (K) | 1.349 at 6.0 mbar | 0.545 at 5.3 mbar |
| 8 minus 4 per layer (K) | 0.149 | 0.037 |
| 8 per layer minus his 66 levels (K) | 1.279 (RMS 0.410) | 0.536 (RMS 0.171) |
| The same at his own 66 levels (K) | 2.132 at 6.30 mbar | 0.932 at 3.16 mbar |
| His 66 levels minus the limit (K) | 1.209 | 0.528 |

- **This is the error in `voyager_fit_2`'s operator.** The fit linearizes about runs from his 66 levels. Those
  runs are off by 1.2 K on layer means at 3.0 S near 6 mbar (2.1 K at a level), 0.5 K at 74.2 S, and 0.08 K
  RMS below 100 mbar at either. The radio errors there are 5 to 10 K.
- **It is not the smoothing.** The smoothed reference at 2 per layer minus his own profile at 8 is 0.48 K at
  3.0 S, the size of the 2-per-layer run's own truncation (§1).
- By decade at 3.0 S, 8 per layer minus 66 levels, RMS (largest): 0.08 (0.13) K to 100 mbar; 0.42 (1.05) to
  10 mbar; 0.58 (1.28) to 1 mbar; 0.34 (0.61) above.

## 3. Acceptance 2 and 4 again

**Closure (acceptance 2), bound 0.1 K.** The product minus the prediction (a run of Lindal's own profile plus
the offset), largest to 1 mbar:

| The product at | The prediction from | 3.0 S (K) | 74.2 S (K) |
|---|---|---|---|
| 2 per layer (Step 1) | his 66 levels | 1.476 | 0.540 |
| 8 per layer | his 66 levels | 1.258 | 0.512 |
| 2 per layer | his own profile at 8 per layer | 0.487 | 0.141 |
| **8 per layer** | **his own profile at 8 per layer** | **0.034** | **0.043** |
| the limit | the limit | 0.037 | 0.044 |

Closure holds to 0.04 K when the product and the prediction are tabulated alike. Step 1's failure was the
prediction's 66-level run, not the product.

**The reference swap (acceptance 4), bound 1 K.** The swap's product minus Lindal's, both at the same
tabulation:

| Both at | 3.0 S, largest to 1 mbar (K) | RMS (K) | Layers over 1 K | 74.2 S, largest (K) |
|---|---|---|---|---|
| 2 per layer (Step 1) | 2.020 at 16.8 mbar | 0.685 | 9 of 62 | 0.632 |
| 4 per layer | 1.464 | 0.496 | 6 of 62 | 0.651 |
| 8 per layer | 1.185 | 0.404 | 2 of 62 | 0.657 |
| the limit | 0.919 at 15.0 mbar | 0.314 | 0 of 62 | 0.663 |

- **At 3.0 S more than half of the failure was tabulation.** 1.1 K of the 2.0 K goes; 0.9 K stays at the
  limit, just inside the bound. At 8 per layer two layers are still over 1 K.
- **What stays is the two fits' different winds,** which tabulating the product cannot change. It is the size
  of the error in the Lindal-referenced fit's operator (§2), and in the same place. I have not shown that one
  is the other; a refit from finely tabulated anchors would.
- **74.2 S does not change:** 0.63 to 0.66 K at every tabulation.
- **Above 1 mbar** the two products differ by 4.7 K at 3.0 S and 1.9 K at 74.2 S at every tabulation. That is
  not tabulation either.

## 4. The stability change, sized and not built

The ruled change (REVIEW_22_step1 §6 item 3): the fit's one-sided stability rows at every latitude the product
delivers, strict against the dry adiabat for normal hydrogen, acting on the shear only, the level offset read
off afterwards. Sized from `voyager_fit_2`'s final linearization (`tests/step22_1b/size_stability.py`).

**How many rows.** The 71 latitudes of the product's section by the 75 layers of the wind grid: 5325 rows.
The fit has 225 stability rows now, at its three targets, of 555 rows in all. The four profile latitudes are
not on the section's 2.5 deg grid; in this sizing the fit's present rows at its targets are kept as they are.

**What is superadiabatic now.** Strict, with no allowance for the reference's own excess, layer by layer:

| Section | Superadiabatic layers of 5325 | Where | Largest excess |
|---|---|---|---|
| The product (fitted wind, derived reference) | 52, at 14 latitudes | 45.0 to 77.5 N, 708 to 1259 mbar | 0.0162 |
| Lindal's anchor at full resolution, fitted wind | 29 | 45.0 to 77.5 N, 631 to 1122 mbar | 0.0200 |
| Lindal's anchor, the initial hypothesis | 124 | 87.5 S to 87.5 N, 501 to 1122 mbar | 0.0448 |

- Step 1 counted 104 points on a 160-level grid; by layer of the wind grid, as the rows would see them, they
  are 52. Another 39 layers lie within one hinge width (0.005) of the adiabat.
- The initial hypothesis has more than the fitted wind, and at every latitude. That section predates this
  step and its date is not recorded in the file.

**The linear estimate.** The final linearization with the 5325 rows added, the softened hinge relinearized on
the linear prediction until it settles (6 sweeps), `σ` and width 0.005 as the control file has them, Huber's
weights as they stand.

| Quantity | Change | For scale |
|---|---|---|
| Superadiabatic layers left | 0 of 52 (the largest excess becomes -0.0070) | the hinge holds a layer about one `σ` inside the adiabat |
| Wind, north of 40 N, 500 mbar to 1.3 bar | at most 0.92 m/s | the wind there is up to 145 m/s |
| Wind, 500 mbar to 1.3 bar, every latitude | at most 1.27 m/s, RMS 0.28 m/s | |
| Wind, 0.2 mbar to 1.3 bar | at most 3.56 m/s, at 5.5 N and 0.50 mbar | at most 0.30 of the posterior sd |
| Delivered T at the three targets, the shear's part | 0.41, 0.38, 0.43 K at 31.2 S, 74.2 S, 3.0 S | 1 K materiality |
| A layer's slope `d ln T / d ln p` | at most 0.0237; mean -0.0193 over the 52 layers | their mean excess was 0.0059 |
| Temperature across one layer | at most 0.34 K | |
| Temperature accumulated down a column through the adjusted layers | at most 1.54 K | |
| The level offset read off afterwards | at most 0.25 K, at 1189 mbar | its sd there is about 2 K |
| Each group's own misfit, before to after | radio 13.56 to 13.61, 12.82 to 12.85, 20.61 to 20.61; IRIS 110 mbar 2.59 to 2.57, 290 mbar 1.38 to 1.55, 730 mbar 1.33 to 1.69 | |

- **The change is under materiality in the wind and at the targets.** In the adjusted columns the temperature
  moves by up to 1.5 K at the bottom of the region, which is the adjustment itself.
- **It overshoots.** The slopes fall by 0.019 where the excess was 0.006, because the hinge of the control
  file pushes each layer to about 0.007 inside the adiabat. "Strict" as ruled is satisfied; a narrower hinge
  would move less. That is a choice for Step 2.
- **It reaches the equator weakly:** 3.6 m/s at 0.5 mbar near 5 N, through the prior's correlations, and
  0.4 K at 3.0 S. The IRIS misfits at 290 and 730 mbar rise by 12 and 27 percent.
- The wind file's grid runs to 10 bar, below every observation; the largest change anywhere on it is 9.1 m/s
  there, at 2.5 N, where the shear is held at its edge value.
- This is one linearization. A refit would iterate it with forward runs.

**The cost per pass.**
- The solve: 1.2 s with 5880 rows, against 0.03 s with 555. Huber's rule repeats a solve up to 30 times; the
  constraint's rows are exempt from it.
- The delivered profiles at 71 latitudes: one section, two marches, 152 s here. The section made again equals
  the product's exactly.
- The balance weights on the section's 153 labels: 335 s here with another job running. A pass computes them
  now on a target's labels as part of its 5 minutes.
- So about 5 to 8 minutes a pass beside the present 5 for a Lindal-referenced fit, more if the anchors are
  tabulated more finely.

**A wind built by hand, stabilized by the same solver with no observations.** What it takes, from reading
`driver.py`:
- A control file with a reference and no targets and no IRIS. The driver assumes at least one target in four
  places: the runs of a pass, the levels it takes from the first target's run, the stopping test, and the
  stability constraint's own list of latitudes. Each needs a branch for the section in place of the targets.
- The prior mean is the given wind, so the wind must sit on the fit's basis. **It does not, exactly.** The
  initial hypothesis projected onto the basis, as the fit starts from it, and rebuilt, differs from the given
  wind by up to 9.5 m/s between 100 mbar and 1.3 bar, 38.8 m/s to 1 mbar, and 40.6 m/s at 11 S and 0.22 mbar
  (RMS 4.1 m/s). So either the stabilized wind is the given wind plus the solve's change, written on the
  given wind's own grid, or the hand-built wind is first replaced by its projection. To rule (§6).
- The prior's spread decides how far the solve may move the wind. With no observations the fit's own prior,
  several K in temperature, lets the stability rows act almost freely.

**A forward run reporting its smallest stability margin.** What it takes, from reading `forward/transfer.py`,
`forward/production.py` and `tools/section/section.py`:
- The delivered `p` and `T` and the run's composition are in hand where the product is written, and
  `lib.heat_capacity.mixture_cp` gives `κ` for normal hydrogen. The margin is `κ - d ln T / d ln p` between
  delivered levels.
- Add to kind `profile` one variable, the margin by layer, and two attributes, the smallest margin with its
  pressure and the count of superadiabatic layers; print them at the end of a run. The section writes the
  same by latitude. No physics changes, and the cost is negligible.
- It is a change to the forward model's product and its schema, so it belongs to Step 2, not here.

## 5. What this says about Step 2

- **The product's tabulation.** 2 points per layer is not enough at the equator: 0.63 K. 8 per layer leaves
  0.15 K, and first-order convergence makes each further halving cost a doubling of levels.
- **The fit.** `voyager_fit_2`'s operator is in error by up to 1.2 K at 3.0 S from the same cause, and the
  swap's remaining 0.9 K is consistent with it. A refit from finely tabulated anchors would carry the
  stability rows in the same pass, as the review's §6 foresees.
- **The cause is in the forward run's vertical,** not in the anchor. A run converging at first order in its
  anchor's spacing will ask for a thousand levels to reach 0.1 K at the equator. Where in the run the first
  order comes from I have not looked; that is a diagnosis and needs the author's approval.

## 6. For a ruling

1. **The tabulation.** Set the product's reference at 8 points per layer and accept 0.15 K at 3.0 S; or look
   into why the forward run converges only at first order before choosing. A second-order run would make 2
   per layer enough.
2. **The refit.** `voyager_fit_2` made again from finely tabulated anchors, with the stability rows at every
   delivered latitude, as Step 2? The operator's error is 1.2 K at 3.0 S near 6 mbar and under 0.1 K below
   100 mbar.
3. **The stability rows.** Two choices the sizing turned up: the hinge's width (the control file's 0.005
   overshoots by about that much), and whether a hand-built wind is stabilized on its own grid or on the fit's
   basis, which it does not fit to better than 10 m/s below 100 mbar.

## 7. The working tree

- **Changed in this step:** `src/casspian/tools/wind/estimation/reference.py` (the points-per-layer argument;
  an option to tabulate a reference without smoothing it, used by §2).
- **New:** `tests/step22_1b/` (three scripts), this report, one figure.
- **Not for commit:** twelve run directories `forward/step22_1b_*`; the derived references under
  `reports/step22_1b/`, which is ignored. By the review's ruling 4 the derived references under
  `fits/voyager_fit_2/` and the smoothed-only run directories are not committed either; they are still on
  disk.
- **One accident, repaired.** A timing test in the sizing script wrote over the product's section while it was
  open and left it empty. I regenerated it with `casspian-section`; the timing now uses a scratch copy, and
  the section made again equals the regenerated one exactly.
- Lindal's ten registered files are unchanged by md5. No regression was run: no computed value of an accepted
  product can have changed.
