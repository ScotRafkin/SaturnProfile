# REPORT 23, Step 0. Cloud-tracked winds and the reference wind, sized before anything is built

Coding agent, 2 December 2026. Specification: `docs/specs/SPEC_23_Cloud_Winds.md` v0.3, section 3. Message acted
on: `reports/MESSAGE_23_step0.md`. No code of the package is changed. Scripts under `tests/step23_0/`; logs under
`reports/step23_0/` (ignored by git): `sizing.log`, `reference_wind_runs.log`, `gradient_term.log`, `radii.log`.
Figures: `reports/figures/step23_0_reference_wind.png` and `step23_0_level_change.png`.

**Nothing blocks the build. Four results differ from what the specification expects or need a ruling before Step 1.**

- **The level change is small.** Placing the cloud wind at 707 mbar in place of 398 mbar moves the wind by 13 m/s
  at most near the equator and 1.4 m/s RMS at mid-latitudes, where section 2a expects about 40 and 10 m/s.
- **The temperature rows see the reference wind at the 0.05 K bound, not under it.** A uniform 10 m/s gives
  0.052 K at 3.0 S against 0.05 K; a 50 m/s change in the ring shadow gives 0.17 K there. The linear operator
  carries none of it.
- **The source's kind W file has no home a fit can name.** It exists only inside a run's built inputs, which git
  does not track, and its observed values are the table's rows carried to a 0.5 deg grid.
- **The two-scale prior is credible in the ring shadow.** It gives 400 to 410 m/s with an sd of 51 m/s in the
  middle. The jet part alone falls to 248 m/s there.

The eight keys are all needed and none is added (section 9).

## 1. The source, read

Sanchez-Lavega, Rojas and Sada (2000), Icarus 147, 405. Pages are the journal's.

| What | As the paper states it | Page |
|---|---|---|
| Level | "somewhere between 0.5 and 1 bar" outside stormy epochs, after Tomasko et al. (1984); a spread of tracer heights across it would scatter the wind by about 15 m/s | 418 |
| What was measured | 2074 wind vectors, Voyager 1 (5 to 12 November 1980) and Voyager 2 (19 August to 4 September 1981), green filter, pairs about 10 h apart; System III; latitude planetographic | 406 to 409 |
| Smoothing | loess, its window "0.3 to 2.5%" of the points, then the mean of the loess values in 0.5 deg bins (Eq. 5). No width in degrees is given | 409 |
| `u_rms` | the standard deviation of the measurements in each bin about the bin's mean, with N - 1 (Eq. 6) | 409 |
| Count per bin | not in Table II. Fig. 1 is a histogram per 1 deg, not digitized | 407, 411 |
| Navigation error | about 10 m/s and 0.5 deg for one target; worst case with pointing 17 m/s and 0.6 deg. For the mean of a 1 deg box: 3 m/s statistical (N = 20) and 3 m/s navigation (10 frames) | 408, 409 |
| Rejected | 16 measurements more than 25 m/s from a linear fit in their box | 409 |

- **The window in degrees, computed.** 0.3 to 2.5 percent of 2074 is 6 to 52 points. At the mean density (15.8 per
  degree over the 130 deg the table covers) that is 0.4 to 3.3 deg full width. It varies with the local density and
  the paper does not say which percentage was used where.
- **Is `u_rms` with independent bins a fair error for a bin mean?** Two independent 0.5 deg bins at the median
  `u_rms` (10.7 m/s) give 7.6 m/s for a 1 deg box. The paper's own estimate for that box is 4.2 m/s. The budget is
  1.8 times the paper's, generous as section 5 note 3 intends.
- **A count is not recoverable from the table.** The average is 7.9 measurements per bin.
- These go into the property file's comments in Step 1, with the pages. The present comments say the source
  "states no pressure", which is wrong and is to be corrected there.

## 2. The data as rows

- **The file.** `forward/lindal_iris_v_sl_ii_110/inputs/lindal_iris_v_sl_ii_110_wind_source.nc`, kind W, made by
  `casspian-wind-from-curve`. Its level column (1 bar, the file's `observation_level_Pa`) carries the flags:
  **262 observed, 30 interpolated, 69 extrapolated.** Every other pressure is flagged
  `extended_by_source_assumption`.
- **The table** has 260 rows, 70.9 S to 80.7 N planetographic. The file's grid is 0.5 deg planetocentric, so the
  262 observed values are the rows carried to the grid by the tool's interpolant inside each run of rows.
- **No bridged value is among them.** Every observed value lies between two rows no more than 1.10 deg apart
  (the table's step is 0.50; the widest pair is at 64.6 S (60.0 S)), and within 0.40 deg of a row.
- **One row gives no observed value:** 20.6 S (16.9 S), a row alone between two gaps.
- **Their errors:** median 10.7 m/s, 6.2 to 17.5 m/s from the 10th to the 90th percentile, 0.9 to 23.0 m/s in
  all, every one finite.

Where there are no rows, planetographic with planetocentric in parentheses:

| From | To | Nodes | Flag |
|---|---|---|---|
| 90.0 S (90.0 S) | 71.1 S (67.5 S) | 46 | extrapolated |
| 29.4 S (24.5 S) | 28.2 S (23.5 S) | 3 | interpolated |
| 21.9 S (18.0 S) | 19.0 S (15.5 S) | 6 | interpolated |
| 17.2 S (14.0 S) | 15.4 S (12.5 S) | 4 | interpolated |
| 10.5 S (8.5 S) | 2.5 S (2.0 S) | 14 | interpolated, the ring shadow |
| 7.4 N (6.0 N) | 8.7 N (7.0 N) | 3 | interpolated |
| 80.9 N (79.0 N) | 90.0 N (90.0 N) | 23 | extrapolated |

**For a ruling (section 10, point 3).** The observed values are resampled rows, not the rows: a grid value differs
from its nearest row by 4.6 m/s RMS and 26 m/s at most, on the jets' flanks. The count is almost the same (262
against 260), so the weight is too.

## 3. The basis

The cloud curve projected on cubic B-splines in planetocentric latitude, zero at the poles, by weighted least
squares on the 262 observed rows.

| Step | Functions | Residual RMS, largest | Over the bins' errors: RMS, largest | Bins over their error |
|---|---|---|---|---|
| 2.5 deg (the shear's) | 73 | 4.9, 24.4 m/s | 0.40, 1.83 | 7 |
| **1.5 deg (half the jet length)** | 121 | 2.9, 14.9 m/s | 0.23, 0.99 | 0 |
| 1.0 deg | 181 | 2.0, 9.1 m/s | 0.16, 0.69 | 0 |
| 0.75 deg | 241 | 1.4, 6.6 m/s | 0.11, 0.43 | 0 |

- **The first step passes, at its limit.** The residual is under every bin's error at 1.5 deg, but the largest is
  0.99 of it: the jet at 77.9 N (75.5 N), whose peak the basis lowers by 15 m/s against an error of 15.1 m/s.
- At 1.0 deg the largest is 0.69. The step is computed from the jet length, so a finer basis means a shorter jet
  length, not a new key.

## 4. The gaps under the prior

A linear calculation from the cloud rows alone: zero mean, broad 200 m/s over 30 deg plus jet 60 m/s over 3 deg,
Matérn 5/2, zero at the poles, on the 1.5 deg basis. The shear is held at `voyager_fit_3`'s, so the rows speak of
the wind at 398 mbar. The level error is included.

- **At the bins:** residual over the source's error 0.29 RMS; posterior sd 5.9 m/s (median).
- **The basis carries the prior:** against the same calculation with no basis the mean is within 2.9 m/s and the
  sd within 2.3 m/s.

**The ring shadow,** 10.5 S (8.5 S) to 2.5 S (2.0 S), mean and sd in m/s:

| Latitude | Two scales | The jet part alone | The bridge held now |
|---|---|---|---|
| 11.1 S (9.0 S), last row | 362 ± 13 | 344 ± 13 | 371 |
| 9.9 S (8.0 S) | 379 ± 28 | 315 ± 27 | 386 |
| 8.7 S (7.0 S) | 391 ± 42 | 275 ± 41 | 398 |
| 7.4 S (6.0 S) | 400 ± 51 | 248 ± 48 | 410 |
| 6.2 S (5.0 S) | 410 ± 52 | 250 ± 49 | 420 |
| 5.0 S (4.0 S) | 420 ± 46 | 285 ± 44 | 428 |
| 3.7 S (3.0 S) | 431 ± 34 | 343 ± 33 | 433 |
| 2.5 S (2.0 S), first row | 439 ± 16 | 405 ± 16 | 436 |

- **What the broad part does.** With it the estimate crosses the shadow near the PCHIP bridge, 4 to 10 m/s below
  it. Without it the estimate falls 150 m/s toward zero in the middle, as section 1 item 5 foresaw.
- **The Smith points in the shadow, not used:** 9 points, 10.3 S to 7.5 S. They sit 51 m/s below the two-scale
  mean on average (55 m/s RMS, 1.8 posterior sd RMS, 3.1 at most).
- **Most of that is an offset between the two reductions.** Just south of the shadow, where the table has rows,
  the Smith points sit 46 m/s below the same estimate (3 points). With that offset taken off, the points in the
  shadow miss by 20 m/s RMS, 0.6 of the posterior sd. I have not looked into why the reductions differ there.
- **Credible, so no other values are proposed.** The sd in the middle, 51 m/s, is the jet part's amplitude less
  what the edges still tell.

**The poleward ends,** mean and sd in m/s:

| Latitude | Two scales | The jet part alone | The polar rule held now |
|---|---|---|---|
| 81.7 N (80.0 N) | 5 ± 29 | 4 ± 28 | 10 |
| 83.8 N (82.5 N) | 6 ± 61 | 1 ± 54 | 10 |
| 85.9 N (85.0 N) | 4 ± 65 | 0 ± 58 | 8 |
| 87.9 N (87.5 N) | 2 ± 50 | 0 ± 47 | 5 |
| 73.3 S (70.0 S) | -8 ± 51 | -5 ± 45 | -7 |
| 75.4 S (72.5 S) | -8 ± 73 | -2 ± 58 | -6 |
| 81.7 S (80.0 S) | -10 ± 84 | 0 ± 60 | -2 |
| 85.9 S (85.0 S) | -7 ± 74 | 0 ± 58 | 0 |

- **The means are sensible and the uncertainty is large:** 60 to 84 m/s poleward of the last row, more with the
  broad part than without. The delivered wind's sd there will be that, where it is now zero.
- **The small gaps:** sd at most 11 to 26 m/s, the mean within 4 to 8 m/s of the bridge.

Figure: `step23_0_reference_wind.png`, the whole curve first, then the shadow and the two ends, with the Smith
points and the Ingersoll and Pollard curve drawn for comparison only.

## 5. The level change

From `voyager_fit_3`'s wind read with the spline. The nominal level is 707.1 mbar, 0.574 in `ln p` below the
reference level (398.1 mbar); the range is 0.693 in `ln p`.

With the shear held, the wind changes by the same amount at every pressure, so the map is a curve in latitude
(figure `step23_0_level_change.png`).

| Band, planetocentric | Change of the wind: RMS, largest | Level error, `abs(d) / sqrt(12)`: median, largest |
|---|---|---|
| within 10 deg of the equator | 6.6 m/s, -13.4 at 6.8 S (5.5 S) | 2.0, 4.4 m/s |
| 10 to 30 deg | 3.8 m/s, +9.2 at 14.8 N (12.0 N) | 0.8, 2.6 m/s |
| 30 to 60 deg | 1.4 m/s, +5.1 at 50.7 N (45.0 N) | 0.2, 1.6 m/s |
| 60 to 85 deg | 1.0 m/s, -2.4 at 76.2 N (73.5 N) | 0.2, 0.8 m/s |

- **This is three to seven times smaller than section 2a expects** (about 10 m/s at mid-latitudes, up to 40 near
  the equator). `voyager_fit_3` has little shear between 398 and 707 mbar. A change well beyond this in Step 1
  would be reported first, as acceptance 6 asks, against these numbers.
- **The shear there is poorly known near the equator.** `voyager_fit_3`'s posterior sd of the wind at 1 bar is
  27 m/s within 10 deg of the equator and 4 to 7 m/s elsewhere. The level change is inside that.
- **The level error is small beside the source's own:** median 0.4 m/s against 10.7 m/s at the observed bins, and
  over `u_rms` at none of the 262. Leaving it out moves the posterior mean by 0.4 m/s at most. It is kept: it is
  rank one, common to every latitude, and it is remade each pass.

## 6. The temperature rows and the reference wind

`voyager_fit_3`'s final state, the reference wind changed with the shear held, and the three targets run again
(2 points per layer, the spline reading). Largest change in layer mean temperature to 1 mbar:

| Change of the reference wind | 31.2 S | 74.2 S | 3.0 S |
|---|---|---|---|
| 10 m/s at every latitude | 0.041 K | 0.034 K | **0.052 K** |
| a 10 m/s jet at the equator, 3 deg sd | 0.002 K | 0.002 K | 0.037 K |
| a 10 m/s jet at 45 S, 3 deg sd | 0.000 K | 0.008 K | 0.000 K |
| a 50 m/s jet at 5 S, in the ring shadow | 0.026 K | 0.026 K | 0.173 K |

- **The linear operator carries none of it.** The radio rows' `H` has a column for each shear coefficient and
  none for the reference wind. The balance weight is remade from the pass's wind, so the forward runs see it.
- **Against section 1 item 9's bound of 0.05 K for 10 m/s: 0.052 K at 3.0 S, at the bound and not under it.** The
  other two targets are under it.
- **What it means.** The fit would still converge on the right temperatures, since the runs are remade each pass.
  The solve of one pass would not know that moving the reference wind moves a row, and the posterior covariance
  would leave that coupling out. Where the reference wind is free to move by 50 m/s, the shadow, that is 0.17 K at
  3.0 S against a radio floor of 0.3 K.
- **The gradient rows too, not in the specification.** Their operator holds the wind's own latitude derivative
  (`gradient.wind_term`), so the reference wind enters at first order with no column. Sized the same way: a 10 m/s
  change moves a row by 0.12 of its error at most; the 50 m/s jet in the shadow by 0.45 of it at 9.9 S (8.0 S).

For a ruling (section 10, point 2).

## 7. The 100 mbar radii, a check only

The measured radius is Lindal's Fig. 9 altitude (SPEC_17's digitization) on his reference geoid. He gives no error
bar on a point; 4 km is used (his geoids fit the isobars to 3 to 4 km; the equatorial radius is ± 4 km), with his
polar radius's 10 km beside it. Delivered is the spline product of `voyager_fit_3`.

| Occultation | Measured radius | Delivered | Delivered minus measured | In errors of 4 km (10 km) | SPEC_17, hypothesis 1 |
|---|---|---|---|---|---|
| 36.3 N (30.8 N), the reference | 58515.4 km | 58516.2 km | +0.8 km | +0.2 (+0.1) | +0.8 km |
| 3.0 S (2.4 S) | 60352.7 km | 60355.3 km | +2.5 km | +0.6 (+0.3) | +3.3 km |
| 31.2 S (26.1 S) | 58963.3 km | 58969.9 km | +6.6 km | +1.6 (+0.7) | +8.4 km |
| 74.2 S (71.1 S) | 54955.4 km | 54961.4 km | +6.0 km | +1.5 (+0.6) | +7.1 km |

The southern surface is still 6 to 7 km high, 1.5 errors of 4 km. Nothing of this enters a fit.

## 8. The fit's forward runs with the spline

**What changes in the driver.** Four places, all in `tools/wind/estimation/`:

1. **The runs' namelists.** `copy_run` writes `[wind] vertical_reading` into every namelist it makes: the targets'
   runs, the tabulation tests' and the two marches. The section tool already takes the reading from its namelist.
2. **The shear as the forward run sees it.** `Basis.x_matrix_forward` now gives the node difference over a cell,
   which is the linear reading. The stability rows and `H_forward` use it. With the spline it becomes the spline's
   own derivative at each label, which is linear in the node winds: one matrix from the nodes.
3. **The gradient rows' wind term** reads the wind linearly in `ln p` (`gradient.wind_term`), and so does
   `lindal_wind.balance_weight`. Both take the wind's value, not its shear, so the two readings differ there by
   0.25 m/s at most (REPORT_22_step2c section 3). Proposed: left as they are, and said so.
4. **The tabulation rule's wording.** Its comment says a run converges at first order. With the spline it is
   second order, so 8 against 4 overstates the error of the run at 8 by three times. The rule itself is unchanged
   and picks 2.

**The cost of a pass,** timed as the driver makes one now at 2 points per layer, 10 workers:

| Part | Time |
|---|---|
| The three targets' runs alone (spline reading) | 163 s |
| A whole linearization: the runs, the product's reference, two marches to 74 latitudes, the weights | 991 s |
| The solve, 599 rows and 1533 coefficients | 2 s |

- **About 17 minutes a pass,** and 3 minutes for each tabulation test. `voyager_fit_3` took 7.4 h at 8 points per
  layer. With 8 to 10 passes `voyager_fit_4` should take about 3 hours.
- The cloud winds add 262 rows and the reference wind 121 coefficients. Neither needs a forward run.
- The timed pass used the linear reading, which the driver has now; the reading does not change the work.

## 9. The keys

All eight are needed. No further key, variable or schema change is asked for.

| # | Where | Proposed name | Value for `voyager_fit_4` |
|---|---|---|---|
| 1 | the source's property file, `[observation_level]` | `range_Pa` | `[5.0e4, 1.0e5]` |
| 2 | control file, `[reference_wind]` | `broad_amplitude_ms` | 200.0 |
| 3 | | `broad_latitude_correlation_deg` | 30.0 |
| 4 | | `jet_amplitude_ms` | 60.0 |
| 5 | | `jet_latitude_correlation_deg` | 3.0 |
| 6 | control file, `[[wind]]`, one entry per dataset | `data` | the kind W file |
| 7 | | `properties` | `data_static/winds/sanchezlavega2000.toml` |
| 8 | control file, `[fit]` | `vertical_reading` | `"spline"`; linear where absent |

- **`data` and `properties`** are the names `[gradient]` already uses for the same two things.
- **`range_Pa` sits beside `value_Pa`,** which older tools read and the fit does not. A dataset whose level is
  known gives a range of zero width.
- **`[reference_wind]` holds either `spread_ms = 0.0` or the four,** not both. `voyager_fit_3`'s control file
  keeps `spread_ms` and gives `voyager_fit_3`.
- **Which column of the kind W file holds the observations** needs no key: the rows are the values flagged
  `observed`, wherever they are.
- **Not keys, as the specification lists:** the nominal level, the level error, the form (the shear prior's
  `latitude_form`), the basis step, the withheld bands (an argument of the test script).

## 10. For the review

Nothing blocks. Four points want a ruling before Step 1:

1. **The level change is 13 m/s at most, not 40** (section 5). Is the expectation in acceptance 6 to be these
   numbers?
2. **The temperature rows see 10 m/s of reference wind at 0.052 K, at the 0.05 K bound** (section 6). Either the
   rows are remade by the forward runs as now, with the coupling left out of one pass's solve and of the posterior
   covariance; or a derivative is written. The weight goes as the absolute rotation, so the column would be the
   path integral of `w s / (Omega_abs r cos(phi))` on the reference wind's basis, checked against the four runs
   of section 6. The gradient rows' wind term would get its column the same way. Which?
3. **Where the source's kind W file lives** (section 2). It is now a run's built input, not tracked. A fit needs a
   path that does not belong to a run. And: are its 262 resampled values the observations, or the table's 260
   rows at their own latitudes?
4. **The key names** of section 9.

Also noted, no ruling asked: the 1.5 deg basis lowers the 77.9 N jet's peak by 15 m/s, just inside its error
(section 3); the Smith points sit 46 m/s below the table's bins beside the shadow, not looked into (section 4).
