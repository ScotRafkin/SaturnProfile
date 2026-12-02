# REPORT 22, Step 2. `voyager_fit_3` and its product

Coding agent, 2 December 2026. Specification: `docs/specs/SPEC_22_Blended_Product.md` v0.7, section 3b. Reviews
acted on: `reports/REVIEW_22_step1b.md` section 7 and `reports/REVIEW_22_step2_stop.md` section 6. This report
replaces the stop report of 1 December (reviewed in REVIEW_22_step2_stop; a copy is kept at
`reports/step22_2/REPORT_22_step2_stop_as_reviewed.md`). Logs under `reports/step22_2/` (ignored by git):
`fit_voyager_fit_3.log`, `build.log`, `acceptance.log`, `summary.json`. Scripts under `tests/step22_2/`.

**`voyager_fit_3` ran to its end under the v0.7 stopping rule and the 5 bounded acceptance checks pass. Two things
are reported before anything else, as section 3b asks, and nothing has been done beyond measuring them.** Nothing
is committed.

- **The wind changed by more than "a few meters per second" near the equator above 30 mbar:** up to 26 m/s at
  10 mbar and 32 m/s at 1 mbar, at 2.5 S planetocentric. Away from there the change is small (RMS 0.3 to 2.7 m/s
  below 10 mbar).
- **The delivered temperature changed about as expected at 3.0 S (1.16 K against about 1 K) and a little more than
  expected elsewhere (0.61 K at 31.2 S against 0.5 K).**
- **Between delivered levels the product is far over the adiabat in places:** 295 level pairs, the largest excess
  0.74 at the equator at 7 mbar, a step of 1.27 K between adjacent levels. This is not new with this fit: the
  product of `voyager_fit_2` at the same tabulation has 375, the largest 0.85 at the same place. It is reported
  with its size as acceptance 3 asks; it was not known at this size before.

## 1. For a ruling first

### 1.1 The change from `voyager_fit_2` in the wind

`voyager_fit_3` minus `voyager_fit_2`, on the wind file's grid (expected: a few m/s):

| Band | Largest, m/s | Where (planetocentric) | RMS, m/s | Posterior sd there, m/s |
|---|---|---|---|---|
| 500 mbar to 1.3 bar | 2.1 | 5.0 N, 1259 mbar | 0.3 | 39.7 |
| 100 to 500 mbar | 5.2 | 2.5 N, 100 mbar | 0.4 | 107 |
| 10 to 100 mbar | 26.0 | 2.5 S, 10 mbar | 2.7 | 521 |
| 1 to 10 mbar | 32.1 | 2.5 S, 1 mbar | 6.5 | 926 |
| 0.2 to 1 mbar | 45.4 | 2.5 S, 0.22 mbar | 8.7 | 1155 |

- The change is confined to about 10 degrees either side of the equator and grows upward
  (`reports/figures/step22_2_section.png`, right panel). The fitted wind at 2.5 S falls from 339 to 313 m/s at
  10 mbar.
- It is about 5 percent of the wind's own posterior standard deviation there, or less. It is still well beyond a few m/s.
- Above the data (above 0.2 mbar) the two winds differ by up to 165 m/s at the top of the file, where the
  posterior sd is 3000 m/s.
- I have not looked for the cause. The 3.0 S target's rows are where Step 1b found `voyager_fit_2`'s operator
  carrying about 1.2 K of tabulation error; whether that accounts for the wind change is not measured.

### 1.2 The change in delivered temperature

The product of `voyager_fit_3` minus the product of `voyager_fit_2` made again at the same 8 points per layer, on
layer means (expected: about 1 K at 3.0 S between 30 and 5 mbar, under 0.5 K elsewhere):

| Latitude, planetographic (planetocentric) | Largest to 1 mbar, K | At | RMS, K | Largest above 1 mbar, K |
|---|---|---|---|---|
| 36.3 N (30.8 N) | 0.28 | 7.5 mbar | 0.11 | 1.32 |
| 31.2 S (26.1 S) | 0.61 | 7.5 mbar | 0.21 | 2.35 |
| 74.2 S (71.1 S) | 0.47 | 7.5 mbar | 0.17 | 1.68 |
| 3.0 S (2.4 S) | 1.16 | 15.0 mbar | 0.37 | 4.62 |

- The two sections on isobars to 1 mbar, 71 latitudes: largest difference 1.29 K, RMS 0.25 K.
- Above 1 mbar the change follows the level offset, which moved by 1.33 K at 0.3 mbar where its posterior sd is
  13.0 K.

### 1.3 The excess between delivered levels

On the layers of the wind grid the outcome holds (section 3). Between delivered levels, at 8 points per layer:

| Band | `voyager_fit_3` product: pairs over, smallest margin | `voyager_fit_2` product, same tabulation |
|---|---|---|
| 1 to 3 mbar | 11, -0.110 | 8, -0.087 |
| 3 to 30 mbar | 128, -0.744 | 125, -0.851 |
| 30 to 300 mbar | 0, +0.077 | 0, +0.076 |
| 300 mbar to 1.3 bar | 156, -0.057 | 242, -0.140 |
| All (of 42742 pairs) | 295 at 56 latitudes, -0.744 at the equator, 7 mbar | 375, -0.851 at the equator, 7 mbar |

- As temperature across a pair of levels: largest 1.27 K, median 0.035 K.
- The four runs: 36.3 N none over (smallest margin +0.0053 at 800 mbar); 31.2 S 9 over (-0.058 at 1130 mbar);
  74.2 S 5 over (-0.014 at 3 mbar); 3.0 S 14 over (-0.716 at 7 mbar).
- It shows as a sawtooth from level to level in the delivered profile at 3.0 S between about 5 and 12 mbar, in both
  products (`step22_2_profiles.png`, lower right). The rows of the fit act on wind-grid layers and do not see it.
- The stability figure covers only the levels below 100 mbar, so it does not show the 3 to 30 mbar band. I left the
  figure as the script made it.
- Cause not diagnosed; a diagnosis needs the author's approval.

## 2. The run

- First run started 19:32 on 1 December and stopped at about 21:15 on an error of mine: when the tabulation rule
  raised the points per layer inside a pass, the pass compared delivered temperatures on two sets of levels. Fixed
  in `driver.iterate` (the change is then taken on the wind grid's layer means). No checkpoint had been written;
  restarted from the beginning at 21:45. The crashed log is `reports/step22_2/fit_voyager_fit_3_crash1.log`.
- The fit: 26744 s (7.4 h), finished 05:10 on 2 December. First fit 4 passes, second fit 2 passes. Product build
  1239 s. Under the twelve hours named in the review.
- IRIS systematic parts, per radian: 110 mbar 0.0475, 290 mbar 0, 730 mbar 0.

### 2.1 The tabulation, tested after every pass

Largest difference in layer mean temperature between n and n/2 points per layer, K; tolerance 0.2 K:

| Where | n against n/2 | 31.2 S | 74.2 S | 3.0 S |
|---|---|---|---|---|
| the first pass | 2 against 1 | 0.138 | 0.187 | 0.145 |
| after pass 1 | 2 against 1 | 0.151 | 0.177 | **0.627** |
| after pass 1 | 4 against 2 | 0.072 | 0.078 | **0.291** |
| after pass 1 | 8 against 4 | 0.035 | 0.036 | 0.140 |
| after passes 2, 3, 4 | 8 against 4 | 0.034 | 0.038 to 0.039 | 0.137 |
| second fit, after passes 1, 2 | 8 against 4 | 0.034 | 0.038 | 0.137 |

- The starting wind passes at 2; the fitted wind needs 8, as Step 1b's numbers predicted. Anchors: 138, 213, 363
  and 663 levels at 1, 2, 4 and 8 points per layer.

### 2.2 Stability at every linearization

5550 delivered layers of the wind grid at 74 latitudes. "Followed" are the layers over the adiabat at the
linearization before or in its solve without the rows; their farthest distance past the adiabat is reported, not
bounded.

| Linearization | Layers over | Least stable (excess) | Followed, farthest past | Rounds in the solve that follows | Rows live | Outcome |
|---|---|---|---|---|---|---|
| start | 150 at 63 latitudes | +0.0414, 70 deg, 1122 to 1259 mbar | | 1 | 285 | no |
| after pass 1 | 13 at 11 | +0.0056, 70 deg, 794 to 891 mbar | 175, 0.0435 | 1 | 271 | no |
| after pass 2 | 5 at 3 | +0.0008, 70 deg, 1122 to 1259 mbar | 107, 0.0139 | 1 | 261 | no |
| after pass 3 | 0 | -0.0003, 70 deg, 794 to 891 mbar | 123, 0.0145 | 1 | 265 | holds |
| after pass 4 | 0 | -0.0007, same layer | 134, 0.0150 | 1 (second fit) | 262 | holds |
| second fit, after pass 1 | 0 | -0.0007 | 140, 0.0150 | 1 | 265 | holds |
| second fit, after pass 2 | 0 | -0.0010 | 143, 0.0152 | | | holds |
| the product as written | 0 | -0.0009 | 143, 0.0151 | | | holds |

- Every solve took 1 round between Huber's weights and the settled rows; no row was downweighted on the last
  linearization (0 of 595, smallest weight 1.000).
- The outcome first held after pass 3; the passes went on to pass 4 for the change in delivered temperature
  (0.034 K at its largest after pass 4, 0.075 K after the second fit's pass 2).

## 3. Acceptance, SPEC_22 section 3b

| # | Check | Measured | Bound | Result |
|---|---|---|---|---|
| 1 | Lindal's registered files and answer unchanged | 10 files by md5, 0 changed; his full-resolution single-anchor run made again, largest difference 0 K; `voyager_fit_2`'s linearization under the new code, largest difference 0 | equal | PASS |
| 2 | n by the rule; truncation at the final state | n = 8; 0.034, 0.038, 0.137 K at 31.2 S, 74.2 S, 3.0 S | 0.2 K | PASS |
| 3 | No wind-grid layer over the normal adiabat; least stable within the tolerance | section, 71 latitudes: 0 over, least stable margin +0.00087 at 70 deg, 806 mbar; runs: 0 over, smallest margins +0.0060, +0.0017, +0.0097, +0.0106 (36.3 N, 31.2 S, 74.2 S, 3.0 S) | 0 over; within 0.002 | PASS |
| 4 | Closure at the three targets, layer means to 1 mbar | 0.042, 0.044, 0.034 K (31.2 S, 74.2 S, 3.0 S) | 0.1 K | PASS |
| 5 | The swap, not refitted, at 8 points per layer against the new product, layer means to 1 mbar | 0.42, 0.40, 0.34, 0.28 K (36.3 N, 31.2 S, 74.2 S, 3.0 S); no layer over 1 K | about 1 K | PASS |
| 6 | Reported | sections 1.1, 1.2 and 4 | none | |
| 7 | Figures | section 5 | standing rules | |

- Check 3, for comparison: the product of `voyager_fit_2` at the same tabulation has 52 wind-grid layers over, the
  least stable margin -0.0159. The excess between delivered levels is in section 1.3.
- Check 3: the reference made by `casspian-level-reference` has smallest margin +0.0059; Lindal's own run now
  reports -0.0075 between delivered levels and +0.0053 on wind-grid layers.
- Check 5: the same swap against `voyager_fit_2`'s product at this tabulation was 0.52, 0.52, 0.66, 1.18 K. At
  3.0 S the swap fell from 1.18 K to 0.28 K.
- Pressure identity of the product's runs, largest |p produced / p label - 1|: 2.0e-07, 1.9e-04, 2.8e-04, 6.4e-04.

## 4. Reported without a bound

**Misfit over expected, by group, at the final state:**

| Group | `voyager_fit_3` before the systematic parts | `voyager_fit_3` | `voyager_fit_2` |
|---|---|---|---|
| 31.2 S | 0.04 | 0.04 | 0.20 |
| 74.2 S | 0.04 | 0.04 | 0.19 |
| 3.0 S | 0.10 | 0.10 | 0.33 |
| IRIS 110 mbar | 1.91 | 1.11 | 1.12 |
| IRIS 290 mbar | 0.56 | 0.64 | 0.61 |
| IRIS 730 mbar | 0.28 | 0.29 | 0.28 |
| all | 0.10 | 0.10 | 0.21 |

- The radio groups fit three to five times closer than in `voyager_fit_2`. `voyager_fit_2`'s numbers are from
  `reports/step22_1/acceptance.log`.

**Delivered minus observed at the profiles' own levels, RMS to 1 mbar, K** (`voyager_fit_3`'s product; `voyager_fit_2`'s
at the same tabulation): 36.3 N 0.86; 0.90. 31.2 S 0.50; 0.55. 74.2 S 1.67; 1.72. 3.0 S 2.90; 2.81.

**The level offset `Λ(p)` against Step 1's:** largest change 1.33 K at 0.3 mbar (posterior sd 13.0 K); to 1 mbar
0.28 K; below 100 mbar 0.12 K.

| mbar | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 |
|---|---|---|---|---|---|---|---|
| `voyager_fit_3`, K | -0.62 | -0.02 | +0.91 | +0.19 | +1.05 | -1.79 | -3.76 |
| `voyager_fit_2`, K | -0.69 | -0.07 | +0.98 | +0.25 | +0.96 | -1.87 | -2.46 |

## 5. Figures

Under `reports/figures/`:

- `step22_2_profiles.png`: the four profiles absolute with both hydrogen adiabats, then delivered minus observed.
- `step22_2_section.png`: the section, zonal wind shaded under labeled temperature contours; then the temperature
  and wind differences from `voyager_fit_2`.
- `step22_2_stability.png`: the margin below 100 mbar, `voyager_fit_2`'s product and `voyager_fit_3`'s on wind-grid
  layers, and `voyager_fit_3`'s between delivered levels.
- `step22_2_offset_and_wind.png`: the level offset with its posterior sd, and the fitted wind at the four
  latitudes, absolute.
- `step22_2_hinge_rule.png`: from the stop report, unchanged.

## 6. What was built since the stop report

- The v0.7 outcome in the stopping rule (`driver.outcome`): no layer over, and the least stable within the
  tolerance when any layer was followed.
- The tabulation tested after every pass, doubling and relinearizing the same state when it fails
  (`driver.iterate`, `check_points`); a checkpoint after every pass and `fit_step22_2.py --resume`.
- The rounds and live rows printed at every pass.
- `tests/step22_2/build_step22_2.py` and `accept_step22_2.py`.
- The fix of section 2.

## 7. Products, none committed

- `fits/voyager_fit_3/`: `voyager_fit_3.toml`, `voyager_fit_3_wind.nc`, `voyager_fit_3_level.nc`, the derived
  reference, and the work directories.
- `forward/voyager_fit_3_product_{36n,31s,74s,03s}`, `sections/voyager_fit_3_product`.
- Comparison runs, for this report only: `forward/step22_2_swap_*`, `forward/step22_2_fit2_*`,
  `forward/step22_2_lindal_check`, `sections/step22_2_fit2`.

## 8. For the review

1. Is the equatorial wind change of section 1.1 accepted as it stands, or is a diagnosis wanted?
2. The excess between delivered levels (section 1.3), which `voyager_fit_2`'s product has as well at this
   tabulation: accepted as reported, or a diagnosis?
3. Which of the comparison runs of section 7, if any, are kept.
