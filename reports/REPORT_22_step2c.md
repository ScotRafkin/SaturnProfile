# REPORT 22, Step 2c. The wind read as a spline, and the product made again

Coding agent, 2 December 2026. Specification: `docs/specs/SPEC_22_Blended_Product.md` v0.10, section 3b, Step 2c.
Reviews acted on: `reports/REVIEW_22_step2b.md` and `reports/REVIEW_22_step2c_stop.md`. This report replaces the
stop report of this morning (a copy of its findings is in sections 2 to 4). Scripts under `tests/step22_2c/`; logs
under `reports/step22_2c/` (ignored by git): `first_run.log`, `limits.log`, `fit_runs_at_half.log`, `build.log`,
`acceptance.log`, `summary.json`.

**The product is made again with the spline reading and 7 of the 8 bounded checks pass. One fails: with the spline
the product has 5 layers of the wind grid over the normal adiabat, by 0.0017 at most, where the fit held every
layer inside it with the linear reading.** I stopped there and tuned nothing. Step 2c is not committed.

- **The failed check (acceptance 3):** 5 of 5550 layers over, at 57.5 to 70 N planetocentric near 1.1 to 1.2 bar,
  the least stable margin -0.00166. The 31.2 S run has one layer over, by 0.0003.
- **Everything else passes:** truncation 0.006 K against 0.2 K, closure at the fit's limit 0.049 K against 0.1 K,
  the swap 0.41 K against about 1 K, and item 3's two reworded checks at 0.018 K and 0.012 K.
- **The steps are gone at every latitude.** Between delivered levels 62 pairs are over the adiabat, the largest
  excess 0.0040 (0.008 K across a pair), where the linear product had 295 and 0.74.

## 1. The failed check: stability on the wind grid's layers

Acceptance 3 asks for no layer of the wind grid over the normal adiabat in the product's section or runs, and the
least stable within 0.002 of it.

| | Linear product (Step 2) | Spline product |
|---|---|---|
| Section, layers of the wind grid over the adiabat | 0 | **5** |
| Section, least stable margin | +0.00087 at 70 N, 806 mbar | **-0.00166** at 70 N, 1138 mbar |
| Runs, layers over (36.3 N, 31.2 S, 74.2 S, 3.0 S) | 0, 0, 0, 0 | 0, **1**, 0, 0 |
| Runs, smallest margin | +0.0060, +0.0017, +0.0097, +0.0106 | +0.0060, -0.0003, +0.0075, +0.0082 |

- **The five layers:** 57.5 N (-0.0011 and -0.00003), 60 N (-0.0003), 67.5 N (-0.0009), 70 N (-0.0017), all
  planetocentric.
- **What I can say without diagnosis.** The fit's stability rows were formed on runs made with the linear reading,
  and its own test of the product still reads no layer over, least stable -0.0009 inside. The spline moves layer
  means by up to 0.034 K at 74.2 S and 0.022 K at 31.2 S (section 5), and the layers that bind are within 0.001 of
  the adiabat. A change of 0.002 to 0.003 in a layer's slope is 0.03 to 0.05 K across a layer.
- **I have not looked further** and have not adjusted anything. Whether the remedy is a tolerance, the refit with
  the spline that SPEC_23 makes anyway, or something else is for the review.

**Between delivered levels, the whole section (reported):**

| Band | Linear product: pairs over, smallest margin | Spline product |
|---|---|---|
| 0.2 to 30 mbar | 139, -0.744 | 0, +0.233 |
| 30 to 300 mbar | 0, +0.077 | 0, +0.189 |
| 300 mbar to 1.3 bar | 156, -0.057 | 62, -0.0040 |
| All, of 42742 pairs | 295 at 56 latitudes | 62 at 13 latitudes |

- The 62 pairs are at 47.5 to 72.5 N and at 25 and 27.5 S, between 817 and 1240 mbar. As temperature across a pair:
  largest 0.008 K, median 0.002 K.
- The four runs: 36.3 N none over (+0.0053); 31.2 S 6 over (-0.0021 at 1197 mbar); 74.2 S none (+0.0047); 3.0 S
  none (+0.0055).

## 2. What was built

- **The reading,** `lib/windfield.py`: `WindField(wind, vertical="spline")`. At each latitude node, the cubic spline
  in `ln p` through the file's node values; latitude read as now. The derivatives are the reading's own. Evaluated
  in local form, so a node returns the file's value exactly.
- **The end condition is not-a-knot,** the one the fit's reference is smoothed with. It declares no slope or
  curvature at the ends of the file, which lie a decade beyond the data.
- **The key,** `lib/control.py`: an optional `[wind]` table in a run's namelist, `vertical_reading = "linear"` or
  `"spline"`, linear where absent. One line each in `forward/transfer.py` and `tools/section/section.py` passes it
  on; the section takes it from its base run.
- **No regression was run,** as ruled. The default is checked three ways: the 3.0 S product made again without the
  key equals the linear product (0 K); Lindal's single-anchor run made again equals the registered one (0 K);
  `voyager_fit_3`'s own final runs made again equal the layer means the fit kept (0 K).

## 3. The reading on the wind file

| Measured | Value | Bound |
|---|---|---|
| The wind at the nodes against the file's | 0 m/s; 0 of 50901 nodes differ in any bit | equal |
| The wind between two nodes outside the range of their two values, 0.2 mbar down | largest 0.126 m/s (1.0 S, 14.1 to 15.8 mbar); 0 cells over 1 m/s of 33573 | over 1 m/s would reopen the monotone form |
| The same above 0.2 mbar | largest 0.011 m/s | reported |
| Spline minus linear between the nodes, 0.2 mbar down | largest 0.251 m/s, RMS 0.016 m/s | reported |
| The jump of `du/dln p` across the nodes | spline 3.1e-07; linear 17.6 m/s per unit `ln p` | reported |

## 4. Items 3 and 4: the 3.0 S product, and the tabulation test

| # | Check, as reworded in v0.10 | Measured | Bound | Result |
|---|---|---|---|---|
| 3.1 | The wind at every node equal to the file's | 0 m/s | equal | PASS |
| 3.2 | Layer means against the linear reading's extrapolated limit | 0.0177 K at 18.8 mbar, RMS 0.005 K | 0.1 K | PASS |
| 3.3 | Second difference of (delivered minus reference) where three levels are equally spaced | 0.0120 K at 3.0 S; 0.0045, 0.0035, 0.0014 K at 31.2 S, 74.2 S, 36.3 N | 0.05 K | PASS |

- Check 3.3 leaves out 2 triples at each latitude, at the top where the level spacing changes. With the linear
  reading the same measure gives 2.25, 0.62 and 0.94 K at 3.0 S, 31.2 S and 74.2 S.

**The tabulation test at 3.0 S,** largest difference in layer mean `T` between n and n/2 points per layer, K:

| Reading | 2 against 1 | 4 against 2 | 8 against 4 | Ratios | The rule's count at 0.2 K |
|---|---|---|---|---|---|
| Spline | 0.0926 | 0.0231 | 0.0058 | 4.00, 3.98 | 2 |
| Linear | 0.6500 | 0.2944 | 0.1392 | 2.21, 2.12 | 8 |

## 5. Item 5: the product made again, and Step 2's acceptance 2 to 5

Four runs and the section, at the level file's 8 points per layer, each with `vertical_reading = "spline"`.

| # | Check | Measured | Bound | Result |
|---|---|---|---|---|
| 1 | Lindal's registered files and answer unchanged | 0 of 10 files changed; his run made again, 0 K | equal | PASS |
| 2 | The product's truncation, 8 against 4 points per layer | 0.0040, 0.0042, 0.0058 K (31.2 S, 74.2 S, 3.0 S) | 0.2 K | PASS |
| 2 | The fit's own last test (linear reading) | 0.034, 0.038, 0.137 K | 0.2 K | PASS |
| 3 | No wind-grid layer over the adiabat; least stable within the tolerance | 5 over; -0.00166 | 0 over; within 0.002 | **FAIL** |
| 4 | Closure against the fit's prediction at its limit, layer means to 1 mbar | 0.046, 0.049, 0.035 K | 0.1 K | PASS |
| 5 | The swap, not refitted, same tabulation and reading | 0.41, 0.38, 0.40, 0.38 K (36.3 N, 31.2 S, 74.2 S, 3.0 S) | about 1 K | PASS |

- **Closure, how the limit was made.** The fit's runs at 4 points per layer were not kept. I made the fit's final
  runs again at 8 and at 4 (`tests/step22_2c/fit_runs_at_half.py`): at 8 they equal the layer means the fit kept
  (0 K, the same layers), and 8 against 4 gives 0.0344, 0.0381, 0.1371 K, the fit's own last test to four digits.
- **Closure in Step 2's form,** against the fit's final runs as they are: 0.036, 0.041 and 0.111 K. The 3.0 S value
  is over 0.1 K for the reason the review gave.
- **The product against the linear one,** layer means to 1 mbar: 0.000 K at 36.3 N, 0.022 K at 31.2 S, 0.034 K at
  74.2 S, 0.1245 K at 3.0 S.
- **Pressure identity** of the product's runs: 2.0e-07, 2.7e-05, 8.9e-06, 2.5e-05, where the linear product gave up
  to 6.4e-04.
- **Delivered minus observed,** RMS to 1 mbar: 0.86, 0.49, 1.67, 2.90 K (36.3 N, 31.2 S, 74.2 S, 3.0 S).

## 6. Figures

Under `reports/figures/`, remade by Step 2's script with this step's runs:

- `step22_2c_profiles.png`: absolute with both hydrogen adiabats, then delivered minus observed. The level to level
  sawtooth at 3.0 S is gone.
- `step22_2c_section.png`: the zonal wind shaded under labeled temperature contours, then the differences from
  `voyager_fit_2`.
- `step22_2c_stability.png`: the whole column to 0.2 mbar. The five layers of section 1 show in the middle panel.
- `step22_2c_offset_and_wind.png`.

## 7. State of the files, none of Step 2c committed

- Changed: `lib/windfield.py`, `lib/control.py`, `forward/transfer.py`, `tools/section/section.py`;
  `tests/step22_1/build_product.py` (an optional `reading`); `tests/step22_2/accept_step22_2.py` (run prefix,
  output and figure prefix, the closure limit, the stability figure to 0.2 mbar); `tests/step22_2c/`.
- `forward/voyager_fit_3_product_*` and `sections/voyager_fit_3_product` are now the spline product. The linear
  product's four profiles are kept under `reports/step22_2c/linear/`.
- On disk for this report only: `forward/step22_2c_*`, `sections/step22_2c_fit2`.

## 8. For the review

1. **Acceptance 3 fails by 0.0017 at most on 5 layers.** Accepted as it stands with its size, held for the refit
   with the spline in SPEC_23, or a diagnosis?
2. May the `step22_2c` comparison runs be deleted, as the `step22_2` ones were?
