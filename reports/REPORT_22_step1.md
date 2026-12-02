# REPORT 22, Step 1: the blended product

SPEC_22 v0.4, Step 1. 12 November 2026. For the author and the reviewing agent.
`main` is at `a6ecefd`. Nothing is committed. The acceptance script is `tests/step22_1/accept_step22_1.py`;
its output is `reports/step22_1/acceptance.log` and `summary.json`, and every number below is from it unless
another file is named. Figures are under `reports/figures/`, named `step22_1_*.png`.

Latitudes are planetographic with planetocentric in parentheses. "To 1 mbar" is 1 mbar to 1.3 bar; "to
0.2 mbar" is the whole reference. The level offset is `Λ(p)`, in kelvin.

On names. The specifications call the fitted winds "hypothesis 3" (`voyager_fit_1`) and "hypothesis 4"
(`voyager_fit_2`). The author uses "hypothesis" for the initial wind only. Here: **the initial hypothesis**
is hypothesis 1 (the IRIS shear on the cloud wind), and **the fitted wind** is `voyager_fit_2` unless another
is named.

**In short.**
- **Every deliverable is built.** Five of seven bounded checks pass; two miss their bounds and are reported
  here with every other check measured, not tuned.
- **Closure misses its 0.1 K bound: 0.45, 0.54 and 1.48 K at the three targets (§2).** The level offset is not
  the cause: its own part closes to 0.04 K. The cause is that a forward run's answer depends on how finely
  its anchor is tabulated. The same profile run from 153 levels and from Lindal's 66 differs by up to 1.47 K
  on layer means, 1.97 K at a level, at 3.0 S near 6 mbar. Not chased.
- **The reference swap misses its 1 K bound at one latitude (§4).** Three profiles agree to 0.63 K or better
  to 1 mbar. At 3.0 S the two products differ by up to 2.02 K (RMS 0.69 K), 9 of 62 layers over 1 K, all
  between 100 and 1 mbar.
- **The product is closer to the observations than the full-resolution delivery at all three targets:** RMS
  to 1 mbar 0.55, 1.72 and 2.79 K against 0.98, 2.04 and 3.77 K (§7).
- **The fit's rerun reproduces the committed wind exactly** (difference 0 in every variable), and Lindal's
  files are unchanged.
- **Six points for a ruling** are in §9.

## 1. What was built

| Deliverable | What | Where |
|---|---|---|
| 1 | The twelve runs of the fitted wind rebuilt; each input wind equals `voyager_fit_2_wind.nc` exactly | `tests/step22_1/rebuild_h4_runs.py` |
| 2 | `casspian-wind-fit` writes `<fit name>_level.nc` at the end of a run; no new key | `driver.level_offset`, `driver.write_level`; `radio.ReferenceTerm` |
| 3 | `casspian-level-reference <level file> <reference's reduction manifest>`: the smoothing, the offset, kinds T, C and N under the fit's directory | `src/casspian/tools/wind/estimation/reference.py` |
| 4 | The product's four runs and its section | `tests/step22_1/build_product.py`; `forward/voyager_fit_2_product_*`, `sections/voyager_fit_2_product/` |
| 5 | The swap refitted, its level file, derived reference, runs and section | `fits/voyager_fit_2/voyager_fit_2_reference_31s_*`, `forward/voyager_fit_2_reference_31s_product_*` |
| 6 | A leave-out of the reference in the solver | `solver.shared_posterior`, `solver.leave_out_shared` |

Notes on each.

- **The fit's rerun (deliverable 2).** First fit 4 passes, second 3, the IRIS 110 mbar part 0.0513809 per
  radian, as committed. Every variable of the wind file against the bytes at `HEAD`: largest difference 0. The
  level file's offset equals the one recomputed in the acceptance script at the projected final state to
  round-off.
- **The level file** holds, per layer: the edges, `level_offset_K`, its posterior sd, the reference's own
  error (the prior sd), the posterior covariance between layers, and the reference's layer mean temperature.
  It records the hashes of the control file, the reference's kind T and its uncertainty file.
- **The reduction accepted kind T on new levels** (153 for Lindal's reference). It asks only that the
  composition file be on the same levels and that the anchor isobar be one of them. So the tool also writes
  the reference's own kind C carried to the new levels, linear in `ln p`. No stop was needed, and the shared
  reduction is unchanged.
- **One change to shared code:** `build_profile_raw.hydrostatic_height` takes the anchor isobar as an
  optional argument, 100 mbar unless given. The Voyager chain calls it as before.
- **A forward run needs its composition on the anchor's levels,** so each product run names the derived
  kind C, as SPEC_20's sections do for the Voyager anchors. The forward model is unchanged.
- **Added beyond the list, to separate causes:** the same four runs and a section from the reference smoothed
  *without* the offset (`*_product_smoothed_*`). Checks 2, 3 and 5 use them.
- **The leave-out of the reference** multiplies the shared term by a factor standing for a flat prior. The
  withheld offset moves by under 0.1 K for factors from 1e3 to 1e5, and its sd by about 1 K where it is
  20 K (`reports/step22_1/check_flat.log`). The factor is 1e4, a constant in `solver.py` with that basis.
- **No regression was run.** No computed value of an accepted product can have changed: the wind is equal in
  value, Lindal's ten registered files are unchanged by md5, and `git status` of `occul_data/` is clean.

## 2. Closure (acceptance 2): fails as specified

The product's run against the fit's prediction (the full-resolution layer mean plus `Λ`), on layer means.

| Profile | Largest to 1 mbar (K) | To 0.2 mbar (K) | Bound |
|---|---|---|---|
| 36.3 N (30.8 N) | 0.090 | 0.090 | 0.1 |
| 31.2 S (26.1 S) | 0.449 | 0.502 | 0.1 |
| 74.2 S (71.1 S) | 0.540 | 0.540 | 0.1 |
| 3.0 S (2.4 S) | 1.476 | 1.476 | 0.1 |

In two parts, using the runs from the smoothed reference without the offset:

| Profile | The offset's part: product minus smoothed-only, minus `Λ` (K) | The smoothing and the levels: smoothed-only (153 levels) minus full resolution (66 levels) (K) | The same at the full run's own levels (K) |
|---|---|---|---|
| 36.3 N (30.8 N) | 0.019 | 0.094 | 0.424 at 0.32 mbar |
| 31.2 S (26.1 S) | 0.018 | 0.448 | 0.710 at 3.16 mbar |
| 74.2 S (71.1 S) | 0.013 | 0.541 at 5.3 mbar | 0.975 at 3.16 mbar |
| 3.0 S (2.4 S) | 0.043 | 1.469 at 6.0 mbar | 1.966 at 6.30 mbar |

- **The offset closes** (check 2a, bound 0.1 K, largest 0.043 K): it arrives as the same number of kelvin.
- **The rest is not the smoothing.** The smoothing changes the reference by at most 0.20 K (Step 0), and at
  the reference's own latitude the two runs agree to 0.094 K. The difference grows with the transfer, largest
  where the fitted shear is strongest: 3.0 S between 15 and 5 mbar.
- **It follows the pressure identity.** The largest `|p produced / p label - 1|` is 4.5e-3 for the 66-level
  run to 3.0 S, 2.7e-3 for the 153-level run, and 3.5e-4 to 5.4e-4 for runs from the Voyager anchors' 345 to
  392 levels. Lindal's table is spaced 0.23 in `ln p` above 10 mbar; the wind grid 0.115.
- **What this means for the fit.** The Lindal-referenced fit linearizes about 66-level runs, so its operator
  carries this difference; the swap fit, from 392 levels, does not. I have not tested which tabulation is
  closer to converged, nor whether this explains the reference dependence of §4 or the handoff's note that
  the Lindal-referenced radio terms are 4 to 7 times the swap's. Reported, not chased.

## 3. Balance (acceptance 3): passes

- **(a) The offset arrives as the same number of kelvin at every latitude.** The product's section minus the
  smoothed-only section, on isobars: its spread over the 71 latitudes is at most 0.034 K to 0.2 mbar (bound
  0.1 K).
- **(b) The section's gradient is the wind's.** The step in `T` between neighboring section latitudes against
  the integral of the balance along the isobar, with the shear as the run sees it:

  | Level (mbar) | Step, RMS (K) | Step minus integral, RMS (largest) (K) | Ratio |
  |---|---|---|---|
  | 730 | 0.400 | 0.016 (0.043) | 0.040 |
  | 290 | 0.453 | 0.031 (0.135) | 0.069 |
  | 110 | 0.879 | 0.014 (0.059) | 0.016 |
  | 30 | 0.704 | 0.018 (0.059) | 0.025 |
  | 10 | 0.635 | 0.065 (0.164) | 0.102 |
  | 1 | 0.554 | 0.022 (0.081) | 0.039 |

  Reported, no bound: 2 to 10 percent, the size Step 0's history gives for the linear operator against a run.
- **(c) The pressure identity** is reported beside the full-resolution runs' own (§2): the product's runs
  2.0e-7, 7.4e-4, 1.1e-3 and 2.7e-3 at 36.3 N, 31.2 S, 74.2 S and 3.0 S; the full-resolution runs 8.5e-4,
  7.1e-4 and 4.5e-3. I first wrote a bound of 1e-6 for this and withdrew it: the accepted runs do not meet it.

## 4. The reference does not matter (acceptance 4): fails at 3.0 S

The product with the Voyager 2 egress as reference minus the product with Lindal's, on layer means.

| Profile | Largest to 1 mbar (K) | RMS to 1 mbar (K) | Layers over 1 K | Largest above 1 mbar (K) |
|---|---|---|---|---|
| 36.3 N (30.8 N) | 0.52 | 0.22 | 0 of 62 | 1.35 |
| 31.2 S (26.1 S) | 0.51 | 0.20 | 0 of 62 | 2.65 |
| 74.2 S (71.1 S) | 0.63 | 0.22 | 0 of 62 | 1.82 |
| 3.0 S (2.4 S) | 2.02 at 16.8 mbar | 0.69 | 9 of 62 | 4.90 |

- **The swap fit:** 4 and 2 passes, as on 10 November; ratios 0.04, 0.06, 0.12 at its three targets; IRIS
  110 mbar part 0.04577 per radian. Its wind is the file Step 1 wrote, with the LF control's hash.
- **The two fitted winds** differ by up to 50.7 m/s between 0.2 mbar and 1.3 bar (at 2.5 S planetocentric,
  0.22 mbar), RMS 5.1 m/s. At 3.0 S the swap's wind is lower by 30 to 40 m/s between 10 and 1 mbar
  (`step22_1_wind.png`).
- **The two offsets** differ in kind, as expected: each is its own reference's distance from the zonal mean.
- **The swap's derived reference has two superadiabatic layers,** 794 to 891 mbar (excess 0.0122) and 1122 to
  1259 mbar (0.0266). The first is in the Voyager 2 egress itself (0.0282, as the fit's logs have always
  reported); the second appears with the smoothing (0.0272 without the offset). Reported under §1 item 8 of
  the specification.
- Where the two products differ most, 3.0 S between 100 and 1 mbar, is where §2's level difference is
  largest. Whether one causes the other is not established.

## 5. The smoothing and the heights (acceptance 5)

- **Layer means.** The derived kind T's layer means are the reference's to 0.034 K without the offset and to
  0.030 K with it. That is the quadrature of a profile tabulated on nodes and midpoints, not the spline, whose
  means are exact. In the run at the reference's own latitude they hold to 0.090 K.
- **Heights above 100 mbar (m):**

  | Level (mbar) | 1000 | 10 | 1 | 0.2 |
  |---|---|---|---|---|
  | The reference's own (Lindal's table) | -90000.0 | 78900.0 | 195800.0 | 286568.2 |
  | Smoothed, hydrostatic from 100 mbar | -90088.2 | 79038.7 | 195830.8 | 286542.5 |
  | Smoothed with the offset | -90063.3 | 79548.9 | 195353.0 | 284768.4 |
  | Smoothed minus the reference's own | -88.2 | +138.7 | +30.8 | -25.7 |
  | **The change the offset makes** | +24.8 | **+510.2** | **-477.8** | **-1774.1** |

  The second-to-last row compares hydrostatic heights with heights printed to 0.1 km.
- **Stability** of the smoothed reference with the offset: no superadiabatic layer; the smallest margin
  `κ - d ln T / d ln p` is 0.0076, in 794 to 891 mbar (0.0168 without the offset).

## 6. Reported, not bounded (acceptance 6)

**(i) Misfit ratios.** The product minus the observed profile on layer means: chi-square per layer against
the measurement error alone and with `σ_rep` added, then the fit's own ratio (misfit over expected).

| Profile | Without `σ_rep` | With `σ_rep` | The fit's ratio | Residual RMS to 1 mbar (K) |
|---|---|---|---|---|
| 36.3 N (30.8 N) | 0.10 | 0.03 | no group of its own | 1.04 |
| 31.2 S (26.1 S) | 0.23 | 0.18 | 0.20 | 0.49 |
| 74.2 S (71.1 S) | 0.19 | 0.18 | 0.19 | 1.66 |
| 3.0 S (2.4 S) | 0.39 | 0.31 | 0.33 | 2.87 |

Every ratio is under 1 even without `σ_rep`: the product reproduces each profile within its measurement error.

**(ii) Linear leave-one-out,** the reference included. Miss is data minus prediction on layer means.

| Withheld | 730 | 290 | 110 | 30 | 10 | 1 mbar | RMS to 1 mbar (K) | Largest (K) | Over posterior sd |
|---|---|---|---|---|---|---|---|---|---|
| 36.3 N (30.8 N) | +1.29 | +0.08 | -2.36 | -2.96 | -8.77 | +8.05 | 4.67 | 10.31 | 0.38 |
| 31.2 S (26.1 S) | -0.01 | -0.33 | -0.23 | +4.18 | -3.92 | +1.28 | 2.05 | 5.21 | 0.20 |
| 74.2 S (71.1 S) | -2.76 | +2.42 | +5.45 | +6.91 | +4.33 | +2.79 | 5.50 | 8.88 | 0.74 |
| 3.0 S (2.4 S) | -0.81 | -1.74 | +0.81 | -6.35 | +7.21 | -13.19 | 7.26 | 14.91 | 0.62 |

As Step 0 found: 0 to 3 K at 290 mbar and deeper, 3 to 13 K at 30 mbar and above, no ratio over 1. The
reference's row differs from Step 0's by up to 0.85 K (Step 0 put the offset on layers; this is the fit's own
term).

**(iii) Which profile sets the level offset** (`step22_1_level_offset.png`). `Λ` in K:

| | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 mbar | Largest change |
|---|---|---|---|---|---|---|---|---|
| Every profile | -0.69 | -0.07 | +0.98 | +0.25 | +0.96 | -1.87 | -2.46 | |
| posterior sd | 1.90 | 1.71 | 2.03 | 3.47 | 5.10 | 11.64 | 13.03 | |
| Without 36.3 N | -1.29 | -0.08 | +2.36 | +2.96 | +8.77 | -8.05 | -6.88 | +8.49 K at 11.9 mbar |
| Without 31.2 S | -0.68 | +0.01 | +1.08 | +0.18 | +1.05 | -2.38 | +0.32 | +2.86 K at 0.27 mbar |
| Without 74.2 S | -0.45 | -0.28 | +0.55 | +0.06 | +0.91 | -1.88 | -1.27 | -1.70 K at 0.53 mbar |
| Without 3.0 S | -0.61 | +0.09 | +0.87 | +0.45 | +0.56 | -0.75 | -4.94 | -2.48 K at 0.30 mbar |

- **The bump near 12 mbar** the review asked about: between 30 and 5 mbar, leaving out 3.0 S changes `Λ` by up
  to 1.44 K; leaving out 31.2 S or 74.2 S by 0.57 and 0.51 K. So the 3.0 S profile sets most of it, as the
  reviewing agent suspected: at 10 mbar `Λ` is +0.96 K with it and +0.56 K without.
- **Without the reference's own data,** the other three would put the zonal mean at 36.3 N up to 8.5 K from
  Lindal's profile near 12 mbar, with a posterior sd of 17 K there.

**(iv) The resolved spectrum of the spread.** Each anchor's residual from the product on layer means.

| Profile | 1.3 bar to 100 mbar | 100 to 10 mbar | 10 to 1 mbar | 1 to 0.2 mbar | RMS of residual over `σ_rep` |
|---|---|---|---|---|---|
| `σ_rep`, RMS over the layers (K) | 0.95 | 3.13 | 9.85 | 15.00 | |
| 36.3 N (30.8 N) (K) | 0.54 | 0.82 | 1.54 | 2.19 | 0.40 |
| 31.2 S (26.1 S) (K) | 0.27 | 0.67 | 0.48 | 4.28 | 0.28 |
| 74.2 S (71.1 S) (K) | 2.22 | 1.28 | 1.31 | 3.66 | 1.46 |
| 3.0 S (2.4 S) (K) | 1.19 | 2.88 | 3.91 | 7.65 | 0.95 |

| Correlation of residual over `σ_rep` between layers apart by | 0.115 | 0.23 | 0.46 | 0.92 in `ln p` |
|---|---|---|---|---|
| The four together | +0.96 | +0.86 | +0.58 | +0.16 |
| `σ_rep`'s own, Matérn 3/2 over 0.5 | +0.94 | +0.81 | +0.53 | +0.17 |

- **Vertical scale:** the residuals' correlation matches `σ_rep`'s form and length closely.
- **Amplitude and growth:** above 100 mbar the residuals are a quarter to a half of `σ_rep` and grow more
  slowly with height. Below 100 mbar two profiles exceed it: 74.2 S (2.22 K against 0.95) and 3.0 S (1.19 K).
  For 74.2 S that is the deep offset SPEC_21 already carries in that profile's measurement error.

**(v) The sub-grid departure** is Step 0's: 0.3 K RMS or less in every decade for every anchor. It holds real
short waves as well as tracing and interpolation noise, which the Voyager data cannot separate, so it is an
assumption for the Monte Carlo until Cassini (SPEC_22 §1 item 5).

**(vi) The density spread aloft,** percent, 1 sigma. At fixed altitude the column below, from 1 bar, also
moves the level.

| Level (mbar) | 100 | 10 | 1 | 0.3 |
|---|---|---|---|---|
| Fixed pressure, from `σ_rep` (near an upper bound) | 1.90 | 4.77 | 10.59 | 10.24 |
| Fixed pressure, from the four residuals (a lower bound) | 1.63 | 0.53 | 1.96 | 3.46 |
| Fixed altitude, from `σ_rep` | 1.75 | 4.74 | 10.89 | 15.26 |
| Fixed altitude, from the four residuals | 1.72 | 2.92 | 3.64 | 5.21 |

Four samples (three at 0.3 mbar). The bracket is wide above 10 mbar: a factor of 3 to 9 at fixed pressure,
1.6 to 3 at fixed altitude.

## 7. For the author (acceptance 7)

**`step22_1_profiles.png`.** At each latitude: the observed profile with its two bands, the product, the
full-resolution delivery under the fitted wind from Lindal's anchor, and both hydrogen adiabats; below,
delivered minus observed. In K:

| Profile | | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 mbar | RMS to 1 mbar |
|---|---|---|---|---|---|---|---|---|---|
| 36.3 N (30.8 N) | product | -0.74 | -0.07 | +0.94 | +0.25 | +1.06 | -1.85 | -2.68 | 0.90 |
| 31.2 S (26.1 S) | product | +0.24 | +0.36 | +0.15 | -0.10 | +0.47 | -1.32 | +6.83 | 0.55 |
| | full resolution | +0.79 | +0.41 | -0.81 | -0.56 | -0.35 | +0.59 | +9.33 | 0.98 |
| 74.2 S (71.1 S) | product | +2.80 | -1.05 | -2.60 | -0.83 | -0.14 | +0.03 | +5.43 | 1.72 |
| | full resolution | +3.39 | -0.97 | -3.66 | -1.26 | -1.12 | +1.85 | +8.04 | 2.04 |
| 3.0 S (2.4 S) | product | +0.82 | +1.51 | -0.68 | +2.25 | -0.72 | +4.91 | | 2.79 |
| | full resolution | +1.39 | +1.56 | -1.75 | +1.84 | -1.32 | +6.92 | | 3.77 |

At 36.3 N the product differs from Lindal's profile by the offset itself. The improvement at the targets
includes the level difference of §2 as well as the offset.

**`step22_1_level_offset.png`.** `Λ(p)` with its posterior sd and the reference's own error; then with each
profile left out.

**`step22_1_section.png`.** The product's section, labeled temperature contours over the zonal wind shaded,
the four Voyager latitudes and Pioneer 11 marked; beside it, its difference from the Lindal-only section
under the fitted wind, on one diverging scale (within 4 K). The difference is nearly the same at every
latitude, as it must be, except near the equator between 30 and 2 mbar, which is §2's level difference.

**`step22_1_lapse_rate.png`.** `κ - d ln T / d ln p` of the section against both adiabats, superadiabatic
points in red.

| | Superadiabatic points of 11360 | Smallest margin | Where | In the Lindal-only section |
|---|---|---|---|---|
| Normal hydrogen | 104 | -0.0166 | 70.0 deg, 900 mbar; all between 45.0 and 77.5 deg N, 724 and 1184 mbar | 52 (45 in common), -0.0171 |
| Equilibrium hydrogen | 1243 | -0.0529 | 70.0 deg, 807 mbar; all latitudes, 467 to 1250 mbar | 1135 (1134 in common), -0.0499 |

The northern superadiabatic region against the normal adiabat is already in the Lindal-only section; no radio
profile lies there, and the fit's stability constraint acts only at its targets. The product doubles the
count because the offset lowers the reference's margin near 800 mbar (§5).

**`step22_1_density.png`.** Density at 1 bar, 100 mbar and 10 mbar against latitude, the product and
Lindal-only. The product against Lindal-only: +0.23 to +0.26 percent at 1 bar, -1.11 to -1.03 percent at
100 mbar, -0.89 to -0.53 percent at 10 mbar.

**`step22_1_wind.png`, added at the author's request (not in SPEC_22).** The wind the product's run delivers
along each profile's column, against the initial hypothesis, the fitted winds `voyager_fit_1` and
`voyager_fit_2` (with its posterior sd), and the swap refit; below, each minus `voyager_fit_2`.

- **The run delivers the fitted wind as filed:** largest difference 0.07 m/s (3.0 S), 0.004 m/s or less at the
  other three.
- **Wind, m/s:**

  | Profile | | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 mbar |
  |---|---|---|---|---|---|---|---|---|
  | 36.3 N (30.8 N) | delivered | +15.8 | +16.3 | +18.6 | +23.2 | +20.5 | +22.2 | +24.6 |
  | | initial hypothesis | +15.2 | +16.9 | +20.9 | +26.4 | +29.0 | +31.4 | +31.9 |
  | | posterior sd | 4.0 | 2.6 | 13.3 | 42.8 | 95.1 | 187.5 | 223.4 |
  | 31.2 S (26.1 S) | delivered | +73.4 | +75.3 | +73.6 | +68.8 | +61.6 | +62.5 | +61.4 |
  | | initial hypothesis | +79.6 | +75.2 | +73.6 | +66.1 | +62.6 | +59.4 | +58.7 |
  | | posterior sd | 6.3 | 4.0 | 19.5 | 52.9 | 107.6 | 210.1 | 250.2 |
  | 74.2 S (71.1 S) | delivered | -6.6 | -6.9 | -9.2 | -13.8 | -17.3 | -14.9 | -11.5 |
  | | initial hypothesis | -6.9 | -6.8 | -9.2 | -12.8 | -14.4 | -16.0 | -16.3 |
  | | posterior sd | 2.2 | 1.5 | 7.5 | 26.3 | 61.5 | 122.1 | 145.6 |
  | 3.0 S (2.4 S) | delivered | +436.2 | +433.9 | +410.1 | +339.6 | +337.7 | +263.1 | +234.8 |
  | | initial hypothesis | +445.0 | +428.4 | +389.7 | +336.7 | +312.2 | +289.3 | +284.5 |
  | | posterior sd | 48.4 | 25.4 | 107.5 | 275.8 | 532.6 | 940.3 | 1124.1 |

- The fitted wind stays within 10 m/s of the initial hypothesis at the three mid and high latitudes and
  departs from it by up to 50 m/s at 3.0 S. Everywhere the departure is well inside the posterior sd above
  100 mbar.
- `voyager_fit_1` differs from `voyager_fit_2` by up to 178 m/s at 3.0 S (10 mbar) and 26 m/s elsewhere. The
  full table is in `acceptance.log`.

## 8. What is in the working tree

Nothing is committed. For the acceptance commit, by the precedent of the earlier steps:

- **Code:** `driver.py`, `radio.py`, `solver.py`, the new `reference.py`, `build_profile_raw.py` (one optional
  argument), `pyproject.toml` (the entry point `casspian-level-reference`).
- **The fits' products:** `voyager_fit_2_wind.nc` (equal in value; bytes differ by history), the two level
  files, the swap's wind. The derived references (kinds T, C, N and manifests, with and without the offset,
  for both fits) are under `fits/voyager_fit_2/`: about 2.7 MB each pair of kind N and kind C. To rule (§9).
- **Control files:** sixteen run directories under `forward/` and four under `sections/`.
- **Scripts and reports:** `tests/step22_0/`, `tests/step22_1/`, the two reports, eight figures.
- **Not for commit:** `reports/step22_*/` and `fits/*/work*/` are ignored. The trial runs were removed.

Three things to know:
- `casspian-level-reference` was registered by `pip install -e . --no-deps` in this environment.
- Reading Lindal's inputs prints warnings that their recorded hash of `lindal_build.toml` does not match the
  file beside them. This predates the step; the files are unchanged.
- The Lindal-only section under the fitted wind, `sections/lindal_voyager_fit_2/`, was regenerated at the
  committed wind; it was stale with the runs.

## 9. For a ruling

1. **Closure.** It fails at 0.45 to 1.48 K because a forward run depends on its anchor's tabulation (§2);
   the offset's own part passes at 0.04 K. Is check 2a the closure the specification meant, and is the level
   dependence to be looked into? A first measurement would be the same run from a finer tabulation still, to
   see which side has converged. I have not done it.
2. **The reference swap** fails at 3.0 S only: 2.02 K at 16.8 mbar, RMS 0.69 K, the other three within
   0.63 K. Accepted as it stands, or held until item 1 is understood?
3. **Superadiabatic layers.** None in the product's reference. The product's section has 104 points against
   the normal adiabat north of 45 deg N below 724 mbar, 52 of them already in the Lindal-only section. The
   swap's derived reference has two layers, one the Voyager 2 egress's own. Reported as the specification
   asks; is anything to be done?
4. **What is committed of the derived references:** all eight kinds T, C and N with their manifests, or only
   what the product's runs name (the two with the offset)? The smoothed-only ones serve checks 2, 3 and 5.
5. **The smoothed-only runs and section** were added to separate causes. Kept as part of the acceptance, or
   removed?
6. **The wind figure** is outside SPEC_22. Kept in the step's figures?

## 10. Files

- `tests/step22_1/rebuild_h4_runs.py`, `build_product.py`, `accept_step22_1.py`, `check_level_offset.py`,
  `check_flat.py`, `trial_reference.py`.
- `reports/step22_1/`: `acceptance.log`, `summary.json`, the two fits' logs, the build logs, `check_flat.log`,
  `lindal_md5_before.txt`, the committed wind's bytes (ignored by git).
- `reports/figures/step22_1_profiles.png`, `_level_offset.png`, `_section.png`, `_lapse_rate.png`,
  `_density.png`, `_wind.png`.
