# REPORT 24, Step 3e: acceptance 2 passes, `cassini_fit_1` is fitted; closure fails. Stopped

SPEC_24 v0.14 §11l. Follows `REPORT_24_step3d.md`. **Acceptance 2 part (a) passes and the fit has
run and converged. Acceptance 5 (closure) fails at 0.32 K against 0.1 K, and the product does not
return its own reference at the reference's latitude, by up to 1.9 K. I have measured both and not
diagnosed either; I stop here for the review.** The four variant fits were started before this was
found and are still running (§8). Nothing of Step 3 is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. Acceptance 2 as restated (§11l)

`tests/step24_3/synthetic.py`; log `reports/step24_3/synthetic.log`; figures
`reports/figures/step24_3_synthetic_many.png`, `step24_3_synthetic_voyager.png`, `_draw.png`,
`_stress.png`.

**Part (a): 400 truths drawn from the prior** (seed 241208), each with its own draw of the rows'
errors, about the linearization at the prior mean. Wind on 351 latitudes at the reference level,
1000, 100, 10 and 1 mbar.

| where | RMS of error over sd | beyond two sd | |
|---|---|---|---|
| overall, five levels | 0.996 to 1.004 | 4.45 to 4.61 % | pass |
| south of 15 N | 0.995 to 1.003 | 4.40 to 4.53 % | pass |
| north of 70 N | 0.982 to 0.998 | 4.18 to 4.42 % | pass |
| southern hemisphere, 1 mbar | 0.998 | 4.48 % | pass |

- **The tolerance, for your reading.** Truths drawn from the solve's own prior have an expected
  RMS of exactly 1 and an expected share of 4.55 percent. I read both bounds with two standard
  errors from the truth-to-truth spread (0.005 to 0.020 in RMS, 0.13 to 0.43 percent in share).
- **At 10 mbar the RMS is 1.004 overall and 1.003 south of 15 N:** over 1 as written, inside the
  tolerance (standard errors 0.006 and 0.008). Every other figure is within the bounds without
  it. The log prints both readings.

**Part (b), reported: real winds through their own linearizations,** 20 draws each, beside the
linear solve of (a) with the same noise.

| truth | 15 to 70 N: RMS; beyond two sd | linear solve |
|---|---|---|
| `voyager` | 0.21 to 0.75; at most 1.0 % | the same to the third decimal |
| `stress` | 0.89 to 0.99; at most 3.6 % | the same within 0.005 |
| `draw` | in the log; not tabulated here | |

- **The stress case in the gaps:** the error is near the truth's departure from the prior mean and
  the sd near the prior's. At 12.3 S (10.0 S): departure -237 m/s, error +199, sd 89, prior sd 98.
  At 84.6 N (83.5 N): departure -234, error +239, sd 71. No artifact at the edges of the rows:
  from 17.2 N (14.0 N) to 73.3 N (70.0 N) the mean error is under 23 m/s.
- **Item 5, the bias near 40 to 55 N.** In 15 to 70 N at 1 bar the mean error is 8.6 to 8.9 m/s RMS
  against a scatter of 9.4. `(K H - I)(truth - mean)` from the linear solve is 8.6 to 8.9 m/s RMS,
  correlates 0.95 with the mean error through the own linearization, and differs from it by
  2.8 m/s RMS (largest 7.0). So the bias is the linear estimator's smoothing of truth structure,
  not nonlinearity. I have not separated the basis from the rows.

## 2. `cassini_fit_1`

`reports/step24_3/cassini_fit_1.out`, `cassini_fit_1.pkl`; `fits/cassini_fit_1/`.

- **Converged:** first fit 2 passes, second fit 1; the last change in delivered T 0.021 K against
  0.1 K; 2 points per layer by the tabulation rule (2 against 1: 0.0004 K).
- **The start is the prior mean:** the prior's part of the cost at the start is 3e-25. So
  acceptance 6's start "from the prior mean" is this fit, and only the Voyager start is a second
  fit.
- **Cost:** 882 to 38 at the first solve; 36.1 at the end, over 270 rows.

| group | rows | misfit over expected |
|---|---|---|
| Rev 125I; Rev 125E | 26; 35 | 0.26; 0.39 |
| Fletcher 110; 330 mbar | 33; 33 | 0.25; 0.16 |
| Sinclair 145.1; 2.1 mbar | 11; 11 | 0.98; 0.78 |
| Sylvestre 10; 1 mbar | 16; 16 | 0.02; 0.06 |
| Sayanagi | 89 | 0.07 |
| all | 270 | 0.13 |

- Only Sinclair's 145.1 mbar group took a systematic part (3.15 before it, 0.043 per radian).
  Huber's rule downweighted no row.
- **The reference wind** moved from the start by at most 39 m/s at the cloud rows, under 10 m/s
  elsewhere. Its posterior sd: 12 m/s (median) at the cloud rows against the prior's 97; 82 m/s at
  the equator against 98.
- **Misfit ratios of 0.02 to 0.26 are low.** The rows fit better than their errors say. Not
  examined.

## 3. Acceptance, as it stands

`tests/step24_3/accept_step24_3.py`; log `reports/step24_3/acceptance.log`.

| | check | |
|---|---|---|
| 1 | `voyager_fit_4` unchanged, the prior mean set to zero | at the commit, not yet run |
| 2 | synthetic, §11l | pass (§1) |
| 3 | convergence, `n` by the tabulation rule | pass |
| 4a | no layer of the wind grid over the adiabat, section and runs | pass: 0 of 5822 |
| 4b | the least stable within 0.002 of the adiabat | **not met as written** (§5) |
| 5 | closure at the two targets within 0.1 K | **FAIL: 0.324 K** (§4) |
| 6 | two starts | open: the Voyager start is running |
| 7 | the reference swap | open: not yet run |
| 8 | reported | in the log; the within-window check open |
| 9 | figures | written, `reports/figures/step24_3_*.png` |

## 4. The closure failure, measured

The product is `fits/cassini_fit_1/cassini_fit_1_reference_*` (derived under the fit's own
reduction of Rev 123E, which stands under the fitted wind: the two wind files are equal), three
runs and the section, built by `tests/step24_3/build_step24_3.py`.

**4.1 At the targets.** The product's run minus the fit's prediction (its final run's layer mean
plus the offset), layer means to 1 mbar:

| | largest | at 110, 30, 10, 1 mbar |
|---|---|---|
| Rev 125I | 0.324 K | +0.01, +0.07, +0.21, +0.08 |
| Rev 125E | 0.324 K | +0.01, +0.07, +0.21, +0.08 |

The two are equal to 0.003 K, and the sign alternates from layer to layer between 5 and 9 mbar
(-0.31, +0.32).

**4.2 The product's own truncation: 1.39 K** on layer means, 2 against 1 point per layer, at both
targets. The fit's tabulation test gave 0.0004 K for its own anchors (497 against 456 levels, the
reference as it is). The product's reference has 86 levels at 2 points per layer. So the rule that
found `n = 2` did not test the tabulation the product uses.

**4.3 The derived reference against the reference with the offset,** layer means read from the
86 levels: within 0.12 K except 4.5 to 9 mbar, where it is -0.24, +0.21, -0.45, +0.38 K. The level
offset there steps from -3.05 K to +0.11 K between adjacent layers.

**4.4 At the reference's own latitude the product does not return the derived reference.** The
run `cassini_fit_1_product_123e` minus `cassini_fit_1_reference_thermo.nc`:

| mbar | 0.18 | 0.7 | 1.4 | 5.6 | 11 | 22 | 89 | 355 | 708 | 1263 |
|---|---|---|---|---|---|---|---|---|---|---|
| K | +0.95 | +1.75 | +1.75 | +1.88 | +1.21 | +0.74 | +0.58 | +0.42 | +0.30 | +0.20 |

- **For `voyager_fit_4` the same quantity is -0.02 to -0.06 K** at every layer.
- The run's target and gauge latitudes are the reference's (1.5000001 and 1.5000072 N); its
  pressure identity is 1.6e-6.
- **The same size and shape as the wind's effect on the reduction** (§6: the last reduction minus
  the first is +0.28, +0.41, +0.56, +0.61, +1.38, +1.62, +1.34 K at 730 to 0.3 mbar). The run's
  column wind at the reference goes from 459 m/s at 1 bar to 122 m/s at 1 mbar. I have not
  examined whether the two are connected.
- The level offset is -0.5 to -3 K above 1 mbar and -1.0 K at 110 mbar. If the fit's own runs
  carry the same difference from their anchors, the offset holds part of it. Not examined.

**What I can say:** 4.1 to 4.3 are consistent with the product's tabulation at 2 points per layer
being too coarse where the offset steps by 3 K between layers. 4.4 is a second, larger thing, and
it is not explained by the tabulation: it has one sign and is smooth. I ask before diagnosing
either.

## 5. Acceptance 4, the second clause

No layer is over the adiabat. The least stable delivered layer has a margin of +0.0163 (35 deg,
634 mbar); the three runs +0.019 to +0.021. Step 23 read "the least stable within 0.002 of it" as
a margin between 0 and 0.002. Here the reference itself stands +0.0179 from the adiabat in its
least stable layer, so no delivered column comes within 0.002. Between delivered levels one pair
per latitude is over it (smallest margin -0.022). For ruling.

## 6. Reported (acceptance 8), the main numbers

All in `reports/step24_3/acceptance.log`.

- **The reduced profiles, last reduction minus first** (§11j item 2): layer means largest 1.82 K
  (Rev 123E, 1.4 mbar), 1.84 K (Rev 125I), 1.95 K (Rev 125E); on their own levels up to 3.0 K near
  5 mbar. The wind at the profiles changed by 9 m/s at the reference level and by the fitted
  shear above it. The reference's change is carried to every latitude as it stands.
- **The posterior sd of the wind, median by band, m/s:**

  | | 15 to 70 N at the cloud rows | within 5 deg of the equator | 60 S to 20 S | north of 70 N |
  |---|---|---|---|---|
  | 1 bar | 12 | 82 | 95 | 69 |
  | 100 mbar | 14 | 168 | 96 | 72 |
  | 10 mbar | 58 | 463 | 119 | 98 |

- **Sinclair's equatorial 2.1 mbar inside the window:** 140.15 ± 0.88 K (4 Nov 2009) and
  138.68 ± 0.66 K (18 Oct 2010): -1.47 ± 1.10 K. His Table 2 implies -1.2 K.
- **The limb rows' residuals,** as temperature across the 4.8 deg row spacing: 0.05 K RMS at both
  10 and 1 hPa, against Guerlet's 2.5 K peak to peak (0.9 K rms) at 0.5 hPa. No row stands at
  0.5 hPa.
- **Cassini minus Voyager, wind, RMS in m/s (over the combined sd):** at 1 bar, 11 (0.77) at the
  cloud rows and 13 (0.15) within 5 deg of the equator; at 100 mbar, 18 (0.89) and 91 (0.49).
- **Cassini minus Voyager, temperature, sections on isobars:** RMS 3.0 to 4.4 K below 100 mbar,
  9.4 to 11.8 K from 100 to 1 mbar; largest +22 K at 9.3 N (7.5 N), 4 mbar. The sd used is the two
  level offsets' combined, which leaves out the wind's part away from each reference.
- **The equatorial 2.1 mbar difference** over Sinclair's row width: 140.4 K against 125.2 K,
  +15.1 K. Sinclair's Table 2 has 7.1 ± 1.2 and 5.9 ± 0.7 K. Twice his.
- **The Voyager 3.0 S inversion:** the Voyager product rises upward throughout 30 to 5 mbar. The
  three Cassini profiles are near isothermal from 30 to 15 mbar (85.8 to 87.0 K delivered) and
  then rise 40 K from 10 to 5 mbar; temperature falls upward by a small amount somewhere in the
  band in each, observed and delivered. No counterpart of Voyager's form.
- §4 bears on every delivered temperature above; the winds do not pass through the product's
  reference.

## 7. §11c and §11h, report only

`tests/step24_3/infrared_absolute.py`; log `reports/step24_3/infrared_absolute.log`; figure
`reports/figures/step24_3_infrared_absolute.png`.

**The pair strengths are not sourced.** §11c asks for them stated and sourced. The papers cite
Borysow et al. (1985, 1988) and Orton et al. (2007), tables this repository does not hold, and
nothing leaves it. Every number is given for the H2-He strength over the H2-H2 one, `rho`, at
0.5, 1 and 2. I need the value, or the tables.

- **The level shift** from Fletcher's composition (helium 0.135 by mole) to the model's (0.06):
  -0.114, -0.095, -0.060 in `ln p` for `rho` 0.5, 1, 2. §11c estimated 0.04 to 0.05.
- **Against Fletcher et al. (2007) Fig. 6** (He/H2 from 0.135 to 0.05; 6 K at most between 100 and
  1000 mbar): the formula gives +1.4 to +3.2 K at 600 mbar and +0.8 to +1.9 K at 330 mbar. The
  same order, smaller.
- **On the gradient rows:** 0.03 to 0.13 of the rows' errors RMS, 0.35 at most. On absolute
  temperatures: +0.1 to +0.6 K at 110 mbar, +1.2 to +2.7 K at 330 mbar, +0.2 to +1.0 K at
  145 mbar.
- **Sinclair et al. (2014) does not state its helium or methane.** Taken as Fletcher's, so marked.

**Delivered minus retrieved, mean offset ± standard error (RMS about it), K:**

| group | sets the level | without correction | `rho` 1 |
|---|---|---|---|
| Fletcher 330 mbar | continuum | +2.36 ± 0.08 (0.86) | +0.37 ± 0.07 |
| Sinclair 145.1 mbar | continuum | +0.16 ± 0.26 (1.14) | -0.38 ± 0.24 |
| Fletcher 110 mbar | continuum | +1.60 ± 0.11 (1.22) | +1.28 ± 0.11 |
| Sylvestre 10 hPa | methane | -0.82 ± 0.83 (3.50) | not applied |
| Sinclair 2.1 mbar | methane | +6.89 ± 0.90 (4.03) | not applied |
| Sylvestre 1 hPa | methane | +4.93 ± 1.04 (4.43) | not applied |

- **Vertical correlation of the residuals** between a dataset's two levels: Fletcher +0.82
  (1.1 apart in `ln p`), Sinclair +0.64 (4.2 apart), Sylvestre +0.93 (2.3 apart). Each is far
  longer than the row widths: absolute values would need a vertical error correlation.
- **Radio minus infrared within 3 deg,** Rev 123E: +1.27 K at 330 mbar (-0.70 with `rho` 1),
  -0.12 K at 110 mbar, -1.30 K at 145 mbar, +0.41 K at 2.1 mbar, +6.4 K at 1 hPa (one row).
- **Guerlet's four contour crossings:** delivered minus the contour -2.0, -2.6, +1.4, +3.2 K.
- By latitude, by equator against poleward, and the other two profiles: in the log.

## 8. Still running, and not done

- **The variant fits** (`cassini_start_voyager`, then `cassini_ref_125i`, `cassini_ref_125e`,
  `cassini_window`), started 19:37 MST on 7 December, one after another, about 3.5 hours each.
  They were ruled (§11l item 3) and started before §4 was found. If §4 changes the fit they are
  wasted; say if they should be stopped.
- **Not done:** acceptance 1 with the prior mean set to zero; the variants' sections
  (`build_variant_sections.py`, written); the wind term's companion part; where the hemisphere
  runs' passes go in `cassini_fit_1`'s own runs; the restated suites of Steps 19 and 21 to 23.

## 9. For ruling

1. Whether I diagnose §4.4 (the product at its reference's latitude, 0.2 to 1.9 K) and §4.2 (the
   product's tabulation), and in which order.
2. Acceptance 4's second clause for a reference that is itself 0.018 from the adiabat.
3. The pair strength `rho` for §11c, or its source.
4. The two-standard-error tolerance in acceptance 2 part (a).
5. Whether the variant fits go on.

## 10. Timings

- **Synthetic test:** linearization at the prior mean about 2300 s; at `voyager` 2292 s; the 400
  truths and the solves a few minutes.
- **`cassini_fit_1`:** 12430 s (3.45 h) for 4 linearizations with the tabulation tests and the
  product's checks.
- **Product:** 607 s with a variant fit running beside it (the two references and five runs
  done by 414 s, the section 193 s).
- **Where a linearization's time goes** (correcting REPORT_24_step3d §6): not the hemisphere
  runs. One hemisphere march alone takes 173 s for the whole job, 11 outer passes
  (`reports/step24_3/march_profile.txt`, `outer_passes.log`). The parent's 1860 s of waiting is in
  `pool.map` of the balance weights and wind terms on isobars (`_weight_job`, `_term_job`), the
  column integration of Decision R. Not yet split between the two.
- **The outer passes** (§11l item 5): 11 in each hemisphere run. The residual falls 8 to 10 times
  per pass against 30 to 70 for Voyager's. The last change sits at 64.6 S (planetocentric) near
  0.2 mbar in the south and near 55 N at 10 to 11 mbar in the north; three quarters of the nodes
  still changing by pass 10 are above 1 mbar. Measured under the `draw` truth's wind, not the
  fit's own.

## 11. Files since REPORT_24_step3d

New: `tests/step24_3/accept_step24_3.py`, `build_step24_3.py`, `build_variant_sections.py`,
`infrared_absolute.py`, `outer_passes.py`, `march_profile.py`; `fits/cassini_fit_1/` (wind, level,
derived reference); `forward/cassini_fit_1_product_*`, `forward/step24_3_half_*`;
`sections/cassini_fit_1_product/`; the figures `reports/figures/step24_3_*.png`; this note.
Changed: `tests/step24_3/synthetic.py`.
