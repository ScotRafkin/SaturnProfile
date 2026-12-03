# REPORT_23_step1: the cloud winds in the fit, the reference wind freed, `voyager_fit_4`

SPEC_23 v0.5 §4, Step 1. 2 December 2026. Nothing of this step is committed. Numbers are from
`reports/step23_1/acceptance.log` and `summary.json`, written by `tests/step23_1/accept_step23_1.py`.
Latitudes are planetographic with planetocentric in parentheses.

## 1. What needs a ruling, first

**4 of 5 bounded checks pass. Acceptance 2 fails in its gap half as I wrote the test.** I stopped there, tuned
nothing, and measured everything else.

1. **Synthetic, the gaps.** The criterion I wrote is that the truth lies inside two posterior sd at every gap node
   of the wind grid in every one of 20 draws. Measured: 2 of 1660 values outside, the largest 2.58 sd against 2, at
   21.3 S (17.5 S) in draw 14, which is a small gap between bins and not the ring shadow or a poleward end. 99.9
   percent of the values are inside; 18 of 20 draws are wholly inside; the RMS over gaps and draws is 0.315 of a
   posterior sd. In the three gaps the spec names: the ring shadow largest 1.34 sd, north of the last row 1.66,
   south of the first row 1.73. For normal errors about 4.6 percent of values would be past two sd, so 0.1 percent
   is not a sign of a posterior that is too narrow. The question for the review is the reading of "inside two
   posterior sd across the gaps": every node of every draw (fails, 2.58 against 2), or the three named gaps
   (passes, 1.73 against 2). The bins half passes: RMS 0.815 of a posterior sd against 1.
2. **The wind change above 100 mbar near the equator is beyond Step 0's 13 m/s.** `voyager_fit_4` minus
   `voyager_fit_3` at latitudes with data within 10 deg of the equator: largest -22.4 m/s at 100 mbar to 1.3 bar,
   -40.3 m/s at 10 to 100 mbar, -44.1 m/s above, all at 2.5 S (2.0 S), the bin at the ring shadow's northern edge.
   The posterior sd there is 144 m/s at 100 mbar, 569 at 10 mbar and 1219 at 0.2 mbar, so the change is 0.04 to
   0.16 sd. The reference wind alone moves by 10.9 m/s at most in this band, inside the expectation; the rest is
   shear, which the equator barely constrains. I have not looked for the cause. Elsewhere at data: 15.5 m/s at most
   at 10 to 30 deg (RMS 4.7), 11.9 m/s poleward of 30 deg (RMS 3.1), against "a few m/s".
3. **The section's temperature change reaches 0.70 K** against the expected 0.5 K, at 70 N planetocentric, 70 mbar
   (RMS 0.18 K over the section to 1 mbar). At the four profiles it is under the expectation: 0.307, 0.340, 0.151
   and 0.216 K. The level offset near 110 mbar moved from +0.91 to +0.60 K.
4. **The reference wind after the first pass** moves by 1.10 m/s at most where there are data, at 9.9 N (8.0 N),
   RMS 0.25, and 0.73 m/s in the gaps, against the 10 m/s mark. The first pass itself moves it 9.6 m/s at data and
   22.0 m/s in the gaps from the held wind. Later passes: 1.13, 0.09, 0.03, then 0.16, 0.03 m/s.

## 2. What was built

- **The cloud table**, as ruled: `data_static/winds/sanchezlavega2000_table2.csv`, 260 rows
  (`latitude_planetographic_deg,u_ms,u_rms_ms`), made once by `make_sanchezlavega2000_table2.py` from
  `vasavada_saturn_winds.txt` with the two rows it marks fake left out. The wind tool is unchanged; no kind W file
  is written for the observations; nothing is embedded in any kind W file.
- **The observation type** `tools/wind/estimation/wind.py`: the reader mirrors the IRIS reader (a plain table,
  latitudes carried to planetocentric on the fit's grid); the level's range comes from the property file. The
  operator is the reference wind plus the shear integrated to 707.1 mbar, read as the forward run reads the file.
  Errors are `u_rms` plus the rank-one level error, remade each pass.
- **The reference wind in the state**: 181 coefficients at 0.99 deg beside the 1533 of the shear, with the
  two-scale prior (200 m/s over 30 deg, 60 m/s over 2 deg). Temperature, gradient and stability rows carry no
  derivative with respect to it, as ruled.
- **Keys: the eight of §2a and no ninth.** `range_Pa`; the four of `[reference_wind]`; `[[wind]] data` and
  `properties`; `[fit] vertical_reading`.
- **The property file** `sanchezlavega2000.toml`: `range_Pa` added and the comments corrected with the pages. Its
  hash has changed, so wind files built from it earlier will warn of a changed input.
- **Provenance**, as ruled, is the chain that exists: `voyager_fit_4_wind.nc` records the hash of its control file;
  the control file gives the two paths; the property file's comments give the source and pages.
- **The driver's four changes** as §8 of the pre-execution report; the spline reading is written into every forward
  run of the fit.
- `fits/voyager_fit_4/`: control file, wind, level file. Tests under `tests/step23_1/`.

## 3. Acceptance

| | check | result | measured against bound |
|---|---|---|---|
| 1 | Lindal unchanged; `voyager_fit_3` equal under the new code | pass | 0 of 10 files changed; his run made again equal, 0.0 K; 20 arrays of `voyager_fit_3`'s linearization and solve equal in every value |
| 2 | synthetic | **fail** | bins RMS 0.815 against 1; gaps largest 2.58 against 2 (§1 item 1) |
| 3 | converges, n by the tabulation rule | pass | 4 passes then 2; last change 0.035 K against 0.1 K; n = 2, last test 0.077 K against 0.2 K |
| 4 | stability, spline reading | pass | 0 of 10650 wind-grid layers over the adiabat in the section, 0 in the four runs; least stable margin +0.00095 against 0 to 0.002 |
| 5 | closure on layer means to 1 mbar | pass | 0.044, 0.047, 0.041 K against 0.1 K |

The fit took 2.8 h. `voyager_fit_3`'s spline product had 5 wind-grid layers over the adiabat (least -0.00166); this
product has none.

## 4. Reported (acceptance 6)

- **Misfit over expected**: 31.2 S 0.05, 74.2 S 0.04, 3.0 S 0.11, IRIS 110 mbar 1.06, 290 mbar 0.37, 730 mbar
  0.31, cloud winds 0.10, all 0.14 (`voyager_fit_3`: 0.04, 0.04, 0.10, 1.11, 0.64, 0.29, all 0.10). The cloud rows:
  observed minus model RMS 2.82 m/s, largest 15.0 m/s at 77.8 N (75.3 N); over `u_rms` RMS 0.24, largest 1.28. No
  row downweighted. The level error: median 0.39 m/s, largest 2.91.
- **Withheld bands**, predicted from everything else:

  | band | rows | error RMS (m/s) | prediction sd, median (m/s) | error over sd, RMS |
  |---|---|---|---|---|
  | 20 to 30 N | 16 | 36.8 (mean -29.9) | 55.3 | 0.60 |
  | north of the ring shadow | 3 | 9.3 | 39.3 | 0.24 |
  | south of the ring shadow | 3 | 12.3 | 30.3 | 0.35 |

- **Posterior sd of the wind**, median and largest, m/s (`voyager_fit_3`, reference wind held, in parentheses):

  | level | at data, 10 to 60 deg | at data, within 10 deg of the equator | ring shadow | poleward of the last rows |
  |---|---|---|---|---|
  | 1 bar | 7.3, 19.1 (4.7, 18.4) | 13.7, 41.3 (30.0, 158.6) | 57.5, 74.7 (26.5, 64.3) | 71.4, 83.4 (3.4, 6.9) |
  | 100 mbar | 15.4, 52.0 (11.9, 46.0) | 61.4, 223.5 (55.3, 229.7) | 74.3, 123.9 (48.1, 109.2) | 73.0, 83.9 (8.7, 17.7) |
  | 10 mbar | 84.0, 226.3 (83.6, 224.9) | 330.1, 761.2 (328.7, 767.5) | 330.4, 523.7 (325.9, 520.8) | 96.5, 103.7 (58.8, 71.0) |

  The reference wind's own posterior sd at data: median 8.2 m/s against a prior of 205.
- **The gaps with the 2 deg jet length.** Ring shadow, fitted reference wind at 398 mbar: 378 ± 29 at 9.9 S
  (8.0 S), 391 ± 61 at 7.4 S (6.0 S), 398 ± 64 at 6.2 S (5.0 S), 417 ± 52 at 3.7 S (3.0 S) m/s; the wind held
  until now was 386, 410, 420, 433, so the fit runs 7 to 22 m/s below it, well inside the sd. Step 0's prior-only
  sizing gave ± 51. Northern end: 10 ± 67 at 83.8 N (82.5 N), 7 ± 71 at 85.9 N (85.0 N). Southern end: -10 ± 77 at
  75.4 S (72.5 S), -13 ± 83 at 81.7 S (80.0 S). Step 0 gave 60 to 84.
- **Between delivered levels**: 4 of 10792 pairs over the adiabat in the section, largest excess 0.00096, which is
  0.0076 K across the pair, at 1188 mbar, 57.5 to 70.0 N planetocentric; none in the four runs (`voyager_fit_3`:
  62 pairs, 0.00397).
- **Delivered minus observed, RMS to 1 mbar**: 0.83, 0.51, 1.71, 2.91 K (`voyager_fit_3`: 0.86, 0.49, 1.67, 2.90).
- **100 mbar radii**, delivered minus measured: 36.3 N +0.8, 3.0 S +2.0, 31.2 S +6.2, 74.2 S +5.7 km (Step 0:
  +0.8, +2.5, +6.6, +6.0).
- **The product's own truncation**, 2 against 1 point per layer: 0.065, 0.066, 0.092 K.

## 5. Figures (`reports/figures/`), absolute first

`step23_1_profiles.png`, `step23_1_reference_wind.png` (Smith points and the Ingersoll and Pollard curve for
comparison only), `step23_1_section.png`, `step23_1_wind_sd.png`, `step23_1_wind_sd_levels.png`,
`step23_1_stability.png` (to 0.2 mbar), `step23_1_synthetic.png`.

## 6. For the review

1. The reading of acceptance 2's gap half (§1 item 1).
2. Whether the wind change above 100 mbar at the ring shadow's edge (§1 item 2) and the 0.70 K at 70 N (§1 item 3)
   are to be diagnosed. I have tried nothing.
3. On acceptance: the commit would hold the code, the CSV and its script, the property file, `fits/voyager_fit_4/`
   (control, wind, level), `tests/step23_1/`, this report and the figures. `reports/step22_2c/linear/` can go once
   this fit is accepted.

## 7. After the review (3 December 2026)

REVIEW_23_step1 reworded acceptance 2's gap half: over the gap nodes and the draws, the RMS of (recovered minus
truth) over the posterior sd no more than 1 and no more than 5 percent of values beyond two sd, and the same in
each named gap. `tests/step23_1/synthetic.py` now tests that, and it and the acceptance script were run again.
Measured: all the gaps 0.315 and 0.1 percent; the ring shadow 0.449 and 0.0 percent; north of the last row 0.209
and 0.0 percent; south of the first row 0.189 and 0.0 percent. **5 of 5 bounded checks pass.** No other number
of this report changed.
