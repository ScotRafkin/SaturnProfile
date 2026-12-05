# REPORT 24, Step 2c: the boundary rule, the identity, the adiabat, Sayanagi's table

Answers `REVIEW_24_step2.md` §6, items 1 to 5, with the author's rulings: (a) hold `T_b`;
`[composition]` optional; the model's composition stays in `data_static/composition/`. Follows
`REPORT_24_step2b.md`. Acceptance: **8 of 8** (check 8 is new, Sayanagi's). Nothing since `58c4b5c`
is committed. Three things to rule on are in §7.

Latitudes are planetographic, with planetocentric in parentheses, unless said.

## 1. The upper boundary (item 1)

**Built.** `p_b_rule = "source_boundary_temperature"`: the top level's temperature is held and the
boundary pressure follows from the run's composition, `p_b = k T N / R_bar` at that level.
- It is refused unless the anchor's kind T states a temperature boundary. Kind T now carries
  `boundary_temperature_K` and `boundary_pressure_Pa` when the scalars file has `[boundary]` (two
  attributes, written by `tools/profile_inputs.py`; the three Schinder kind T and kind N were
  rebuilt for them).
- Closure mode refuses any rule but `anchor_profile_top`. Lindal's and Kliore's runs name the old
  rule and are untouched.
- Used by every run under the model's composition (`_composition`, `_model`, `cassini_base`,
  `cassini_base_125e`). All 27 of the step's runs were made again.

**What is held is the traced top-level temperature, not the literal 150 K (§7.1).** The traced
profiles start at 0.10233 mbar with 146.45, 150.13 and 149.13 K, not at 0.1 mbar with 150 K.

**Check 3 again: PASS.** Change of temperature at the same level, percent, the three profiles
alike to the digits shown:

| | top (0.102 mbar) | 1 mbar | 10 mbar | 100 mbar and deeper |
|---|---|---|---|---|
| composition | 0.000 | -3.151 | -3.475 | -3.507 to -3.511 |
| gravity | 0.000 | -0.010 | -0.011 | -0.011 |
| the two together | 0.000 | -3.161 | -3.485 | -3.518 to -3.522 |

- Before, with the pressure held: +3.260, -2.818, -3.441, -3.504 to -3.511.
- The boundary pressure falls from 10.233 to 9.910 Pa (-3.16 percent).
- I added to the pass condition that the top change under the model's composition is within 0.001
  percent. Declared; take it out if unwanted.
- The control returns 0.000 on all three.

**Check 5 again: PASS.**

| run | levels | span (mbar) | top level (K) | identity (K) | smallest stability margin |
|---|---|---|---|---|---|
| `cassini_base` | 414 | 0.0991 to 1290 | 146.545 | 6.28e-3 | -0.038 at 1001 mbar |
| `cassini_base_125e` | 414 | 0.0991 to 1290 | 146.427 | 6.27e-3 | -0.038 at 1001 mbar |

- The top level is the reference's 146.45 K carried to the target's latitude, the same as under the
  paper's composition (146.545 and 146.427 K there too).
- Two levels negative in each, as before: the margin did not move with the boundary.
- Delivered minus the target's own anchor under the same composition: to Rev 125I RMS 4.08 K,
  largest 18.8 K (was 4.2 and 19.4); to Rev 125E RMS 2.04 K, largest 7.3 K (unchanged).

**Check 1 again: PASS.** 31 files, 219 variables, 0 differences in value (the one written attribute
of `lindal_wind.nc` as in the first report). Registered files clean.

**Check 6 again: PASS.** The 88 existing transfer runs made again by the final code, against the
pass made with `forward/transfer.py` as committed: 15,530 variables, no difference.

## 2. `[composition]` optional; where the file lives (item 2)

Both stand as built. `data_static/composition/README.md` is new, one line: the file is built, and
how. The keys (`added_levels_Pa`, the optional section, `source_boundary_temperature`) are for
`docs/CONTROL_FILES.md` at the spec's close.

## 3. The pressure identity (item 3)

One run of `cassini_base` with `transfer.place` reading the composition at the run's own pressures
instead of the anchor's tabulated ones:

| composition read at | identity (K) | levels above 1e-6 K |
|---|---|---|
| the anchor's tabulated pressures (as built) | 6.28e-3 | 24, the shallowest at 760 mbar |
| the run's own pressures (test only) | 1.08e-8 | 0 |

- So §5.4 of the last report is the cause: ammonia, below about 830 mbar of the tabulated scale.
- The temperature differs by under 5e-5 K at every level between the two. My earlier estimate of
  0.02 K was high.
- No code change. `transfer.py` is as before the test; the test run is removed.

## 4. The stability margin (item 4, report only)

**Which heat capacity.** The mixture's. `stability_margins` takes `kappa = R / c_p` with
`c_p = sum x_i c_p,i(T)` over the run's kind C: normal hydrogen (ortho fraction frozen at 3/4),
helium at 5/2 R, minor species as rigid rotors. Helium is already in it.

| at Rev 123E's levels, 912 to 1380 mbar | kappa |
|---|---|
| pure normal hydrogen | 0.329 to 0.343 |
| the model's mixture | 0.333 to 0.346 |
| the paper's mixture | 0.335 to 0.348 |

**Rev 123E against the adiabat** (`tests/step24_2/adiabat_123e.py`; every level in
`reports/step24_2/adiabat_rev123e.csv`; figure `reports/figures/step24_2_adiabat_rev123e.png`).
The traced points at the paper's pressures, 19 levels, with the adiabat of the paper's mixture
from the 912 mbar level down:
- **Over the whole span the profile is subadiabatic.** `d ln T / d ln p` is 0.321 against a kappa
  of 0.335 to 0.348. At 1380 mbar the traced point is 1.24 K colder than the adiabat (1.11 K
  against the model's mixture, 0.91 K against pure normal hydrogen).
- Between adjacent levels the slope runs from 0.291 to 0.382, median 0.313. Two of 18 layers are
  negative: -0.039 near 1084 mbar and -0.007 near 1334 mbar.
- **In kelvins the two layers are 0.125 K and 0.023 K** of excess across one layer. The reading
  error of two traced points in quadrature is 0.14 K, a margin of 0.044 across one layer.
- One bar is drawn in the span: 0.025 K (half) at 1000 mbar. The 0.125 K is outside that bar and
  inside the reading error.
- So the steep layers are single layers at the size of the tracing's reading error, in a span that
  is stable as a whole. A comment by the review's own test, with this caution: a layer by layer
  stability row on traced points 0.023 in ln p apart would be testing the tracing.

## 5. Sayanagi's table (item 5, §11d)

**Built.** `src/casspian/tools/sayanagi2013/cloud_table.py` writes
`data_static/winds/sayanagi2013_cb2_20100907.csv` and `.toml` from Kunio's file.
- Rows: his own values at every 0.5 deg of planetocentric latitude from 15 to 70 N, none where
  his file has no row; latitude converted to planetographic on the paper's 60268 by 54364 km
  ellipsoid.
- Error: the full width at half depth of the correlation trough of Fig. 14b through the row's
  speed, divided by 2.355, with 3.8 m/s in quadrature. The panel is read from the PDF page
  rendered at 600 dpi, its axes from the long ticks. The floor is the gray at the table's speed;
  the background is the row's median gray.
- The 4 m/s is gone. The traced curve of Step 1 (`sayanagi2013_fig15a.csv`) stays as a record,
  marked NOT AN OBSERVATION in its header and in its tool; its values are unchanged.

**Check 8 (new): PASS.**
- 111 grid latitudes; 91 have a row in his file, 20 fall in its gaps; 2 dropped for no width;
  **89 rows written.**
- Wind equal in value to his file at every row.
- Error: median 14.1 m/s, 8.4 to 46.3.
- From 39.5 to 42 N (planetocentric): 15.3, 46.3, 38.2, 35.0, 18.3, 22.3 m/s, against his own
  estimate of 20 to 30 near 40 N.
- The widths drawn over Fig. 14b, for the author:
  `reports/figures/step24_2_sayanagi2013_fig14b_widths.png`. By eye they follow the dark band.
  The center of each width is within 21 m/s of the table's speed, median 1.6 m/s.

## 6. Timings

| piece | wall time |
|---|---|
| the 88 transfers again, six at a time | 1847 s; their comparison about 12 min |
| acceptance script: with check 1's rebuild, beside that pass; without it, alone | about 9 min (rebuild 271 s; 171 s alone); 266 s |
| one Cassini forward run, six at a time | 61 to 89 s |
| the three kind T again (stage two), under load | about 25 min |
| Sayanagi's table, page render included | under 1 min |
| the adiabat comparison | a few seconds |

Reading products still dominates the acceptance script and the comparison. Not profiled.

## 7. For ruling

**7.1 Which temperature is held.** The review's words are "the source's `T_b` from the scalars
file at the top level", and also "the top changes by 0". They differ: the tracing's top level is
0.10233 mbar with 146.45, 150.13 and 149.13 K. I hold the traced value, so the top changes by 0
and the paper's profile is reproduced under its own composition. Holding the literal 150 K at
that level would move the three tops by +2.4, -0.09 and +0.58 percent. The scalars file's
`[boundary]` serves as the gate only. If the literal 150 K is wanted, it is a one line change.

**7.2 Two attributes on kind T,** `boundary_temperature_K` and `boundary_pressure_Pa`, so the
general tool can see that a temperature boundary is stated without knowing the source. Not asked
for by name. Only the first is read by code; the second is the pressure that goes with it.

**7.3 The widths near 40 N** are wider than his estimate at three rows (35 to 46 m/s at 40 to
41 N), where Fig. 14b shows two troughs close together and the half depth walk spans both. The
gray scale is taken as linear in the correlation signal; the figure gives no scale bar. The two
frame rows (15.0 and 70.0 N) have no width because the panel's frame lies on them.

## 8. Files since `58c4b5c`, beyond those of `REPORT_24_step2b.md` §7

New: `src/casspian/tools/sayanagi2013/cloud_table.py`; `data_static/winds/sayanagi2013_cb2_20100907.csv`
and `.toml`; `data_static/composition/README.md`; `tests/step24_2/adiabat_123e.py`; figures
`step24_2_sayanagi2013_fig14b_widths.png`, `step24_2_adiabat_rev123e.png`; this report.
Changed: `src/casspian/forward/transfer.py` (the rule); `lib/control.py` (its name);
`tools/profile_inputs.py` (the two attributes); `tools/sayanagi2013/cloud_winds.py` and
`sayanagi2013_fig15a.csv` (the mark); the three Schinder kind T and kind N; the step's run
files; `tests/step24_2/accept_step24_2.py`, `build_runs.py`; the two step figures.
