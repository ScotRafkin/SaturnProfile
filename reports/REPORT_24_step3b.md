# REPORT 24, Step 3b: the reduction inside the fit, and a stop on one key

SPEC_24 v0.11 §11i, REVIEW_24_step3a_stop §4. Follows `REPORT_24_step3a.md`. **Both acceptances
of §11i item 1 pass. No Cassini fit has been run: the reduction needs your word on one key (§2).**
Nothing of Step 3 is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. What was built

**Item 1, the fit applies its own assumptions at run time.**
- **`driver.reduce_profiles`.** A radio profile whose entry names no kind T is produced from its
  kind N at its own latitude by a forward run: the fit's base run with only the anchor and the
  target changed, under `fits/<fit>/reduced/`. So it runs under the base run's composition,
  gravity, rotation, wind and boundary rule. The fit takes that run's pressure and temperature as
  the profile, with the source's sigma at the same level (checked: the run returns the kind N's
  refractivity level for level).
- **From that, everything the fit holds of a profile:** the radio rows' observed values, the
  reference's error term, the stability rows' anchor, and the temperature the prior is linearized
  at (below).
- **`reference.derive(..., under=)`.** For a reduced reference the fit's tabulated anchors and the
  product's reference are derived from the reduced profile under the same run's composition,
  gravity, rotation and wind. The composition is read from the run's file straight onto the derived
  levels, as the forward run reads it. The geodesy and the declared choices stay the source
  manifest's. The two boundary attributes pass through from the source's kind T (item 4 of
  REPORT_24_step3a §5). `casspian-level-reference` takes `--under` for the product made after a fit.
- **`read_control` and `copy_run` accept a run that names a shared composition file.** The copy
  names the same file, and a derived anchor's kind C does not replace it. A run with its own
  composition input is copied as before.
- **Nothing upstream is written.** No registered file changed. The files under `reduced/` are made
  again at every `read_control` (three runs, about 90 s alone).

**Item 2.** `linearize(..., wind_term_change=False)` by default. The term's code stays.

**Item 3.** `sample_deg` and `gap_deg` per entry in `fits/cassini_fit_1/cassini_fit_1.toml`, the
rule in a comment (§5). The nine scripts of Steps 21 and 22 that set
`problem.systematic_length_deg` are restated to `TemperatureGradients.size`, sizes by the levels'
order; Step 23's scripts did not use it. They parse; not yet run (at Step 3's commit, as ruled).
`tests/step19_1` still imports the removed thickness constants; it is outside the range you named.

**Two things §11i did not name, built because the fit cannot run without them. Say if either is
wrong.**
- **§11a item J was not in the code:** no radio row at pressures below `e p_b` for a profile whose
  source states a boundary. Now in `radio.py`: a layer whose upper edge is below the limit gives no
  row; the limit is the larger of the target's and the reference's. For a reduced profile `p_b` is
  the run's own (9.910 Pa, so 26.94 Pa); for a kind T it is the stated one. Profiles that state
  none are untouched.
- **`[prior] temperature_profile` is optional.** Absent, the prior is linearized at the reference
  as the fit holds it. For Cassini the only file it could name is the paper's kind T, 3.5 percent
  warm, or a run's product.

## 2. For ruling: `manifest` in a target's entry

**The fit has to be told where a target's kind N is, and no existing key does it.** Today
`[radio.reference]` has `thermo` and `manifest`; `[[radio.target]]` has `thermo` only.

**Built, pending your word:** an entry that names `thermo` is taken as that kind T states it. An
entry that names `manifest` and no `thermo` is reduced in the fit from the kind N its manifest
names. So `voyager_fit_4.toml` reads as before, and `cassini_fit_1.toml` gives each of the three
profiles a `manifest` and no `thermo`. That puts `manifest` in `[[radio.target]]`, where it has
not been: an existing key in a new table.

Alternatives I did not build:
- (b) Let `thermo` name a kind N and decide by the file's kind. No new place for a key, but the
  key's name then says the wrong thing.
- (c) Decide by comparing each profile's reduction inputs with the run's. Not clean: each
  profile's kind C is on its own levels, and Lindal's reference would then go through a forward
  run and `voyager_fit_4` would change at round-off.

## 3. Acceptance: `voyager_fit_4` unchanged. PASS

`tests/step24_3/fit4_linearization.py now`, then `unchanged`; log
`reports/step24_3/fit4_unchanged.log`. One linearization at its final state and its solve, the code
now by its defaults against `8ebe7f1`: **all 22 arrays equal in every value** (the prior, the wind,
`y`, `h`, `H`, `R`, the one-sided rows, the section's excess, the reference's margins, the settled
rows, the weights, the solved state). Run twice, the second time on the code as it stands in this
report: the same result both times.

## 4. Acceptance: each Cassini profile reduced inside the fit. PASS

`tests/step24_3/reduction_in_fit.py`; log `reports/step24_3/reduction_in_fit.log`.

| profile | levels | span (mbar) | against Step 2's `_model` run | sigma at the same level | top level (K) |
|---|---|---|---|---|---|
| Rev 123E, 1.9 N (1.5 N) | 414 | 0.0991 to 1289.8 | equal in every value | equal | 146.450 |
| Rev 125I, 1.9 S (1.5 S) | 320 | 0.0991 to 148.1 | equal in every value | equal | 150.130 |
| Rev 125E, 2.7 N (2.1 N) | 408 | 0.0991 to 1123.4 | equal in every value | equal | 149.130 |

- Against each kind T at the same level: 0.000 percent at the top to -3.52 percent below.
- Every run made names `data_static/composition/model_composition.nc`.
- The runs use a 100 mbar datum, not the base run's 1 bar: Rev 125I ends at 148 mbar. The datum
  places altitude only, which nothing here reads.

**The rows each profile gives** (layers of the wind grid, after the `e p_b` limit):

| profile | layers it spans | rows | span (mbar) |
|---|---|---|---|
| Rev 123E (reference) | 41 | 36 | 0.316 to 1259 |
| Rev 125I | 31 | 26 | 0.316 to 125.9 |
| Rev 125E | 40 | 35 | 0.316 to 1000 |

Five layers above 0.316 mbar give no row.

**The fit's anchor returns the reduced profile.** The reference tabulated by `derive` under the
run, then carried by a forward run back to its own latitude, against the reduced profile on 41
layer means:

| points per layer | levels | under the base run's wind: RMS; largest (K) | under the start's wind on the basis |
|---|---|---|---|
| 1 | 456 | 0.0046; 0.0092 | 0.0136; 0.0285 |
| 2 | 497 | 0.0046; 0.0092 | 0.0136; 0.0284 |
| 4 | 579 | 0.0046; 0.0092 | 0.0134; 0.0272 |

- The top level returns 146.450 K at 9.910 Pa: the boundary rule holds through the derivation.
- The anchors' smallest stability margin is +0.0186 on the wind grid's layers.
- The largest 0.009 K is at 0.355 mbar, near the top. Not examined; under the 0.2 K tabulation
  tolerance by a factor of 20.

## 5. The rows against distinct latitudes (item 3)

`tests/step24_3/cassini_rows.py`, now reading each entry's sampling; log
`reports/step24_3/cassini_rows.log`. The spacing is the median over a dataset's distinct latitudes
at a level, the same at both of its levels.

| dataset and level | median spacing; `sample_deg`; `gap_deg` | rows; distinct latitudes | gradient error per rad, stated; scatter |
|---|---|---|---|
| Fletcher 110 mbar | 4; 4; 2 | 33; 36 | 0.117; 0.054 |
| Fletcher 330 mbar | 4; 4; 2 | 33; 36 | 0.103; 0.040 |
| Sinclair 145.1 mbar | 10; 10; 5 | 11; 13 | 0.041; 0.046 |
| Sinclair 2.1 mbar | 10; 10; 5 | 11; 13 | 0.028; 0.031 |
| Sylvestre 10 hPa | 5; 5; 2.5 | 16; 18 | 0.108; 0.080 |
| Sylvestre 1 hPa | 5; 5; 2.5 | 16; 18 | 0.045; 0.072 |

No dataset now has more rows than latitudes. Sylvestre's spacing runs from 3.8 to 10 deg; over
both levels pooled the median is 4.8, since the two levels were read at slightly different
latitudes. I took 5.

## 6. Noted, not acted on

**The reduced temperature depends on the wind at the profile's own latitude.** The forward run
forms pressure from refractivity with the effective gravity under its wind. At the equator the
wind's part of gravity is about 0.13 m/s2 at 400 m/s, 1.5 percent. The reduction is made once,
under the base run's wind (the Sanchez-Lavega cloud wind, no shear), as the acceptance requires,
and the observed values then stay fixed while the state's wind moves. The one measurement here:
the same anchor under the start's wind projected on the basis returns the profile to 0.028 K, not
0.009 K. I have not sized it for a large move of the equatorial wind, where Sayanagi gives no rows
and the reference wind's prior is 200 m/s wide. By arithmetic 100 m/s is about 0.4 percent, 0.5 K,
common to the three profiles, which the level offset would absorb. Reported for your judgment
before the fit; not diagnosed.

**The wind term's companion part** (item 2, report only) is not done. It needs one more
linearization of `voyager_fit_4`; the forward runs of part 4 are kept. I will do it with the fit
unless you want it first.

## 7. Timings

- `read_control` for `cassini_fit_1`, with the three reductions: 191 s beside another job.
- The reduction check: 887 s in all, most of it the six runs of part 3 and the anchors.
- One linearization of `voyager_fit_4`: 1040 s alone (1006 s at Step 3a); 1290 s beside the
  reduction check. The solve is 2 to 3 s.

## 8. Files since REPORT_24_step3a

New: `fits/cassini_fit_1/cassini_fit_1.toml`; `tests/step24_3/reduction_in_fit.py`; this note.
Changed: `src/casspian/tools/estimation/driver.py`, `radio.py`, `reference.py`;
`tests/step24_3/fit4_linearization.py`, `cassini_rows.py`; `tests/step21_1/accept_step21_1.py`;
`tests/step22_0/linearize_h4.py`, `size_step22_0.py`; `tests/step22_1/accept_step22_1.py`,
`check_flat.py`, `check_level_offset.py`, `trial_reference.py`; `tests/step22_1b/size_stability.py`;
`tests/step22_2/check_hinge_rule.py`.
Not tracked: `fits/cassini_fit_1/reduced/`, `work_anchors/` and `work_reduction_check/` (the
check's runs).
