# REPORT 24, Step 3c: the synthetic test fails at the equator. Stopped before the fit

SPEC_24 v0.12 §9 Step 3 acceptance 2, §11j. Follows `REPORT_24_step3b.md`. **Acceptance 2 fails
as written, in one place: the wind between the equator and 15 N. `cassini_fit_1` has not been
run.** By the standing rule I stop here and have not changed anything to make it pass. Nothing of
Step 3 is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. What was done since Step 3b

- **§11j item 1:** `manifest` in `[[radio.target]]`, as built.
- **§11j item 2, built:** `driver.reduce_again`. At the start of every linearization (and of the
  search for the tabulation) the profiles the fit reduces are reduced again under that state's
  wind. The radio rows' observed values, the row limits, the stability rows' anchor and the fit's
  tabulated anchors are made again from them. No row carries the change of the observed values
  with the wind. Skipped where the wind is the one of the last reduction. The prior stays
  linearized at the reference as `read_control` reduced it, under the base run's wind.
- **§11j item 4:** Sylvestre 4.8 and 2.4 deg. **This needed a change in `gradient.read_levels`:**
  rows stood only where a grid latitude is an exact multiple of `sample_deg`, and 4.8 on the wind's
  0.5 deg grid gives a row every 24 deg. Rows now stand at the grid latitude nearest each multiple.
  For a spacing the grid holds this is the same set (checked for 4 deg; and `voyager_fit_4` below).
  Sylvestre: 16 rows against 18 latitudes at each level.
- **`tests/step19_1`** restated to the per-dataset thickness. Not yet run, with the others, at the
  commit.
- **A run whose anchor does not reach its datum takes the 100 mbar datum** (`copy_run`): Rev 125I
  as reference ends at 148 mbar and the target runs name 1 bar. The datum places altitude only.
  Not used by `cassini_fit_1` or `voyager_fit_4`.
- **`voyager_fit_4` unchanged again** after the first three items: 22 arrays equal in every value
  (`reports/step24_3/fit4_unchanged.log`, 1040 s). The datum change came after; it does not touch
  that fit's path, and I will run the check once more at the commit.
- Scripts written, not yet run: `tests/step24_3/fit_step24_3.py` (the fit, with `--start`),
  `build_variants.py` (control files for the two starts, the two reference swaps and the
  within-window check, under `reports/step24_3/`).

## 2. The synthetic test

`tests/step24_3/synthetic.py`; log `reports/step24_3/synthetic.log`; figure
`reports/figures/step24_3_synthetic.png`.

- **The truth:** `voyager_fit_4`'s final state on this fit's basis. Note `cassini_base`'s reference
  level is 1 bar where `voyager_fit_4`'s is 398 mbar, so the truth is Voyager's wind with its
  reference wind placed at 1 bar. It is a known wind with real jets, which is what the test needs.
- **The sampling:** one linearization at the truth, 2 points per layer; 20 draws of every row's
  error; each solved as a pass solves it. Rows: Rev 125I 26, Rev 125E 35, Fletcher 33 and 33,
  Sinclair 11 and 11, Sylvestre 16 and 16, Sayanagi 89.
- **The check:** the wind on 351 latitudes to 87.5 deg at the reference level (1 bar), 100, 10 and
  1 mbar. RMS of (recovered minus truth) over posterior sd no more than 1; no more than 5 percent
  beyond two sd.

| where | level | RMS | beyond two sd | |
|---|---|---|---|---|
| overall | 1 bar | 0.886 | 6.1 % | **FAIL** |
| | 100 mbar | 0.776 | 4.3 % | pass |
| | 10 mbar | 0.390 | 0.0 % | pass |
| | 1 mbar | 0.309 | 0.0 % | pass |
| south of 15 N (no cloud wind) | 1 bar | 0.995 | 10.0 % | **FAIL** |
| | 100 mbar | 0.856 | 6.8 % | **FAIL** |
| | 10 mbar | 0.462 | 0.0 % | pass |
| | 1 mbar | 0.360 | 0.0 % | pass |
| north of 70 N (no cloud wind) | all four | 0.22 to 0.46 | 0.0 % | pass |
| the southern hemisphere at 1 mbar | 1 mbar | 0.272 | 0.0 % | pass |

The RMS bound holds everywhere. The share beyond two sd does not, at 1 bar and 100 mbar.

## 3. Where and what, measured

**Every value beyond two sd lies between the equator and 12 N (10 N), and it is the same error in
every draw.** At 1 bar:

| latitude | mean error over the draws (m/s) | scatter over the draws (m/s) | posterior sd (m/s) | draws beyond two sd |
|---|---|---|---|---|
| 35.4 S (30.0 S) | +6 | 6 | 199 | 0 % |
| 18.4 S (15.0 S) | -109 | 10 | 180 | 0 % |
| 12.3 S (10.0 S) | -192 | 11 | 168 | 0 % |
| 6.2 S (5.0 S) | -236 | 12 | 152 | 0 % |
| equator | -255 | 12 | 133 | 15 % |
| 5.0 N (4.0 N) | -293 | 11 | 116 | 100 % |
| 7.4 N (6.0 N) | -272 | 11 | 107 | 100 % |
| 12.3 N (10.0 N) | -216 | 10 | 90 | 100 % |
| 14.8 N (12.0 N) | -115 | 12 | 78 | 0 % |
| 18.4 N (15.0 N) | -11 | 14 | 24 | 0 % |

- The recovered equatorial jet is 250 to 290 m/s too slow. The draws differ from each other by
  only 10 to 12 m/s there, so the data's noise is not the cause: the error is the prior's pull.
- The reference wind's prior has zero mean, 200 m/s over 30 deg and 60 m/s over 2 deg. The truth's
  equatorial jet is about 450 m/s, more than two prior sd from zero. With no cloud wind south of
  15 N the estimate falls toward zero, and its posterior sd narrows toward the rows at 15 N faster
  than the error does. South of the equator the same error stays inside two sd because the sd
  stays near 170 to 200 m/s.
- The same pattern at 100 mbar (mean error -205 to -312 m/s from 4 to 10 N, 75 to 100 percent of
  draws beyond two sd).
- Over all latitudes south of 15 N, the RMS of the mean error over the sd is 0.99 at 1 bar; of
  the scatter alone, 0.07.

So the test shows what §0a item 2 says in words, with a number: in this epoch's data the
equatorial wind is the prior's, and a jet of Voyager's strength is not recovered. It also shows
the posterior sd is too small by a factor of about 2.5 between the equator and 12 N for such a jet.

Not examined: whether the temperatures (the radio pair 3.6 deg apart and the rows) carry any
weight on the equatorial wind with the wind term's change in the rows, which is off (§11i item 2).

## 4. For ruling

The test fails as written and the cause is the prior against the truth chosen, in a region the
specification already names as a limit. I see these readings; the choice is yours.

1. **The limit stands and the test is restated** to exclude the band the data cannot reach, with
   the equatorial error reported beside the product (the wind from the equator to 15 N is the
   prior's; a jet there is underestimated by up to its full strength).
2. **The prior is changed** (a mean for the reference wind, or a wider broad part). SPEC_24 §6
   item 6 holds this for the time coupling, and it would be tuning to this result unless ruled.
3. **A different truth:** a draw from the prior, which tests the solver's statistics and not
   whether a real jet is recovered. SPEC_23's test used a real wind.
4. **More data at the equator in the window,** if any exists that the window rule admits.

Also for your word: whether `cassini_fit_1` runs before this is settled. I have not started it.

## 5. Timings

- One linearization of the Cassini problem at 2 points per layer: **2305 s,** against 1040 s for
  `voyager_fit_4`. It now holds the three reductions and the anchors made again, but those were
  about 200 s when measured alone; where the rest goes I have not measured. At that rate a fit of
  10 linearizations is 6.5 hours, and the six fits of the plan about 40.
- The 20 solves and the figure: under 2 minutes.

## 6. Files since REPORT_24_step3b

New: `tests/step24_3/synthetic.py`, `fit_step24_3.py`, `build_variants.py`;
`reports/figures/step24_3_synthetic.png`; this note.
Changed: `src/casspian/tools/estimation/driver.py`, `gradient.py`;
`fits/cassini_fit_1/cassini_fit_1.toml`; `tests/step19_1/accept_step19_1.py`.
