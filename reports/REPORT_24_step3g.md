# REPORT 24, Step 3g: the heights under the wind at each pressure, the product's own tabulation, the refit

SPEC_24 v0.16 section 11n. 8 December 2026. Nothing is committed.

**Where it stands.** The fix is in and both of section 11n's checks pass. `cassini_fit_1` is fitted again and all
five bounded Step 3 acceptances measured on it pass; acceptances 6 and 7 wait for the variants, which are running.
Two things need a ruling before more is done: `voyager_fit_4` changes past materiality in the wind (section 4),
and the variant with Rev 125I as reference cannot be built (section 5).

## 1. What changed in the code

1. **`hydrostatic_height`** (`tools/profile_inputs.py`) takes `wind_ms`, a wind at each pressure, by name, and has
   no default. Nothing inside it chooses.
   - A source's reduction (`build_traced_inputs`, which Lindal's and Schinder's ingests call) passes the one wind
     its source assumed: the set's kind W at its reference level, at every height.
   - The derived reference and the fit's anchors (`estimation/reference.py`, `derive`) pass the fitted wind at each
     pressure at the anchor's latitude, read as the run that starts from the anchor reads it (linear or spline).
2. **`refrac.anchor.wind_column`** (new): kind W at one latitude and each of a set of pressures. Under the linear
   reading a wind that does not change with pressure returns the reference level's value exactly.
3. **`refrac/reduce.py`**: the tilt of the local vertical at each level takes the wind at that level. A reduction
   manifest names no reading, so the tilt reads kind W linearly in `ln p`.
4. **Where the fitted wind comes from.** With `under` (Cassini), it is the wind of the reference's own run. A fit
   that takes its reference as the source states it (Voyager) had no fitted wind in `derive`; the driver now
   writes the state's wind and passes it (`wind`, `reading`), and makes its anchors again when the wind changes.
   `casspian-level-reference` takes `--wind` and `--wind-reading` for the same.
5. **Tabulation.** The product's reference finds its own points per layer by the fit's rule
   (`driver.find_product_points`): at the start where the product's section is in the rows, and at the final state
   with the level offset as written. The level file's `points_per_layer` is now the product's reference's, which
   is what `casspian-level-reference` reads; the fit's anchor's stays in the wind file. No key is added to any
   control file.
6. **The part layer below the last node** is one more layer of the smoothing, with the last layer's offset,
   tabulated as the others are.

**Three choices of mine, for the review.**
- For the Voyager fit only the heights take the fitted wind. The anchor's `r0` and latitude, and the tilt, stay
  under Lindal's wind as before. That is the narrowest reading of the ruling.
- The part layer above the first node is left as it was. The ruling names the one below.
- `points_per_layer` in the level file changed its meaning (item 5). `voyager_fit_4`'s level file still holds the
  fit's anchor's 2.

## 2. Section 11n's two checks

| check | result |
|---|---|
| Lindal's and Kliore's files rebuilt equal in every value | PASS: 32 files (kinds T, D, N and manifests of Lindal, Kliore, the three Voyager and the three Cassini radio profiles), 703 variables, 0 differences in value (`reports/step24_3/unchanged.log`) |
| the product at its reference's latitude returns its reference within 0.2 K | PASS: RMS 0.005 K over 311 levels from 0.2 mbar, largest 0.009 K at the levels the log lists (`product_at_reference.out`). Before: 0.2 to 1.9 K |

**The tilt's size** (`tilt_size.log`), under `cassini_fit_1`'s wind. It enters only what the reduction records of
its projection; no radius, refractivity or pressure reads it.

| latitude (planetocentric) | largest change of the tilt | projection's largest departure in radius, one wind | the wind at each level |
|---|---|---|---|
| 1.5 N | 0.035 deg, at 0.1 mbar | 0.12 m | 0.93 m |
| 40 N | 0.017 deg, at 0.1 mbar | 21.9 m | 23.2 m |

## 3. `cassini_fit_1`, fitted again

18,607 s (12,430 s before). First fit 3 passes, second 1; last change in delivered temperature 0.033 K.

**One more pass than before.** Pass 2 moved the delivered temperature by 0.42 K (0.09 K before): the anchor's
heights now move with the wind, and that dependence is in no row. I have not examined it further.

| acceptance | result |
|---|---|
| 2, synthetic | PASS, unchanged (no fit enters it) |
| 3, convergence and tabulation | PASS. The fit's anchor 2 points per layer (0.0004 K at 2 against 1). The product's reference 8: 1.99 K at 2 against 1, 0.52 K at 4 against 2, 0.13 K at 8 against 4; at the final state 0.085 K |
| 4a, no layer over the adiabat | PASS. 0 of 23,359 layers in the section, 0 in the three runs; least stable margin +0.0156 at 35 N, 649 mbar |
| 4b, no layer more than 0.002 over | PASS |
| 5, closure within 0.2 K on layer means | PASS. Rev 125I 0.026 K, Rev 125E 0.025 K; the reference 0.029 K |
| 6, two starts | open: the variant is running |
| 7, the reference swap | open: one variant running, one cannot be built (section 5) |

**The margin between delivered levels, again:** 0 of 23,927 level pairs over the adiabat in the section, smallest
margin +0.0123; none in the three runs. The 71 pairs at 1262 to 1266 mbar are gone.

**Misfit over expected, after the systematic parts:** Rev 125I 0.28, Rev 125E 0.43, Fletcher 0.28 and 0.17,
Sinclair 1.07 and 1.24, Sylvestre 0.03 and 0.02, Sayanagi 0.07, all 0.14.

**What the refit changed** (`refit_change.log`):
- The wind near the equator, where it is weakly held. The reference wind moved by at most 0.15 m/s.

  | mbar | largest change (m/s), at | RMS (m/s) | largest over posterior sd |
  |---|---|---|---|
  | 316 | -21.2, 0.6 N | 2.8 | 0.12 |
  | 100 | -34.6, 0.6 N | 4.7 | 0.13 |
  | 10 | -56.8, 0.6 N | 8.0 | 0.08 |
  | 1 | -66.5, equator | 9.8 | 0.06 |

- The level offset rose by 1.05 to 1.29 K from 0.35 to 9 mbar, 0.4 to 0.8 K from 11 to 140 mbar, and 0.07 to
  0.33 K below. This is the warm bias of the model side that Step 3f found, now gone.

## 4. Acceptance 1: `voyager_fit_4` changes past materiality

One linearization at its final state and its solve, the code now against `8ebe7f1` (`fit4_change.log`). The prior's
mean is as the code now gives it; acceptance 1 with the mean set to zero stays for the commit.

| quantity | change |
|---|---|
| observed side of the 216 radio rows | none |
| model side of the radio rows | at most 0.065 K, mean +0.044 K |
| the product's reference's margins | +0.0112 in the last layer (1122 to 1259 mbar), -0.0031 in the one above, under 0.001 elsewhere |
| one-sided rows live in the solve | 871, was 870 |
| the wind the one solve leads to | at most 34 m/s; at 1000 mbar +25.7 m/s at 6.2 S where the wind is 411 m/s (6 percent, 0.82 of the posterior sd); RMS 4.5 to 5.0 m/s at every level |
| delivered temperature the solve leads to | at most 0.14 K |

The temperature is inside materiality; the wind is past 5 percent near 4 to 6 S.

Two ruled changes act here and I have not separated them. The heights account for the radio rows' 0.065 K. The
margins moved only in the last two layers, which is where the part layer's smoothing changes the spline; margins
do not read heights.

**For ruling:** whether `voyager_fit_4` is fitted again. It would replace its registered wind and level files, and
its Step 22 and 23 products follow from them.

## 5. The variant with Rev 125I as reference cannot be built

`cassini_ref_125i` stopped in its first anchor: `refrac.reduce.composition_closure` refuses the composition. Rev
125I ends at 148 mbar. On those levels the model's composition has H2 in a constant ratio with NH3 as well as with
He, so the check finds two partners for the declared share and refuses. It is an accepted tool's refusal the spec
did not foresee; nothing is changed.

**For ruling:** whether acceptance 7 stands on Rev 125E alone, or the closure check is to accept the declared
partner where more than one fits.

## 6. Still open

- Acceptances 6 and 7 and the within-window check: `cassini_start_voyager`, `cassini_ref_125e` and
  `cassini_window` run one after another from 08:30 MST, about 5 hours each. Their sections follow.
- Section 11c's pair strength, when the HITRAN files are in `docs/`.
- Acceptance 1 with the prior mean set to zero; the restated Step 19, 21, 22 and 23 suites; the commit.

## 7. Timings

| job | seconds |
|---|---|
| `cassini_fit_1` | 18,607 (5 linearizations in the passes against 4 before; the product's tabulation tests, 4 anchors and 8 runs at the start, 2 and 4 at the end) |
| the registered files' rebuild check | about 1,300, nearly all in the eight reductions' anchor marches |
| the product: reference, three runs, two at half the points, the section | 559 (each run 271 to 314 s at 338 levels; 264 to 302 s at 86 levels before) |
| `voyager_fit_4`'s one linearization | 1,139 (1,020 before) |

Where a linearization's time goes is as Step 3e reported; the split of the pool's waiting between the two job
types is still not made.

## 8. Files

- Code: `src/casspian/tools/profile_inputs.py`, `src/casspian/refrac/anchor.py`, `src/casspian/refrac/reduce.py`,
  `src/casspian/tools/estimation/reference.py`, `src/casspian/tools/estimation/driver.py`.
- Tests: `tests/step24_3/unchanged.py`, `tilt_size.py`, `refit_change.py`, `fit4_change.py` (new);
  `accept_step24_3.py` (checks 3, 4b and 5 restated), `fit_step24_3.py`.
- Logs under `reports/step24_3/`: `acceptance.log`, `unchanged.log`, `tilt_size.log`, `refit_change.log`,
  `fit4_change.log`, `product_at_reference.out`, `cassini_fit_1.out`. The fit before this step is kept under
  `reports/step24_3/before_11n/`.
- Figures, remade: `reports/figures/step24_3_*.png`.
