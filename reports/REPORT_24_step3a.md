# REPORT 24, Step 3a: the fit's code for the Cassini epoch, and a stop before the fit

SPEC_24 v0.9 §9 Step 3. This note covers the code deliverables, acceptance 1, and the
finite-difference check. **No Cassini fit has been run: stopped on one finding the specification
did not foresee (§5), and on what the finite-difference check shows (§4).** Nothing of Step 3 is
committed.

## 1. What was built

- **The local fit moved** to `tools/estimation/local_fit.py` (§11a, moves), with
  `derivative_of_value`. `tools/iris/` imports it from there. One addition: `fit(..., uncertainty=)`
  carries stated errors through the same fit (§11a item E). With uniform stated errors equal to the
  residual scatter the two error forms agree (0.069 against 0.071 K/deg, IRIS 110 mbar, median).
- **Temperature rows, one entry per dataset** (`gradient.py`, `driver.read_control`). `[gradient]`
  is read as an array of one. Per entry: table, property file, `levels_Pa`, `sample_deg`,
  `gap_deg`, `[systematic]`. Printed levels are numbers. A group's label is the file's stem and the
  printed level. Tables are read by `lib.io.read_csv`, so comment lines and a date column pass;
  `wind.read_wind` now reads the same way (Sayanagi's table has comment lines).
- **The row width from the property file,** `[layer_thickness_ln_p]`, required for every level
  used. The quadrature follows the width: pieces no thicker than 0.5 in `ln p`, five
  Gauss-Legendre points each. At 0.5 the nodes and weights equal the old ones in every bit.
  `iris_properties.toml` has 0.5 at its three levels with its source.
- **Stated errors:** used wherever the table has `temperature_uncertainty_K`; the scatter otherwise.
- **The wind term's change with the whole state** (§11a item G), `gradient.WindTermChange`: in the
  targets' radio rows, the targets' one-sided rows and the one-sided rows at every delivered
  latitude. `delta a = A0 delta u + A1 d(delta u)/dphi`, with `A1 = -2 Omega_abs cos(phi) / g` and
  `A0 = -(2 / (g r)) du/dphi`. Formed on the wind's grid as `wind_term` forms `a`, integrated along
  the path with the path's ends as nodes. `linearize(..., wind_term_change=False)` gives the rows as
  before.
- **Left out, by construction:** gravity and the surface are held, as `balance_weight` holds them;
  and the weight's own change with the wind (`delta w * s`) is in no row. The gradient rows did not
  get the term: the specification names the radio and stability rows only.

Names in the general tool that still say IRIS: the wind file's attributes
`iris_systematic_per_rad` and `iris_systematic_latitude_correlation`, and one printed line. Left as
they are; renaming an attribute is a key change and needs your word.

Old acceptance scripts that set `problem.systematic_length_deg` (Steps 21 to 23) no longer run as
written: the length and form are each dataset's now, set by `TemperatureGradients.size`.

## 2. Acceptance 1: `voyager_fit_4` under the new code. PASS

`tests/step24_3/fit4_linearization.py`; log `reports/step24_3/fit4_linearization.log`. One
linearization at the fit's final state (its checkpoint, 2 points per layer, its level offset, its
systematic sizes) and its solve, with the code at `8ebe7f1` and with the code now.

- **Without the wind term's change, every array is equal in every value:** the prior, the wind,
  `y`, `h`, `H`, `R`, the groups' pattern, the one-sided rows' `z` and `D`, the section's excess, the
  reference's margins, the settled rows, the weights and the solved state. 22 arrays.
- **With it,** `y`, `h`, `R`, `z` and the excess are unchanged, as they must be. The rows change:

| | change |
|---|---|
| radio rows (216), norm of the change in `H` over the norm of `H` | 0.013 |
| of which on the shear's columns; on the reference wind's | 0.010; 0.008 |
| temperature-gradient and wind rows | none |
| one-sided rows (5775), norm of the change in `D` over the norm of `D` | 0.002 |
| the solve's step from the final state, largest, in prior sd: before | shear 0.000, reference wind 0.001 |
| the same now | shear 0.098, reference wind 0.012 |

The solve under the new rows moves `voyager_fit_4`'s state by at most 0.098 prior sd in a shear
coefficient and 0.012 in a reference wind coefficient. I have not turned that into kelvin and
meters per second of the delivered field; that is one product run, on your word.

## 3. The wind term's change against the wind term itself. PASS

`tests/step24_3/wind_term_algebra.py`, no forward run. The state is moved by 1, 0.1 and 0.01 of a
prior-sized random step; `a` is remade from the moved wind and integrated along each target's path.

- The rows predict the change to within 0.5 to 3.4 percent at every step size.
- What is left does not fall with the step: it is first order, the change of gravity and of the
  surface with the wind. At a point it is 1e-3 of the term (measured at 10 and 300 mbar, shear and
  reference wind separately); along a path it is a larger share because the derivative's part
  nearly cancels.
- The wind's own change with the state, as the rows write it, equals the wind file's to 1e-13 m/s.

## 4. The finite-difference check against forward runs

**The rows with the wind term's change do not reproduce the forward runs for a move of the
reference wind. Reported with its measurements; not diagnosed.**

`tests/step24_3/fit4_linearization.py`, same log, parts 3 and 4. At `voyager_fit_4`'s final state
the forward runs are remade at moved states and every radio row (layer means of `ln T`) and
one-sided row is compared with the rows' prediction, without the wind term's change and with it.

- **My first step was too large** (0.3 of a prior draw: the wind moved by up to 161 m/s in the
  reference wind and 1930 m/s through the shear). Kept in the log, part 3; not a linear test.
- **Central differences at small steps,** part 4: the reference wind part of the same draw at 0.03
  each way (16 m/s at most) and the shear part at 0.003 (19 m/s). The second order, the two ways'
  mean less the middle, is 1e-7 in `ln T`, a thousandth of the change: the test is linear.

RMS over rows, in `ln T` (radio) or in `d ln T / d ln p` (one-sided):

| moved | rows | change by the runs | left without the term | left with it |
|---|---|---|---|---|
| reference wind | radio, all 216 | 1.50e-4 | 1.50e-4 | **2.63e-4** |
| | radio, target 1; 2; 3 | 0.59e-4; 1.94e-4; 1.66e-4 | the same | 2.46e-4; 2.64e-4; 2.79e-4 |
| | one-sided, targets | 1.30e-4 | 1.30e-4 | 1.30e-4 |
| | one-sided, every latitude | 1.04e-4 | 1.04e-4 | 1.04e-4 |
| shear | radio, all 216 | 2.68e-4 | 2.88e-5 | 2.31e-5 |
| | radio, target 1; 2; 3 | 2.85e-4; 2.47e-4; 2.69e-4 | 2.00e-5; 1.87e-5; 4.27e-5 | 2.11e-5; 2.55e-5; 2.25e-5 |
| | one-sided, targets | 5.61e-4 | 4.95e-5 | 4.58e-5 |
| | one-sided, every latitude | 5.03e-4 | 4.32e-5 | 4.14e-5 |

What the numbers say:
- **Reference wind.** The runs do respond: 1.5e-4 in `ln T`, about 0.015 K, for a move of 16 m/s
  at most. Without the term the rows predict nothing, as before. With the term they predict a
  change larger than the runs' and poorly aligned with it: what is left grows from 1.50e-4 to
  2.63e-4. Target by target, the part the old rows leave, regressed on the term's part, has slopes
  of 0.11, 0.42 and -1.20 where 1 is wanted, with correlations 0.18, 0.31 and -0.46.
- **Shear.** The old rows already carry 89 percent of the runs' change. The term takes what is
  left from 2.88e-5 to 2.31e-5 over all rows, better at target 3 (slope 1.28, correlation 0.56)
  and slightly worse at targets 1 and 2.
- **One-sided rows:** the term changes almost nothing either way.
- The term is what §3 checks it to be, the change of `a` as `wind_term` computes it. So either the
  forward run's delivered temperature does not change with the wind through `a` alone, or the rows
  and the runs differ in where they are taken. Candidates I have not examined: the weight's own
  change with the wind, which §1 leaves out and is of the same order for a reference wind move;
  the rows being written on the isobars' labels while the profile is delivered at its own
  pressures; the runs reading the wind by the spline while `a` reads it linearly.

**Sizes, for materiality.** A reference wind move of 16 m/s changes a layer mean by 0.015 K rms,
so the whole effect, term or no term, is small against the 0.3 K floor. That is also why acceptance
1's solve moves little.

**Stopped here.** By the standing rule I have not diagnosed it. As built, the term is in the rows
by default; `wind_term_change=False` gives `voyager_fit_4`'s rows exactly.

## 5. The finding: the fit anchors itself on the reference's own reduction

Not foreseen by §6. **The fit's plumbing takes the reference's own reduction to be the model's
world.** For Lindal it is. For Rev 123E it is the paper's: He/H2 0.11, Schinder's gravity, kind T
as traced. Four places, read in the code, none run:

1. **`read_control` and `copy_run` read and copy `forward/<base>/inputs/<base>_composition.nc`.**
   `cassini_base` has none; it names the shared `data_static/composition/model_composition.nc`
   (§11b). The fit stops there. This one is small.
2. **`reference.derive` builds the fit's tabulated anchors and the product's reference from the
   reference's reduction manifest** (`rev123e_reduction.toml`): its kind T, its kind C, its gravity,
   rotation and wind. `copy_run` then replaces the run's `composition` line with the derived
   anchor's composition. Every run of the fit would be under the paper's composition, against §6
   item 2.
3. **The radio rows compare the delivered `ln T`,** under whatever composition the runs have, with
   each profile's kind T as registered, which is the paper's and 3.5 percent warmer than the same
   refractivity under the model's composition (Step 2).
4. **The derived anchors' kind T needs the two boundary attributes** that
   `source_boundary_temperature` reads (§11f); `derive` does not carry them.

**What I would build, for your ruling.** One general tool that writes, for a profile, "the profile
under the model's assumptions" as a set of ordinary files: kind T from the profile's `_model` run
(its delivered pressure and temperature, the source's sigma carried at the same level, the boundary
attributes), the model's kind C on those levels, a reduction manifest naming the model's gravity,
rotation and wind, and kind N by the shared reduction. The fit's control file then names those as
each profile's `thermo` and the reference's `manifest`, and nothing in the fit changes except item
1. No new key. The registered Schinder files are not touched. The alternative is to teach the fit
the difference between a source's reduction and the model's, which is more code inside the fit.

## 6. The Cassini rows as the fit would read them

`tests/step24_3/cassini_rows.py`, log `reports/step24_3/cassini_rows.log`. Reading only, on
`cassini_base`'s wind grid, at `sample_deg = 4` and `gap_deg = 2` as IRIS has them.

| dataset and level | points; latitudes | rows | width in `ln p` (points) | gradient error per rad, stated; scatter (median) |
|---|---|---|---|---|
| Fletcher 110 mbar | 119; 36 | 33 | 1.31 (15) | 0.117; 0.054 |
| Fletcher 330 mbar | 119; 36 | 33 | 1.30 (15) | 0.103; 0.040 |
| Sinclair 145.1 mbar | 20; 13 | 13 | 1.35 (15) | 0.034; 0.044 |
| Sinclair 2.1 mbar | 20; 13 | 13 | 2.29 (25) | 0.020; 0.029 |
| Sylvestre 10 hPa | 18; 18 | 19 | 1.5 (15) | 0.109; 0.081 |
| Sylvestre 1 hPa | 18; 18 | 19 | 1.5 (15) | 0.046; 0.072 |

- **Fletcher's stated errors give a gradient error twice the scatter's.** His 1.0 K is carried as
  independent from point to point; the months' retrievals at one latitude scatter less than that.
  By §11a item E the stated errors stand. Reported, not changed.
- **Sylvestre has 19 rows from 18 points:** the 4 deg sampling is finer than the data in places.
- For ruling: `sample_deg` and `gap_deg` per dataset. I would keep 4 and 2 for Fletcher (his bins
  are 4 deg), and take them for the other two unless you name others; Sinclair's latitudes are 10
  deg apart, so with a 2 deg gap his rows sit only at his own latitudes.

## 7. Timings

- One linearization of `voyager_fit_4` at 2 points per layer: 1002 s before, 1006 s now without the
  wind term's change, **1706 s with it.** The added 700 s is `wind_term_parts` at every isobar of
  the targets' runs and of the section: about 8 s a level, most of it the wind's geoid, remade at
  each level. The solve is 3 s.
- At that rate the Cassini fits (synthetic, the fit, a second start, two reference swaps, the
  within-window check) come to about 24 hours of machine time in place of the 14 I estimated. The
  geoid at one level does not depend on the level's rows; I have not touched it.
- The algebra check: 2 minutes. The Cassini rows: 10 s.

## 8. For ruling

1. §5: how the fit is anchored under the model's assumptions.
2. §4: what the finite-difference check shows.
3. §2: whether the change to `voyager_fit_4`'s solve (0.098 prior sd at most) is to be sized on the
   delivered field.
4. §6: `sample_deg` and `gap_deg` for Sinclair and Sylvestre.
5. §1: the two wind-file attributes named for IRIS.
6. §7: whether to cut the 700 s before the fits are run.

## 9. Files

New: `src/casspian/tools/estimation/local_fit.py`; `tests/step24_3/fit4_linearization.py`,
`wind_term_algebra.py`, `cassini_rows.py`; this note.
Changed: `src/casspian/tools/estimation/gradient.py`, `driver.py`, `radio.py`, `stability.py`,
`state.py`, `wind.py`; `src/casspian/tools/iris/iris_temperatures.py`, `iris_wind.py`;
`occul_data/lindal/iris_properties.toml`.
Not tracked: `reports/step24_3/` (logs, the kept arrays, and `code_before/`, a worktree of
`8ebe7f1` for the comparison).
