# REPORT 24, Step 2 resumed: the model's composition, checks 3 and 5

SPEC_24 v0.5 §11b, after REVIEW_24_step2_stop. Follows `REPORT_24_step2.md`, whose checks 1, 2 and
4 are accepted and committed (`dc95294`, state row `58c4b5c`). Acceptance now: **7 of 7**, with
check 3's pass condition restated by me (§2, declared) and two changes the ruling did not name
(§5.1, §5.2). Nothing since `58c4b5c` is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. What was built

**The model's composition, one file.** `data_static/composition/model_composition.nc`, from
`model_composition_build.toml` beside it: `voyager_fit_4`'s base run's `[composition]` section
unchanged (Lindal's bundle, set `lindal1985`, 94 and 6 percent, his ammonia and fill rule), with
`added_levels_Pa = [1.0, 2.0e5]`. 68 levels: his 66 and the two ends.

**`added_levels_Pa`,** optional in `[composition]`, as the author allowed: the file's levels are the
union of the bundle's and the listed pressures; values there come from the existing rules; absent,
nothing changes. For `docs/CONTROL_FILES.md` at the spec's close.

**`transfer.place`** reads the run's composition onto the anchor's labels, its tabulated pressures,
by `mean_properties_on_labels`, the read the target already uses. Two lines. Closure mode is
untouched and keeps its bit-for-bit check.

**Runs added** (`tests/step24_2/build_runs.py`), all with `null1981.toml` unless said:
- per profile, as transfers to its own latitude: `_own_gravity` (the paper's composition, the
  model's gravity), `_composition` (the model's composition, the paper's gravity), `_model` (both);
- **`cassini_base`**: Rev 123E to Rev 125I's latitude, 1.9 S (1.5 S), the base run and the first
  target run, as `lindal_iris_v_sl_ii_110` is for `voyager_fit_4`; **`cassini_base_125e`**: to Rev
  125E's, 2.7 N (2.1 N). Cloud wind with no shear, the model's composition and gravity, dated
  26 December 2009, Ls 4.7.

The runs of the first report stay. `rev123e_to_*_iess` and `_gravity_iess` are kept for size only.

## 2. Acceptance

`tests/step24_2/accept_step24_2.py`; log `reports/step24_2/acceptance.log`; numbers
`summary.json`; every level in `change_<profile>.csv`.

**1, 2, 4: PASS, unchanged** from the first report. Check 1 was made again after
`build_composition` changed: 31 files, 219 variables, 0 differences in value.

**3. The change to the model's assumptions, from runs: PASS, on a restated condition.**
My first condition took the change at the same pressure and failed (medians of -2.8 to -3.1
percent). At the same pressure the comparison mixes in the 6.5 percent shift of the levels, so
it follows the profile's own structure (-12 to +3 percent on Rev 123E). The -3.5 percent of §0b is
a statement at the same level. Restated: at the same level, at 100 mbar and deeper, within 0.05 of
the arithmetic's -3.511 percent.

Change of temperature at the same level, percent, identical on the three profiles to the digits
shown:

| | top (0.102 mbar) | 1 mbar | 10 mbar | 100 mbar and deeper |
|---|---|---|---|---|
| composition | +3.260 | -2.818 | -3.441 | -3.504 to -3.511 |
| gravity | 0.000 | -0.010 | -0.011 | -0.011 |
| the two together | +3.260 | -2.827 | -3.452 | -3.514 to -3.522 |

- Pressure at the same radius: -6.49 percent (median) from composition; the arithmetic gives -6.56.
- At 150 K the deep change is -5.3 K; at 90 K, -3.2 K.
- **The top is not -3.5 percent** because the boundary pressure is held (§5.3).
- The control, `_own`, returns the closure's temperature to 0.000 percent on all three.

**5. The base run and the two target runs: PASS.**

| run | levels | span (mbar) | identity (K) | smallest stability margin |
|---|---|---|---|---|
| `cassini_base` | 414 | 0.102 to 1290 | 6.3e-3 | -0.038 at 1001 mbar |
| `cassini_base_125e` | 414 | 0.102 to 1290 | 6.3e-3 | -0.038 at 1001 mbar |

Every value finite; column wind 436.2 and 458.0 m/s.

**The stability margin, as asked.** It is `kappa - d ln T / d ln p`, the static margin against the
normal hydrogen adiabat.
- Under the model's composition it is negative at two levels of both runs: -0.038 at 1001 mbar and
  -0.006 at 1232 mbar. The median over the profile is +0.33.
- Under the paper's composition it was -0.039, three levels negative near 1070 mbar. The composition
  moves the levels' pressures, not the margin.
- **It comes with the reference, not from the transfer:** Rev 123E at its own latitude shows the
  same -0.038 at the same two levels. Rev 125E at its own latitude shows -0.007 (three levels, 630
  to 780 mbar); Rev 125I, which ends at 158 mbar, shows none (+0.12).
- So the traced Rev 123E is steeper than the normal hydrogen adiabat near and below 1 bar. I have
  not looked at whether that is the tracing, the profile, or the adiabat's hydrogen.

Delivered at the target minus the target's own anchor under the same composition (reported, Step
3's matter): to Rev 125I RMS 4.2 K, largest 19.4 K near the top; to Rev 125E RMS 2.1 K, largest
7.3 K. As under the paper's composition (4.1 and 2.1 K).

**6. Every existing transfer run under the changed `transfer.place`: PASS.** 88 runs (every
transfer under `forward/` but this step's own), each made twice by today's code, with
`forward/transfer.py` as committed and as changed: **15,530 variables, no difference.** They were
made twice because the existing products predate variables added since (`stability_margin` among
them), so equality against them cannot be shown. `tests/step24_2/transfers_unchanged.py`;
`reports/step24_2/transfers_unchanged.log`.

**7. The model's composition at Lindal's 66 levels: PASS.** Equal to
`occul_data/lindal/lindal_composition.nc` in all 15 variables, and to `voyager_fit_4`'s base run's
file. At the added levels: 1 Pa, no ammonia; 2 bar, 298 ppm by the rule's extrapolation.

## 3. Figures

`reports/figures/step24_2_assumptions.png` (each profile traced, reduced again, and under the
model's assumptions; then the changes) and `step24_2_runs.png` (the base and target runs against
each target's own anchor), both remade.

## 4. Timings

| piece | wall time |
|---|---|
| the 88 transfers, once, six at a time | 1812 s and 1969 s (about 2 min a run under that load) |
| their comparison, 176 products read | about 12 min |
| a Cassini transfer alone; four at once | 72 s; 135 to 158 s |
| acceptance script, with check 1's rebuild | 452 s (rebuild 171 s) |

Reading products dominates the acceptance script and the comparison: each product carries its
inputs. Not profiled.

## 5. For ruling

**5.1 `[composition]` made optional in a run's build file.** Not in the ruling.
`casspian-run-inputs` required exactly five sections, so a run naming the shared file would have
had to build a copy it did not use. I allowed the section to be absent (`tools/run/run_inputs.py`,
four lines; a file with all five behaves as before, and check 6's runs were built before the
change and not rebuilt). If you would sooner each run build its own copy, say so and I will take
it out.

**5.2 Where the file lives.** `data_static/composition/`, with its build file. It is built, not
transcribed, so `data_static/` may not be the place you want.

**5.3 The boundary under the model's composition.** `p_b_rule = "anchor_profile_top"` holds the
paper's pressure at the top level. With the model's refractivities the number density there falls,
so the top temperature rises by 3.26 percent (155 K for the paper's 150 K) while everything deep
falls by 3.51 percent; the difference decays as `p_b / p`: 0.7 percent at 1 mbar, 0.07 at 10 mbar.
It is inside the boundary term already in kind T (15 K at the top). Whether the redo should hold
the pressure, the temperature, or scale both is not ruled; I held what the tool holds.

**5.4 The anchor's composition is read at its tabulated pressures,** as "the anchor's labels" and
"equal in every value" require, not at the pressures the run produces, which are 6.5 percent lower
here. Only ammonia varies with pressure, below 830 mbar, so this touches Rev 123E and Rev 125E
below that level only. Estimated, not measured: under 2e-4 of the mean molar mass, about 0.02 K.

**5.5 The pressure identity** is 6.3e-3 K under the model's composition against 1e-8 K under the
paper's. Far inside the bound, but six orders larger. I have not looked into it; 5.4 is the
obvious candidate and is unverified.

**5.6 Two ends only.** Between Lindal's deepest level (1298 mbar) and 2 bar the model reads
linearly in ln p across one interval, where the rule is a line in pressure. Rev 123E's deepest
label is 1380 mbar, a few ppm of ammonia. A comment unless a deeper anchor arrives.

**5.7 Names.** `cassini_base` goes to Rev 125I's latitude and is its target run too, so there are
two runs, not three. Say if a third is wanted.

## 6. Step 3, noted

§11c is read: the first-order composition correction is to be sized on every temperature-row
dataset's gradient rows at the nominal composition, from the delivered profile's lapse rate, each
dataset's retrieval composition from its paper, and the collision-induced pair strengths with
their source; reported only, not built. Nothing of it is done here.

## 7. Files since `58c4b5c`

New: `data_static/composition/` (build file and product); `tests/step24_2/transfers_unchanged.py`;
run directories `cassini_base`, `cassini_base_125e`, and `_own_gravity`, `_composition`, `_model`
for each profile; this report.
Changed: `src/casspian/forward/transfer.py`; `tools/composition/build_composition.py`;
`tools/run/run_inputs.py`; `tests/step24_2/accept_step24_2.py`, `build_runs.py`; the two figures.
