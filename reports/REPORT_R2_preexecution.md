# REPORT_R2_preexecution: the tools named for what they are, the map

SPEC_R2 v0.2 §3, Step 0. 3 December 2026. No code changed. Everything below is read from the tree as it stands
with SPEC_23 Step 1's code in it.

## 1. What needs a ruling, first

1. **`casspian-new-run` writing the spline touches more than `new_run.py`.** Four things follow from §2 and none is
   a pure move.
   - `tests/step05_3` check 6, which is in the regression, asserts that the new run's two files differ from the
     source's only in the name. It will fail by design. Its expectation has to change (the count stays 6).
   - The fit's `copy_run` (`estimation/driver.py`) refuses a base run that has a `[wind]` table of its own when it
     sets the reading. A base made by the new `casspian-new-run` will have one. `copy_run` must set the key in an
     existing table and not only insert one. The same holds for `tests/step22_1/build_product.make_run`.
   - Acceptance 3, Lindal's single-anchor run made again equal: `tests/step23_1/build_step23_1.lindal_check` makes
     it with `new_run`, so it would be made with the spline and would not be equal. For that check I would take
     the key out again after the copy, or copy without `new_run`.
   - A source run that already names a reading: I propose `casspian-new-run` sets it to the spline all the same,
     as §2 says "every control file it makes". Say if a named reading should be kept.
2. **The balance weight's home.** `lib` is closed to it as it stands: SPEC_00's array rule says numerical functions
   in `lib` never take an xarray object, and `balance_weight` takes the wind, composition, gravity and rotation as
   read. I propose `tools/estimation/balance.py`. Its only user in `src/` is the fit; the IRIS wind solves the same
   balance in its own lines and does not call it.
3. **`mean_molar_mass`** (in `lindal_wind.py`) is general too, and three Lindal modules import it. I propose
   `lib/composition.py`, whose stated purpose is "kind C read as a field" and which already takes the composition
   as read. If `lib` is to stay untouched, it goes beside the balance weight.
4. **`tools/wind/fit.py` is imported by nothing**, in `src/` or `tests/`. It is SPEC_01's point-based latitude fit,
   out of use since the wind tool took curves and tables. §1 moves it to `voyager_clouds/`. Move it as written, or
   delete it: your call. I would move it and say so in its first line.
5. **The fit still imports two of Lindal's ingest modules** after the moves, which §1 does not list:
   `estimation/radio.py` takes `read_csv` from `lindal/radio_profiles.py`, and `estimation/reference.py` takes
   `hydrostatic_height` from `lindal/build_profile_raw.py`. I propose leaving both in this pass and recording
   them; the first Cassini specification will show what is general.
6. **Which suites are "the full regression".** `tests/run_regression.sh` lists 38 suites, the last `step13_2`. The
   suites of SPEC_14 to SPEC_23 are not in it; several are fits of hours. I propose the 38, plus acceptance 2 for
   the fit, plus a check that every file under `tests/` compiles and names no old path. Say if any newer suite is
   to join the driver.

## 2. The map (item 1)

| Now | To | Imported by |
|---|---|---|
| `tools/wind/build_wind.py` | `tools/voyager_clouds/build_wind.py` | `tools/run/run_inputs.py`; tests `step04_0` (2 files), `step7`, 4 more |
| `tools/wind/curve.py` | `tools/voyager_clouds/curve.py` | `build_wind.py`; `data_static/winds/make_sanchezlavega2000_table2.py`; tests |
| `tools/wind/fit.py` | `tools/voyager_clouds/fit.py` | nothing (§1 item 4) |
| `tools/wind/shear.py` | `tools/shear/shear.py` | `tools/run/run_inputs.py`; 7 test files |
| `tools/wind/estimation/` (10 modules) | `tools/estimation/` | each other; about 45 test files |
| `tools/lindal/iris_temperatures.py` | `tools/iris/iris_temperatures.py` | `lindal_wind.py`; `estimation/gradient.py` (`fit`); 10 test files |
| `tools/lindal/lindal_wind.py`, all but two functions | `tools/iris/iris_wind.py` | `shear.py` (the `lindal_iris` case, imported inside the function); 10 test files |
| `lindal_wind.balance_weight` | `tools/estimation/balance.py` | `estimation/driver.py`; 5 test files |
| `lindal_wind.mean_molar_mass` | `lib/composition.py` | `lindal_wind.construct` and `balance_weight`; `lindal/build_profile_raw.py`; `lindal/egress_profile.py`; 3 test files |
| `tools/wind/`, `tools/lindal/lindal_wind.py` | removed | |

**How `lindal_wind.py` divides.** 406 lines.
- **The IRIS wind**, nearly all of it: `construct`, `Construction`, `_dataset`, `pressure_grid`, `reversed_factor`,
  `integrated_shear`, `shape_in_latitude`, `derivative_of_value` and the constants (`REFERENCE_PRESSURE_Pa`, the
  levels, the scale heights, `EQUATORIAL_BAND_DEG`, `TOLERANCE_MS`). `derivative_of_value` is also used by the
  fit's gradient rows; it differentiates an IRIS fit's values, so it stays with the IRIS code.
- **General:** `balance_weight` and `mean_molar_mass`.
- **Truly Lindal's: no code.** What is his is the data: the temperatures are digitized from his Fig. 10, and the
  file stays under `occul_data/lindal/`. The module's name and the shear case's name `lindal_iris` are the only
  other traces. The case name is a control file value in committed build files, so it does not change.

Nothing else in `tools/lindal/` moves. `tools/lindal/` keeps its imports from `build_raw.py` and `ammonia.py` as
they are, and `kliore/build_raw.py` and `composition/build_composition.py` keep theirs.

## 3. The names (item 2)

- **`estimation`, `shear`, `iris`: confirmed.**
- **`voyager_clouds`: confirmed, with one remark.** The two formats `curve.py` reads are both Voyager reductions.
  `build_wind.py` itself knows no source: it is the command `casspian-wind-from-curve`. If a Cassini cloud table is
  one day made into a wind by the same command, the directory's name will be wrong. Under SPEC_23 v0.5 a Cassini
  table enters the fit as a plain table and needs no tool, so the name is right for what is planned.
- **`iris_wind.py`** for the module, in place of `lindal_wind.py`: my proposal. The registered file
  `lindal_wind.nc` is data and keeps its name.

## 4. Outside `src/` (item 3)

To change in Step 1:
- **`pyproject.toml`:** four entries, `casspian-wind-from-curve`, `casspian-wind-shear`, `casspian-wind-fit`,
  `casspian-level-reference`. The other sixteen are untouched. A reinstall (`pip install -e . --no-deps`) is
  needed afterward; the runbook already says so.
- **`tests/`:** 60 files import or name an old path, in 28 suite directories. Thirteen of those directories are in
  the regression driver (`step7`, `step04_0`, `step04_2`, `step05_1`, `step05_2`, `step08_1`, `step09_1`,
  `step10_1`, `step11_1`, `step11_2`, `step12_1`, `step13_1`, `step13_2`). One is a message string, not an
  import (`step04_2` line 416).
- **`data_static/winds/make_sanchezlavega2000_table2.py`:** one import.
- **`docs/USER_GUIDE.md`:** the command table's row for `casspian-wind-from-curve` (line 73) names
  `tools/wind/build_wind.py`. The rows that use `tools/lindal/build_raw.py` as the worked example stay true.
- **`docs/RUNBOOK.md`:** no old path. It needs the sentence that `casspian-new-run` writes the spline (line 172).
- **`docs/CONTROL_FILES.md`:** no old path. I would add `[wind] vertical_reading` where the namelist's tables are
  listed; it is not there now.
- **`docs/specs/SPEC_00` §3.2:** names `tools/wind/` as a generic tool. The reviewing agent's, after Step 1.

Not to change: the closed specifications, the reports and reviews, the handoffs, briefs and status notes, and the
regression logs under `reports/regression/`. They record what was true when written. `src/casspian.egg-info/` is
untracked and is remade by the reinstall.

## 5. Recorded module paths (item 4)

**No committed file records a path that moves, and no later read depends on one.**
- Tracked files that carry a module path at all: the three Voyager build files, their composition and
  refractivity files and two CSVs, and three closure build files. Every one names `tools/lindal/ammonia.py` or
  `tools/lindal/radio_profiles.py`, in a comment or an attribute. Neither module moves.
- Wind and level files record the command (`created_by = "casspian-wind-fit 0.1.0"`, the history lines), not a
  module. The commands keep their names.
- Untracked, for the record: three kept pickles hold objects of the fit's classes by module path
  (`reports/step21_1/resume.pkl`, `step22_0/linearization.pkl`, `step22_1/final.pkl`) and will not load after
  the move. No regression suite reads them. The two the current acceptance scripts read
  (`reports/step22_2/fit.pkl`, `reports/step23_1/fit.pkl`) hold arrays only and are unaffected.

## 6. The regression (item 5)

- **The driver's 38 suites, 9775 s (2 h 43 min) when last run whole** (SPEC_R1, 22 October).
- **Six chunks, as then**, each restoring the registered kind N and the closure and transfer files:

  | chunk | suites | time (s) |
  |---|---|---|
  | A | `step1` to `step9`, `step02_1` to `step02_6` (16) | 1185 |
  | B | `step03_1` to `step04_2` (7) | 1125 |
  | C1 | `step04_3`, `step04_4`, `step04_5` | 3402 |
  | C2 | `step05_1` to `step05_4`, `step08_1` | 1429 |
  | D | `step09_1`, `step10_1`, `step11_1` | 1363 |
  | E | `step11_2`, `step12_1`, `step13_1`, `step13_2` | 1271 |

  Each chunk's `regression.txt` is kept as `reports/regression/regression_R2_chunk<X>.txt`. Chunks run one at a
  time: they share the registered files.
- **Acceptance 2:** one linearization of `voyager_fit_4` at its final state and its solve, under the code before
  (a worktree of the commit before the moves) and after, about 20 minutes each at 2 points per layer.
- **Acceptance 4:** `--help` on the twenty commands after the reinstall.
- About 3.5 hours in all.

## 7. What blocks (item 6)

Nothing blocks the moves. §1 item 1 has to be ruled before `casspian-new-run` is changed, since it changes one
regression expectation and one function of the fit. SPEC_23 Step 1's acceptance commit goes in first, so that the
moves start from a clean tree.
