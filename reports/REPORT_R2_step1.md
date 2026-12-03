# REPORT_R2_step1: the tools named for what they are, the moves

SPEC_R2 v0.4 §3, Step 1, under REVIEW_R2_step0. 3 December 2026. Nothing is committed; the tree is `041bcff` plus
this step.

## 1. The result

**6 of 6 acceptance checks pass** (`reports/stepR2_1/acceptance.log`, by `tests/stepR2_1/accept_stepR2_1.py`).

| | Acceptance (SPEC_R2 §3) | Measured | Bound | |
|---|---|---|---|---|
| 1 | the full regression | 38 of 38 suites at their reference counts, 10299 s; registered kind N, closure and transfer files restored equal after each of the 6 chunks (18 of 18 statements) | every suite at its count | pass |
| 2 | `voyager_fit_4` unchanged | one linearization at its final state (2 points per layer) and its solve, under the code before and after: 20 of 20 arrays equal in every value | every array equal in every value | pass |
| 3 | Lindal unchanged | 10 registered files by md5: 0 changed; `occul_data/` clean in git; his single-anchor run made again, 66 levels, T and p equal in every value | no change; equal | pass |
| 4 | every command starts | 20 of 20 commands of `pyproject.toml` start with `--help` after the reinstall | all | pass |
| 5 | the reading | a run made by `casspian-new-run` carries `[wind] vertical_reading = "spline"`; a run without the key equals the registered linear run in every value | spline written; linear answer unchanged | pass |
| 6 | `tools/wind/` gone | directory absent, no old path tracked; 183 files searched, 0 name an old path; every `.py` file compiles; 46 of 46 modules under `casspian.tools` import | none | pass |

Nothing surprising happened and no bound was missed. Four things below are worth the reviewer's eye before
acceptance (§3).

## 2. What was done

**The moves** (by `git mv`, history kept; 15 renames, 2 deletions):

| From | To |
|---|---|
| `tools/wind/build_wind.py`, `curve.py` | `tools/voyager_clouds/` |
| `tools/wind/shear.py` | `tools/shear/shear.py` |
| `tools/wind/estimation/` (10 modules) | `tools/estimation/` |
| `tools/lindal/iris_temperatures.py` | `tools/iris/iris_temperatures.py` |
| `tools/lindal/lindal_wind.py` | `tools/iris/iris_wind.py` |
| `tools/wind/fit.py` | deleted (ruling 4) |
| `tools/wind/__init__.py` | deleted with the package |

The tool directories are now `composition, estimation, gravity, iris, kliore, lindal, plots, run, section, shear,
voyager_clouds`.

**The two functions that left `lindal_wind.py`** (rulings 2 and 3), each moved verbatim:
`balance_weight` to the new `tools/estimation/balance.py`; `mean_molar_mass` to `lib/composition.py`.

**`casspian-new-run` writes the spline** (v0.4: always, whatever the source names). `tools/run/new_run.py` has
`READING = "spline"` and a helper `with_wind_reading(text, reading)`, which replaces the key's line where the
namelist has it, adds it to a `[wind]` table that lacks it, or writes the table before `[target]`. The fit's
`copy_run` and `tests/step22_1/build_product.make_run` use the same helper, so each sets the key in an existing
table as well as inserting one (ruling 1). The forward model's default is untouched: linear.

**Commands.** The four entries of `pyproject.toml` whose module moved point at the new paths; the names are the
same: `casspian-wind-from-curve`, `casspian-wind-shear`, `casspian-wind-fit`, `casspian-level-reference`.

**Tests.** 59 tracked test files and `data_static/winds/make_sanchezlavega2000_table2.py` are at the new paths.
`tests/step05_3` check 6 now expects the name and the reading to differ (count stays 6; the new run with the
spline still equals the registered transfer product in check 5's values). New: `tests/stepR2_1/`
(`fit4_unchanged.py`, `runs_stepR2_1.py`, `accept_stepR2_1.py`).

**Documents.** `docs/RUNBOOK.md` v0.5 says `casspian-new-run` writes the spline.

## 3. For the reviewer's eye

1. **The key goes into the namelist only.** `casspian-new-run` copies two files. The spline is written into
   `<name>.toml`, which the forward model reads. `<name>_build.toml` has a `[wind]` section of its own, for the
   wind tool, and is not given the key.
2. **Older tests that use `casspian-new-run` now set linear explicitly.** Six scripts made their runs through
   `new_run` when the reading was linear by absence: `step19_1/accept_step19_1.py`, `step20_1/build_matrix.py`,
   `step21_1/accept_step21_1.py`, `step22_2/build_step22_2.py`, `step22_2c/build_step22_2c.py`,
   `step23_1/build_step23_1.py`. Each now writes `"linear"` after the call, with a comment, so that it rebuilds
   what was accepted. None of the six is in the driver's 38, so none was run in this step; all compile and import
   nothing old.
3. **Two of the three user documents are git-ignored.** `docs/CONTROL_FILES.md` (v0.2, a row for
   `[wind] vertical_reading`) and `docs/USER_GUIDE.md` (v0.2, the new path of `build_wind.py`) are changed on disk
   and cannot be in the commit. Only `docs/RUNBOOK.md` is tracked.
4. **Three saved pickles no longer load.** `reports/step21_1/resume.pkl`, `reports/step22_0/linearization.pkl`
   and `reports/step22_1/final.pkl` hold objects of classes recorded at `casspian.tools.wind...` and fail with
   `ModuleNotFoundError`. All three are under the ignored `reports/step*/`, none is registered and nothing in the
   driver reads them; `reports/step22_2/first_pass.pkl`, `reports/step22_2/fit.pkl` and `reports/step23_1/fit.pkl`
   load. With no forwarding modules allowed this is the expected cost; the three can be rebuilt by their steps'
   scripts if ever wanted.

Recorded, as ruled (ruling 5): the fit keeps two imports from `tools/lindal/`, `radio_profiles.read_csv` and
`build_profile_raw.hydrostatic_height`.

One correction to my own acceptance script, not a tuning of a bound: check 6 first failed because it found two
files naming an old path, and both were its own, on purpose (the script's search pattern, and
`tests/stepR2_1/fit4_unchanged.py`, which imports the driver from the old path when it runs under the code before
the moves). Those two are now left out of the search by name, and the log says so. Step 0 counted 60 test files
naming an old path; 59 tracked test files changed. The difference is not chased here; the search over all 183
files finds none left.

## 4. The regression

The driver's 38 suites, in six chunks, one at a time. Logs: `reports/regression/regression_R2_chunk{A,B,C1,C2,D,E}.txt`.

| Chunk | Suites | At reference count | Time (s) |
|---|---|---|---|
| A | step1 to step9, step02_1 to step02_6 (16) | 16 of 16 | 1049 |
| B | step03_1 to step04_2 (7) | 7 of 7 | 1030 |
| C1 | step04_3, step04_4, step04_5 (3) | 3 of 3 | 3736 |
| C2 | step05_1 to step05_4, step08_1 (5) | 5 of 5 | 1584 |
| D | step09_1, step10_1, step11_1 (3) | 3 of 3 | 1436 |
| E | step11_2, step12_1, step13_1, step13_2 (4) | 4 of 4 | 1464 |
| all | 38 | 38 of 38 | 10299 |

The time was 9775 s when the regression was last run whole. The registered kind N file has sha256 `b79c60cb...`
before and after every chunk.

## 5. The two readings, measured

`forward/stepR2_1_new` is `lindal_voyager_fit_2` made again by `casspian-new-run`, so with the spline. Its
delivered temperature differs from the registered linear run's by 0.376 K at most, at 0.2 mbar. This is no bound;
it shows that the key is read. `forward/stepR2_1_lindal_check`, the same run with its control files copied
without `casspian-new-run` and naming no reading, equals the registered run in every value.

## 6. What a commit would hold

For the review to list. Not committed: `reports/stepR2_1/`, `reports/regression/`, `forward/stepR2_1_*`, the two
ignored documents.

- the moves and deletions under `src/casspian/tools/`, with the new `__init__.py` of `voyager_clouds`, `shear`,
  `iris`, and `tools/estimation/balance.py`
- `src/casspian/lib/composition.py`, `tools/run/new_run.py`, `tools/run/run_inputs.py`,
  `tools/lindal/build_profile_raw.py`, `tools/lindal/egress_profile.py`
- `pyproject.toml`
- the 59 changed files under `tests/` and the new `tests/stepR2_1/`
- `data_static/winds/make_sanchezlavega2000_table2.py`
- `docs/RUNBOOK.md`
- this report; the reviewer's files as the review names them (SPEC_R2 v0.4, the two reviews, STATE)

SPEC_00's layout section is the reviewing agent's to bring to the new paths.
