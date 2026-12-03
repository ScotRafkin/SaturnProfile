# SPEC R2. Housekeeping: the tools named for what they are

Version 1.0, 3 December 2026. Author of record: S. Rafkin. **Status: closed, 3 December 2026. Step 0 and
Step 1 accepted (REVIEW_R2_step0, REVIEW_R2_step1); 6 of 6 checks.**
Depends on SPEC_23 (closed at v1.0). Precedes the first Cassini specification.

## 0. Purpose

`src/casspian/tools/wind/` holds three different things under one generic name: one source's ingest,
a tool for hand-built shear, and the fit. The IRIS code sits under `tools/lindal/`, though IRIS is not
Lindal's data. Many more sources are coming, and the layout should say what each directory is.

**The rule (author, 2 and 3 December 2026).**
- **Ingest is named for its data product.** Each source needs its own code to read and process it, so
  each has its own directory, as `lindal` and `kliore` have.
- **A general tool is named for what it does,** as `section`, `run` and `plots` are. It works on any
  data and belongs to no source.
- A dataset that enters the fit as a plain table with a property file needs no tool directory at
  all (SPEC_23 v0.5).

**No computed value changes.** This is a move of code, not a change to it. The registered products
and the committed fits are not rebuilt, and no data file moves. Protocol as SPEC_04 §0.

## 1. The moves

Proposed names. Step 0 confirms them against the code or proposes better.

| Now | To | What it is |
|---|---|---|
| `tools/wind/build_wind.py`, `curve.py` | `tools/voyager_clouds/` | ingest of the Voyager cloud-tracking reductions (Ingersoll and Pollard, Smith et al., Sanchez-Lavega et al.) into a wind a run can read |
| `tools/wind/fit.py` | deleted | SPEC_01's point-based latitude fit, imported by nothing. The history keeps it |
| `tools/wind/estimation/` | `tools/estimation/` | the fit. It estimates the wind and the level offset from every observation, so it is not a wind tool |
| `tools/wind/shear.py` | `tools/shear/shear.py` | a shear shape applied by hand to any wind file |
| `tools/lindal/iris_temperatures.py` | `tools/iris/iris_temperatures.py` | ingest of the Voyager IRIS temperatures |
| `tools/lindal/lindal_wind.py`, all but two functions | `tools/iris/iris_wind.py` | the wind built from the IRIS gradients |
| `lindal_wind.balance_weight` | `tools/estimation/balance.py` | general physics; the fit is its only user, and SPEC_00's array rule keeps it out of `lib` |
| `lindal_wind.mean_molar_mass` | `lib/composition.py` | general; that module already takes the composition as read |
| `tools/wind/`, `tools/lindal/lindal_wind.py` | removed | |

**Recorded, not moved now.** The fit still imports `read_csv` from `tools/lindal/radio_profiles.py`
and `hydrostatic_height` from `tools/lindal/build_profile_raw.py`. The first Cassini specification
will show what of the ingest is general, and they move then. The shear case's name `lindal_iris` is a
value in committed build files and stays.

**What does not move.**
- **The commands keep their names** (`casspian-wind-from-curve`, `casspian-wind-shear`,
  `casspian-wind-fit`, `casspian-level-reference` and the rest). They are what a user types and what
  the runbook and the tests call. Only the module each points to changes.
- **No data file or directory moves.** The IRIS files stay under `occul_data/lindal/` and the cloud
  tables under `data_static/winds/`. The committed fits' control files name those paths, and a
  wind file records the hash of its control file, so moving data would break the chain by which a
  wind's origin is found. If the data's layout is to follow the same rule, that is a separate pass.
- **No forwarding modules** are left at the old paths. The old imports are changed, not kept
  working.

## 2. The wind's vertical reading

The status note of 2 December said the default reading would be switched to the spline at the next
regression. **Ruled instead (author, 3 December): the default does not change.**

- A run whose control file does not name a reading is read linearly, as now. Every run made before
  3 December then gives the numbers it gave, and its registered product stays its product.
- `casspian-new-run` writes `vertical_reading = "spline"` into every control file it makes,
  whatever the source says (author, 3 December), so a new run uses the spline without anyone having
  to remember and the tool carries no logic on what it finds. A run that must be linear is made by
  changing that one line afterwards.
- What follows (REVIEW_R2_step0 ruling 1): `tests/step05_3` check 6 expects the name and the
  reading to differ; the fit's `copy_run` sets the key in a `[wind]` table that already exists;
  Lindal's single-anchor check copies without `casspian-new-run`.
- Switching the default would change the numbers of every earlier run with vertical shear when it
  is next made, and the regression would then be comparing new numbers with old ones. That is a
  change of computed values, which this specification excludes, for no gain.

## 3. Steps

**Step 0, `reports/REPORT_R2_preexecution.md`. No code changes.**
1. The map: every module, function and constant under `tools/wind/` and `tools/lindal/` that moves,
   where to, and what imports it. In particular how `lindal_wind.py` divides between the IRIS wind,
   the general balance weight, and anything that is truly Lindal's.
2. The names of §1, confirmed or replaced, with the reason.
3. Everything outside `src/` that names an old path: tests, `pyproject.toml`, the runbook, the user
   guide, the control file reference, SPEC_00's layout.
4. Whether any committed file records a module path that a later read depends on.
5. The regression: which suites, the time, and how it is chunked.
6. Anything that blocks.

**Step 1, after Step 0 is ruled.** The moves; `casspian-new-run` writing the spline; the tests,
`pyproject.toml` and the three user documents brought to the new paths.

**Acceptance.**
1. **The regression:** the driver's 38 suites in six chunks, every suite at its reference count;
   every file under `tests/` compiles and names no old path; every module under `casspian.tools`
   imports.
2. **`voyager_fit_4` unchanged:** one linearization at its final state and its solve, every array
   equal in every value under the code before and after, as `tests/step23_1/fit3_unchanged.py` did
   for `voyager_fit_3`.
3. **Lindal's registered files unchanged,** and his single-anchor run made again equal.
4. **Every command starts** (`--help`) from a fresh install.
5. **A new run made by `casspian-new-run`** carries the spline reading; a run without the key gives
   the linear answer it gave.
6. `tools/wind/` is gone and nothing imports from it.

The reviewing agent then brings SPEC_00's layout section to the new paths.

## 4. Ruled by the author, 3 December

1. **The names** of §1: `voyager_clouds`, `estimation`, `shear`, `iris`, to be confirmed or bettered
   by Step 0.
2. **The commands keep their names;** only the directories change.
3. **No data moves in this pass.**
4. **The reading:** the default stays linear, and `casspian-new-run` writes the spline into every new
   run.

## 5. Revision history

- v0.1, 3 December 2026: first draft.
- v0.2, 3 December 2026: accepted with the author's four rulings.
- v0.3, 3 December 2026: Step 0 accepted (REVIEW_R2_step0). The map as the coding agent drew it;
  `fit.py` deleted; the balance weight and the molar mass placed; a named reading kept by
  `casspian-new-run`; the regression defined.
- v0.4, 3 December 2026: `casspian-new-run` always writes the spline (author), in place of keeping
  a reading the source names.
- v1.0, 3 December 2026: Step 1 accepted (REVIEW_R2_step1) and the specification closed. SPEC_00
  §3.2 brought to the new directories (v0.26).
