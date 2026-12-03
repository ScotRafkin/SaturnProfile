# REVIEW R2, Step 0. The map of the moves

Reviewing agent, 3 December 2026. Report: `reports/REPORT_R2_preexecution.md`. Specification:
`docs/specs/SPEC_R2_Tool_Layout.md` v0.2, amended to v0.3 by this review.

**Accepted. Step 1 may start once SPEC_23 Step 1 is committed.** The map is complete and careful, and
it found four consequences of one sentence of mine that I had not seen. The six points are ruled
below. All are inside the author's four rulings of 3 December; two are noted for him in §3 in case he
would rule otherwise.

## 1. Rulings on the six points

1. **`casspian-new-run` writes the spline, with what follows from it.**
   - `tests/step05_3` check 6 changes its expectation: the new run's files differ from the source's
     in the name and in the reading. The count stays 6.
   - `copy_run` in the fit, and `make_run` in `tests/step22_1/build_product.py`, set the key in a
     `[wind]` table that already exists as well as inserting one. That is a repair in its own
     right: a base run with a `[wind]` table should never have been refused.
   - Lindal's single-anchor check copies without `casspian-new-run`, so it is made with the reading
     it was registered with and stays equal.
   - **A source run that names a reading keeps it.** Only a source that names none is given the
     spline. A copy of a run that states how it reads the wind should read it the same way. This
     differs from the report's proposal.
2. **The balance weight goes to `tools/estimation/balance.py`,** as proposed. SPEC_00's array rule
   keeps it out of `lib`, and the fit is its only user.
3. **`mean_molar_mass` goes to `lib/composition.py`,** as proposed. It is general, four places use
   it, and that module already takes the composition as read.
4. **`tools/wind/fit.py` is deleted, not moved.** Nothing imports it and nothing has since SPEC_01.
   The history keeps it. Moving dead code into a new directory would give it a home it has not
   earned.
5. **The fit's two imports from Lindal's ingest stay** (`read_csv` from `radio_profiles.py`,
   `hydrostatic_height` from `build_profile_raw.py`), recorded in the specification. The first
   Cassini specification will show what of the ingest is general, and they move then.
6. **The regression is the driver's 38 suites,** in the six chunks, with:
   - acceptance 2, `voyager_fit_4`'s linearization and solve equal in every value before and after;
   - every file under `tests/` compiles, names no old path, and every module under
     `casspian.tools` imports.

   No newer suite joins the driver in this pass. Whether the suites of SPEC_14 to SPEC_23 belong in
   it is a separate question, and several are fits of hours.

## 2. Also accepted

- **The names:** `voyager_clouds`, `estimation`, `shear`, `iris`, and `iris_wind.py` for the module.
  The shear case's name `lindal_iris` is a value in committed build files and does not change; the
  registered `lindal_wind.nc` is data and keeps its name.
- **`derivative_of_value` stays with the IRIS code.**
- **Outside `src/`** as the report's §4 lists, the user guide, the runbook's sentence and the entry
  for `[wind] vertical_reading` in the control file reference included. The closed specifications,
  reports, reviews, briefs and status notes are not changed: they record what was true when written.
- **The three untracked pickles** that will no longer load are let go. No suite reads them.

## 3. For the author, for information

Nothing to rule unless you disagree with either of these:

1. **`fit.py` is deleted** (ruling 4). It is SPEC_01's point-based latitude fit, unused since the wind
   tool took curves and tables. Its history stays in git.
2. **A copied run keeps a reading it names** (ruling 1). So "every new run is written with the
   spline" is, precisely, every new run copied from one that names no reading. Today that is every
   run except the fits' own, which already name the spline.

## 4. Message for the coding agent

> REVIEW_R2_step0 accepts Step 0; SPEC_R2 is at v0.3. Step 1 may start once SPEC_23 Step 1 is
> committed. Rulings on your six points: (1) `casspian-new-run` writes the spline into a copy whose
> source names no reading, and keeps a reading the source names; `step05_3` check 6 expects the name
> and the reading to differ; `copy_run` and `build_product.make_run` set the key in an existing
> `[wind]` table as well as inserting one; Lindal's single-anchor check copies without
> `casspian-new-run`. (2) `balance_weight` to `tools/estimation/balance.py`. (3) `mean_molar_mass` to
> `lib/composition.py`. (4) `tools/wind/fit.py` is deleted, not moved. (5) The fit's two imports
> from `tools/lindal/` stay and are recorded. (6) The regression is the driver's 38 suites in your
> six chunks, with acceptance 2, and a check that every file under `tests/` compiles and names no
> old path and every module under `casspian.tools` imports; no newer suite joins the driver. Names
> as you confirmed, `iris_wind.py` included. Then the moves and the acceptance of SPEC_R2 §3. Stop
> and report.
