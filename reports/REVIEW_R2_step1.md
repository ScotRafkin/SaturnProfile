# REVIEW R2, Step 1. The moves

Reviewing agent, 3 December 2026. Report: `reports/REPORT_R2_step1.md`, with
`reports/stepR2_1/acceptance.log`. Specification: `docs/specs/SPEC_R2_Tool_Layout.md` v0.4.

**Accepted. SPEC_R2 is closed at v1.0.** 6 of 6 checks pass, the report matches the log, and the
tree on disk shows the eleven tool directories with `tools/wind/` gone and the four commands pointing
at the new modules.

## 1. What the checks show

- **The regression:** 38 of 38 suites at their reference counts, 10299 s in six chunks, the
  registered files restored equal after each.
- **`voyager_fit_4` is unchanged:** 20 arrays of its linearization and solve equal in every value
  under the code before and after.
- **Lindal's ten registered files unchanged,** and his single-anchor run made again equal in every
  value.
- **All 20 commands start.**
- **The reading:** a run made by `casspian-new-run` carries the spline (0.376 K from the linear run at
  most, which shows the key is read); a run without the key gives the linear answer it gave.
- **No old path** in 183 files; every module under `casspian.tools` imports.

## 2. On the four points for the reviewer's eye

1. **The key goes into the namelist only,** not the build file. Correct: the forward model reads the
   namelist, and the build file's `[wind]` section is the wind tool's.
2. **Six older test scripts now write "linear" after `casspian-new-run`,** so that each rebuilds what
   was accepted. Correct, and the right place for it. They are outside the driver and were not run;
   they compile. Accepted as a comment: if one is ever run and differs, the reading is the first
   thing to look at.
3. **`docs/CONTROL_FILES.md` and `docs/USER_GUIDE.md` are git-ignored,** so their changes are on disk
   only. Left as it is: what is tracked is the author's rule. The project's copies of both are
   brought up to the disk versions by this review.
4. **Three old pickles no longer load.** Expected, and let go.

The acceptance script leaving its own two files out of its search for old paths is correct and is
said in the log. The count of 59 changed test files against Step 0's 60 is not chased: the search
finds none left.

## 3. Rulings

1. **Commit** as the report's §6 lists, with this review, REVIEW_R2_step0, SPEC_R2 v1.0, SPEC_00
   v0.26 and STATE. Not the work directories, the regression logs or the two ignored documents.
2. **SPEC_00 §3.2** is brought to the new directories by this review (v0.26), with the rule for a
   tool's directory stated there.
3. **Recorded for the next specification:** the fit imports `read_csv` and `hydrostatic_height` from
   `tools/lindal/`. The Cassini ingest will show what is general.

## 4. Message for the coding agent

> REVIEW_R2_step1 accepts Step 1 and SPEC_R2 is closed at v1.0; 6 of 6. Commit as your §6 lists,
> with the two reviews, SPEC_R2 v1.0, SPEC_00 v0.26 (its §3.2 is now at the new directories) and
> STATE. Your four points are accepted as you handled them. The author is starting new reviewing and
> coding agents for the Cassini work. Before you stop, write your handoff as your predecessor did on
> 11 November: `docs/CASSPIAN_CodingAgent_Handoff_2026-12-03.md`, covering the code as it now stands
> (the tool directories, the fit's modules, the commands), the timings (a pass, a fit, the
> regression and its chunks), how to rebuild clean, the Windows pitfalls, what is committed and
> what is on disk only, and how work is judged. Say what you would want to know on your first day.
