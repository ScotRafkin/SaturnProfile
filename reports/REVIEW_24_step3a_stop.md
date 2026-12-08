# REVIEW 24, Step 3a stopped: the fit's anchor and the wind term's change

Reviewer's note on `reports/REPORT_24_step3a.md` (13,723 bytes), with `reports/step24_3/fit4_linearization.log`
and `wind_term_algebra.log`. SPEC_24 v0.10 §9 Step 3. 5 December 2026.

## 1. Verdict

**Both stops are right, and the first is an important catch.** No Cassini fit has run. Two findings
need the author:
- **§5 of the report:** the fit takes the reference's own reduction as the model's world. For
  Lindal that is true; for Rev 123E it would run every pass of the Cassini fit under Schinder's
  composition and gravity, against §6 item 2 and §11b, and compare the delivered field with radio
  profiles 3.5 percent too warm. Nothing in the acceptance as written would have shown it.
- **§4 of the report:** the wind term's change (§11a item G) fails its finite-difference check for a
  move of the reference wind. With it, the rows predict the runs worse than without it.

Acceptance 1 passes: without the new term every one of 22 arrays of `voyager_fit_4`'s linearization
is equal in every value. The algebra check passes: the term is the change of `a` that `wind_term`
computes, to under 5 percent at every step.

## 2. For ruling

### 2.1 Anchoring the fit under the model's assumptions (report §5): decision needed

**Recommendation: the coding agent's proposal, one general tool.** For any radio profile it writes
"the profile under the model's assumptions" as ordinary files: kind T from the profile's run under
the model's composition (delivered pressure and temperature, the source's sigma carried at the same
level, the boundary attributes), the model's kind C on those levels, a reduction manifest naming the
model's gravity, rotation and wind, and kind N by the shared reduction. The fit's control file names
those files. No new key; the registered Schinder files untouched.

Why this and not teaching the fit the difference: it is §11b item 1 done once, in the layer whose job
is to produce standard forms. The fit stays as it is and keeps knowing nothing of sources; any later
radio source reduced under other assumptions goes through the same tool.

Acceptance for the tool:
- **Generality:** Lindal's reference and each Voyager profile through the tool give files equal in
  every value to the registered ones (his assumptions are the model's).
- **The Cassini profiles:** each tool-made kind T equals Step 2's model-composition run at every
  level.
- **The fit's composition:** every run the fit makes names the shared model composition file;
  `read_control` and `copy_run` accept a run that does (report §5 item 1).
- `voyager_fit_4` unchanged in every value.

### 2.2 The wind term's change (report §4): decision needed

**What the check shows.** For a move of the reference wind of at most 16 m/s, the forward runs
change the radio layer means by 1.5e-4 in `ln T` RMS (0.015 K). Without the term the rows predict
no change. With it, what is left grows to 2.6e-4. One number in the log that the report's table
does not carry: over all 216 radio rows the runs' change, regressed on the term, has a slope of 0.26
with a correlation of 0.89. **The term has nearly the right pattern and about four times the right
size.** That points at a missing part that cancels most of the built one, and the report names the
likeliest: the balance weight's own change with the wind (`delta w * s`), left out by construction
and of the same order. For the shear the old rows already carry 89 percent of the change and the term
adds little.

**Size.** 0.015 K for 16 m/s of reference wind; under the 0.3 K floor by a factor of 20. The term
also costs 700 s a linearization, 24 hours of machine time in place of 14 for the Cassini fits.

**Options.**
- (a) **Default off, fit without it, diagnose separately.** `wind_term_change=False` gives
  `voyager_fit_4`'s rows exactly, the linearization already verified. The Cassini fit runs on it. The
  equatorial limit of §0a item 1 stands as stated. A bounded diagnosis, report only and not holding
  the fit: add the weight's change with the wind to the term and repeat part 4 of the check.
- (b) **Diagnose first,** then run the fit with a term that passes. Costs at least a day before the
  fit; gains at most a few hundredths of a kelvin at this size.
- (c) **Keep it on as built.** Not acceptable: a linearization that predicts the model worse than
  none moves the fit's fixed point in a direction no one has checked.

**Recommendation: (a).** By materiality the term changes nothing that matters at this epoch; by the
rule on errors in physics, the failed check is not ignored but diagnosed, off the critical path. The
code stays, off by default, so the diagnosis builds on it. §11a item G is amended accordingly.

### 2.3 Smaller points

- **Report §2, sizing the change to `voyager_fit_4`'s solve on the delivered field:** not needed
  under (a). If the term later passes, sized then.
- **Report §6, `sample_deg` and `gap_deg` per dataset.** Recommendation: one general rule rather than
  values per dataset. Rows no denser than the data: `sample_deg` is the larger of 4 deg (IRIS's) and
  the dataset's median spacing in latitude, `gap_deg` half of it, both written per entry with the
  rule in a comment. Fletcher 4 and 2 (bins of 4 deg); Sinclair 10 and 5; Sylvestre by his spacing.
  Report rows against distinct latitudes per level for each dataset; Sylvestre's 19 rows from 18
  points is the case to watch.
- **Fletcher's stated errors give a gradient error twice the scatter's.** §11a item E stands.
  Comment; the misfit by group at Step 3 will show whether they are generous.
- **Report §1, the wind file's attributes named for IRIS:** renamed in the specification that brings
  the observation forms, when those files change anyway. Not now.
- **Report §1, the acceptance scripts of Steps 21 to 23 that set `problem.systematic_length_deg`:**
  restated to the per-dataset size, their values unchanged, and run at Step 3's commit. No accepted
  suite left failing.
- **Report §7, the 700 s:** not needed under (a).
- The report cites SPEC_24 v0.9; the specification is at v0.10, which adds §11h (the infrared's
  absolute temperatures, report only) to Step 3.

## 3. Message for the coding agent

> Step 3a stop reviewed (reports/REVIEW_24_step3a_stop.md). Acceptance 1 and the algebra check
> accepted. The catch in your §5 was important. Author's rulings: 2.1 [ruling]; 2.2 [ruling].
>
> If 2.1 as recommended: build the general tool that writes a radio profile under the model's
> assumptions (kind T from its model-composition run with the source's sigma at the same level and
> the boundary attributes, the model's kind C on those levels, a manifest naming the model's gravity,
> rotation and wind, kind N by the shared reduction). The fit's control file names those files.
> `read_control` and `copy_run` accept a run that names the shared model composition file. Acceptance:
> Lindal's reference and each Voyager profile through the tool equal to the registered files in every
> value; each Cassini kind T equal to Step 2's model-composition run; every run of the fit under the
> model composition file; `voyager_fit_4` unchanged.
>
> If 2.2 as recommended: `wind_term_change=False` by default; the Cassini fit runs without it. Report
> only, not holding the fit: add the balance weight's change with the wind to the term and repeat
> part 4 of the finite-difference check (the overall slope was 0.26 with correlation 0.89).
>
> Also: `sample_deg` the larger of 4 deg and each dataset's median latitude spacing, `gap_deg` half
> of it, per entry with the rule in a comment, rows against distinct latitudes reported per dataset
> and level; restate the Step 21 to 23 acceptance scripts to the per-dataset size, values unchanged.
> Step 3 is under SPEC_24 v0.10, which adds §11h. Then continue Step 3 and report.

## 4. The author's rulings (7 December), and the message as ruled

**2.1 revised by the author: data stay independent of the model's assumptions.** The coding agent's
tool would have written files tied to today's model choices, to be rebuilt whenever a choice
changes. Ruled instead:
- **Ingest and general tools produce data independent of the model's assumptions:** for radio, the
  refractivity (kind N) with the source's own error and its stated upper boundary, both properties
  of the data; for the infrared, the published temperatures with the retrieval's assumed
  composition recorded beside them.
- **The fit applies the model's assumptions at run time.** It reduces each profile's refractivity
  under the run's own composition and gravity when it starts, and builds from that both its
  reference and the radio values it compares with. A change of the model's composition reaches the
  next fit with nothing upstream rebuilt.
- **The infrared** is corrected in one step, from the retrieval's composition to the model's, in the
  fit; not normalized at ingest to a nominal composition (the author's suggestion, simplified to
  avoid applying a first-order correction twice). For the specification that brings the
  observation forms; nothing changes for the gradient rows of SPEC_24.

**2.2: as recommended.** The wind term's change off by default; the Cassini fit runs on the verified
linearization; the companion part (the balance weight's change with the wind) diagnosed as a report
only. The model's physics is unchanged: every forward run includes the wind term in full.

**2.3: as recommended.**

Recorded in SPEC_24 v0.11 §11i.

> Step 3a stop reviewed (reports/REVIEW_24_step3a_stop.md) and ruled (SPEC_24 v0.11 §11i).
> Acceptance 1 and the algebra check accepted. Your §5 catch was important; the fix is ruled
> differently from your proposal.
>
> 1. **Data stay independent of the model's assumptions; the fit applies them at run time.** No
>    tool writes a profile under the model's assumptions. The fit reduces each radio profile's kind N
>    under the run's own composition and gravity when it starts (by the shared reduction, with the
>    source's sigma carried at the same level and its stated upper boundary held as §11f rules), and
>    builds from that its reference (`reference.derive`) and the radio rows' observed values. Every
>    run the fit makes names the model composition file; `read_control` and `copy_run` accept a run
>    that names the shared file. No new key; the registered Schinder files untouched. Acceptance:
>    `voyager_fit_4` unchanged in every value (Lindal's assumptions are the model's); each Cassini
>    profile as reduced inside the fit equal to Step 2's model-composition run at every level.
> 2. `wind_term_change=False` by default; the Cassini fit runs without it. Report only, not holding
>    the fit: add the balance weight's change with the wind to the term and repeat part 4 of the
>    finite-difference check (the overall slope was 0.26 with correlation 0.89).
> 3. `sample_deg` the larger of 4 deg and each dataset's median latitude spacing, `gap_deg` half of
>    it, per entry with the rule in a comment; rows against distinct latitudes reported per dataset
>    and level. Restate the Step 21 to 23 acceptance scripts to the per-dataset size, values
>    unchanged. The IRIS-named attributes stay until the observation-forms specification.
> 4. Step 3 is under SPEC_24 v0.11 (§11h adds the infrared's absolute temperatures, report only).
>    Report the reduction inside the fit before the Cassini fit runs if it needs a ruling;
>    otherwise continue Step 3 and report.
