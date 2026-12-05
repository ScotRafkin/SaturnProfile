# REVIEW 24, Step 2: the radio profiles reduced, and the runs

Reviewer's report on `reports/REPORT_24_step2b.md` (9,614 bytes), with `reports/step24_2/acceptance.log`,
`summary.json` and `transfers_unchanged.log`. Follows `REVIEW_24_step2_stop.md` and SPEC_24 v0.6 (§11b).
4 December 2026.

## 1. Verdict

**Acceptance recommended, after one ruling (§3.1).** Seven of seven checks pass as logged. Check 3's
pass condition was restated by the coding agent and declared; the restatement is right and I accept it
(§2). One finding needs a ruling before the step closes: the upper boundary under the model's
composition holds the source's pressure where the source assumed a temperature (§3.1). Two smaller
changes not in the ruling (§3.2, §3.3) need the author's yes or no. The rest are comments or Step 3
items.

## 2. The checks, as read

| check | result | reviewer's reading |
|---|---|---|
| 1. Lindal and Kliore unchanged | PASS | 31 files, 219 variables, rebuilt after `build_composition` changed. Accepted. |
| 2. Round trip | PASS | Unchanged from the first report. Accepted. |
| 3. Change to the model's assumptions | PASS, restated | See below. Accepted. |
| 4. Closure | PASS | Unchanged. Accepted. |
| 5. Base and target runs | PASS | 414 levels each, all finite, identity 6.3e-3 K. Accepted, with §4.1. |
| 6. Existing transfers unchanged | PASS | 88 runs, 15,530 variables, 0 differences; log confirms. Accepted. |
| 7. Composition at Lindal's 66 levels | PASS | Equal in all 15 variables to his file and to `voyager_fit_4`'s. Accepted. |

**Check 3, the restatement.** §0b says temperatures "from the same refractivity" scale with the molar
mass. That is a statement at the same level (the same radius, the same refractivity), not at the same
pressure. The first condition compared at the same pressure and so mixed in the 6.5 percent shift of
the levels against the profile's own lapse rate, which is why its medians wandered (-2.8 to -3.1
percent, extremes -12 to +3). At the same level the deep change is -3.504 to -3.511 percent on all
three profiles against the arithmetic's -3.511 (molar mass 2.21276 to 2.13508 g/mol). Gravity adds
-0.011 percent, as expected for a 0.01 percent change in g. The control returns 0.000. The physics is
right and the restated condition is the one §0b meant. To be written into SPEC_24 at the next revision.

Declaring the restatement in the report, rather than quietly changing the test, was the right way to
handle it.

## 3. For ruling

### 3.1 The upper boundary under the model's composition (report §5.3): decision needed

**What happens.** `p_b_rule = "anchor_profile_top"` holds the paper's pressure at the top level. Under
the model's refractivity-to-density factor the number density there falls, so the top temperature
rises 3.26 percent (155 K where Schinder assumed 150 K), while the deep profile falls 3.51 percent.
The difference decays as `p_b / p`.

**Why it matters.** SPEC_24 §4 states the source's boundary as an assumed **temperature**, T = 150 K at
0.1 mbar, and treats its error as a temperature error. Holding the pressure instead replaces Schinder's
assumption with a different one, 155 K, that no one made. Under the model's composition the assumed
temperature and the assumed pressure cannot both be kept, and the one the source actually assumed is
the temperature.

**Size.** About 5 K at the top. At 0.27 mbar, the shallowest pressure that keeps radio rows (§11a), it
is about 1.2 percent, near 1.8 K, above the 1 K materiality line. At 1 mbar about 0.7 K; at 10 mbar
under 0.1 K. All of it lies inside the 15 K boundary error, so it is not an error in the error budget.
It is a choice of what the redone profile assumes, and the wrong choice puts a 2 K bias into the rows
the fit uses.

**Options.**
- (a) Hold the source's temperature `T_b` at the top level; the pressure there follows from the
  model's density. The top changes by 0, the deep profile by -3.51 percent, the difference decays as
  `p_b / p`.
- (b) Hold the pressure, as now. Top +3.26 percent.
- (c) Scale both, so the whole profile moves -3.51 percent. This treats the source's 150 K as if it
  had come from their composition, which it did not.

**Recommendation: (a).** It reproduces the source's own assumption under the model's composition,
which is what §11b asks of the redo. The scalars file already carries `T_b` with its quotation. A new
value of `p_b_rule` (for example `"source_boundary_temperature"`) used only where the scalars file
states a temperature boundary; Lindal's and Kliore's runs, which state none, keep their rule and stay
equal. Checks 1, 3 (top column), 5 and 6 to be made again.

### 3.2 `[composition]` optional in a run's build file (report §5.1): yes or no

Not in the ruling. Without it every run naming the shared file must build an unused copy.
**Recommendation: yes,** with the key listed in `docs/CONTROL_FILES.md` at the spec's close beside
`added_levels_Pa` and `layer_thickness_ln_p`. A file with all five sections behaves as before.

### 3.3 Where the model composition file lives (report §5.2): yes or no

`data_static/` holds transcribed sources. The model composition file is built from Lindal's bundle and
a build file, not transcribed. **Recommendation: keep it in `data_static/composition/`,** since it is
a static input every run reads and its build file sits beside it, with one line in the folder's
README saying it is built and how. Moving it later costs a path change only.

## 4. Comments and Step 3 items

### 4.1 The pressure identity, 6.3e-3 K against 1e-8 K (report §5.4, §5.5)

Far inside the bound and not material. But a jump of six orders under a change of composition only
is the kind of difference the materiality rule exempts: it may point to an inconsistency in code. The
likely cause is §5.4: the composition is read at the anchor's tabulated pressures while the run's
pressures are 6.5 percent lower, so the molar mass in the integration and the molar mass in the
identity differ slightly. **Ask:** one run of `cassini_base` with ammonia held constant (or with the
composition read at the run's pressures) to show whether the identity returns to 1e-8 K. If it does,
§5.4 is the cause and is accepted as a comment (estimated 0.02 K). If it does not, report before Step 3
builds on it. No code change asked here.

### 4.2 The stability margin near 1 bar

-0.038 at 1001 mbar and -0.006 at 1232 mbar under the model's composition; the same at Rev 123E's own
latitude, so it comes with the reference, not the transfer. Rev 125E shows -0.007 at 630 to 780 mbar.
Two questions for Step 3, report only:
- **Which heat capacity defines the margin.** If `kappa` is pure normal hydrogen, the mixture's
  `kappa` with 6 percent helium is larger by roughly 0.005 to 0.01, which shrinks but does not remove
  -0.038. State which is used.
- **Whether the steep layer is inside the tracing's error.** Compare the traced Rev 123E points and
  their bars from 0.9 to 1.38 bar against the normal hydrogen adiabat. A superadiabatic layer at the
  deep end of an occultation profile is more likely noise or tracing than atmosphere. If it is inside
  the bars, a comment; if not, it bears on whether the fit's stability rows should constrain it.

### 4.3 The deep end of the base run

The base run now ends at 1290 mbar, not 1380, because pressures at the same radius are 6.5 percent
lower. Correct and expected. Noted so that nothing downstream assumes 1.38 bar.

### 4.4 Two ends only in the composition file (report §5.6)

Linear in ln p across 1298 mbar to 2 bar where the ammonia rule is linear in pressure. A few ppm at
Rev 123E's deepest label. Comment.

### 4.5 Two runs, not three (report §5.7)

`cassini_base` serving as Rev 125I's target run is fine. No third run wanted.

### 4.6 Delivered minus each target's own anchor

Rev 125I: RMS 4.2 K, largest 19.4 K near the top; Rev 125E: RMS 2.1 K, 7.3 K. Unchanged from the
paper's composition, as it should be. The 19 K near the top at Rev 125I is Step 3's matter, and part
of it may change with §3.1.

## 5. Also to the coding agent now: the Sayanagi addendum (SPEC_24 §11d)

Held from the stop review. Kunio's own table replaces the traced curve, per §11d as on disk (v0.6).
Kunio has since confirmed that data north of 70 N are unusable; §11d already ends at 70 N, and the
next SPEC_24 revision will cite his note.

## 6. Message for the coding agent

> Step 2 resumed is reviewed (reports/REVIEW_24_step2.md). Checks 1, 2, 4, 6 and 7 accepted. Check 3's
> restated condition (at the same level, 100 mbar and deeper, within 0.05 of -3.511 percent) is
> accepted and will go into SPEC_24. Do not commit Step 2 yet.
>
> 1. Upper boundary, per the author's ruling on REVIEW §3.1: [ruling]. If (a): add a `p_b_rule` value
>    that holds the source's `T_b` from the scalars file at the top level, used only where the scalars
>    file states a temperature boundary; Lindal's and Kliore's runs keep their rule. Make checks 1, 3,
>    5 and 6 again and report the top column of check 3 and the new identity.
> 2. Optional `[composition]` (REVIEW §3.2): [ruling]. Model composition file location (REVIEW §3.3):
>    [ruling].
> 3. Pressure identity: one run of `cassini_base` with ammonia held constant, or with the composition
>    read at the run's own pressures, to show whether the identity returns to about 1e-8 K. Report
>    only; no code change unless it does not.
> 4. Stability margin, report only: state which heat capacity defines `kappa` (pure normal hydrogen
>    or the mixture with helium), and compare Rev 123E's traced points and bars from 0.9 to 1.38 bar
>    with the normal hydrogen adiabat.
> 5. Sayanagi, SPEC_24 §11d: replace the traced curve with Kunio's file
>    (`docs/Cassini Epoch/Kunio Response/u_maxcorr_prof-vs-lat_1662cb2cl2.dat.pac`); rows 15 to 70 N
>    every 0.5 deg, none in gaps; error = FWHM/2.355 of the Fig. 14b correlation signal plus 3.8 m/s
>    navigation error in quadrature; no row where no width is found; acceptance as in §11d item 5.
>    The 4 m/s is withdrawn.
>
> Then report as REPORT_24_step2c.md and commit Step 2 when accepted.
