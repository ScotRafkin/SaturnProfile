# REVIEW 24, Step 3d stopped: the synthetic test read with one truth

Reviewer's note on `reports/REPORT_24_step3d.md` (8,006 bytes), with `reports/step24_3/synthetic.log` and
`linearize_profile.txt`. SPEC_24 v0.13 §11k. 7 December 2026.

## 1. Verdict

**The prior is built as ruled, and the coding agent's reading of the failures is right: with one
truth drawn from the prior, the test as written cannot be passed or failed meaningfully in a band
the data do not reach.** The stop was correct; the test needs restating, not the fit.

Built: the reference wind's prior mean is the base run's reference wind (Sanchez-Lavega, 429 m/s at
the equator on the basis), for every fit, with no new key; the broad part 77 m/s over 30 deg in
`cassini_fit_1.toml`; the start unchanged.

**What the two truths show.**
- **Where cloud winds exist (15 to 70 N),** both pass, misfit ratios 0.76 to 1.37, all 0.90.
- **South of 15 N, truth `draw`:** passes (RMS 0.74, 0.1 percent beyond two sd). With an honest
  prior the equatorial band is now honest: the Step 3c failure, a jet of Saturn's strength pulled to
  zero with a sd 2.5 times too small, is gone.
- **The failures are all in bands no row reaches,** and in each the scatter over the 20 noise draws
  is 3 to 5 m/s against a posterior sd of 60 to 90 m/s. So the error there is the truth's own
  departure from the prior mean, one value per correlation length, repeated 20 times. North of 70 N
  that is one narrow feature of the draw, 185 m/s at 82 to 86 N against a sd of 71: about 2.6 sd, in
  a band holding about nine correlation lengths. Among the 90 or so on the globe, one such value in a
  draw from the prior is expected.
- **The stress case** departs from the mean by two spreads by construction where nothing observes
  the reference wind, so it sits near two sd before any data act. Its failure says what it was built
  to say.

**Why the test cannot work this way.** The pass condition (no more than 5 percent beyond two sd) is
a statement about many independent errors. In an unobserved band the errors are not independent
draws: there is one truth, and its deviation is shared across a correlation length and across all
20 noise draws. The 20 draws sample the data's noise, which is not where the error is. A coverage
statistic in a gap needs many truths.

This is not restating a test to make it pass. The Step 3c failure was real (a prior that did not
admit Saturn's jet); these are not.

## 2. For ruling

### 2.1 Acceptance 2, restated (decision needed)

**Recommendation: two parts.**
- **(a) Coverage over many truths, the statistical test.** Truths drawn from the prior (mean plus
  deviation, shear and reference wind), each with its own draw of the rows' errors, solved about one
  linearization with the rows taken as linear in the state. Seconds per truth, so several hundred
  truths. Pass conditions as now, pooled over truths: RMS of (recovered minus truth) over posterior sd
  no more than 1, and no more than 5 percent beyond two sd, overall and in each gap of §0a, with the
  sampling tolerance of the share stated. This checks that the posterior sd the fit reports is the
  spread of its actual errors when the prior is right: the machinery and the prior's statistics
  together.
- **(b) Real winds through the full model, reported.** The truths already run with their own
  linearizations (`voyager_fit_4`'s wind of Step 3c, `draw`, `stress`), and a check that the linear
  solves of (a) agree with them where both exist. The pass conditions of (a) apply where rows reach
  (15 to 70 N); in the gaps the error and sd are reported beside the departure from the prior mean.
  This tests what (a) cannot: the nonlinearity and a real jet.

### 2.2 What the stress case must show (decision needed)

**Recommendation:** where rows reach, the stress truth is recovered within the pass conditions;
where none reach, the reported error is close to the truth's departure from the prior mean and the
sd is the prior's, with no artifact carried in from the edges. Reported, not pass or fail in the
gaps: it shows how the product behaves when Saturn is unusual where nothing observes it.

### 2.3 `cassini_fit_1` after 2.1(a) passes (decision needed)

**Recommendation:** run (a) first (minutes); if it passes, the fit and the plan's variants. If it
fails, stop and report: a failure there would be in the machinery or the prior's statistics, not in
the test.

### 2.4 `voyager_fit_4` (yes or no)

**Recommendation: as the coding agent proposes.** `voyager_fit_4.toml` keeps 200 m/s, the record of
how the delivered product was made. Acceptance 1 is checked at the commit with the prior mean set to
zero (equal in every value), and the mean's effect on `voyager_fit_4` reported from one solve.

## 3. For the report, not holding the fit

- **A bias inside the observed band.** At 45.8 N (40 N) the error is +20 m/s on average against a
  scatter of 13 and a sd of 15, in both truths; the largest normalized error, 3.6 sd, is at 55 N.
  Where rows exist the error should be mostly noise. Report, by latitude in 15 to 70 N, the mean error
  against the scatter, and whether the bias sits where the truth's draw has structure finer than the
  basis or the rows can hold (then it is representativeness, a property of the truth) or not (then
  nonlinearity, from comparing with the linear solve of 2.1(a)).
- **The linearization's cost.** About 1750 of 2318 s are the two hemisphere runs, which take 11 and
  16 passes of the outer loop against 5 or 6 for `voyager_fit_4`'s, the last five standing at 0.8e-8
  to 1.8e-8 in `d ln p`, just above the stop. That looks like a tolerance near the precision these
  meshes can reach. Report the cause (which latitudes or layers hold the last change); no change to
  the stopping rule unless ruled. At 6.5 hours a fit, the fits can proceed meanwhile.

## 4. Message for the coding agent

> Step 3d stop reviewed (reports/REVIEW_24_step3d_stop.md). The prior as built is accepted. Your
> reading is accepted: with one truth, the share beyond two sd in a band no row reaches is not a
> statistic. Author's rulings (7 December): as recommended. SPEC_24 v0.14 §11l.
>
> 1. **Acceptance 2, part (a):** truths drawn from the prior (mean plus deviation, shear and reference
>    wind), each with its own draw of the rows' errors, solved about one linearization with the rows
>    linear in the state; several hundred truths, seed recorded. Pass conditions as now, pooled over
>    truths, overall and in each gap of §0a, with the sampling tolerance of the share stated.
> 2. **Part (b), reported:** `voyager_fit_4`'s wind (Step 3c), `draw` and `stress` through their own
>    linearizations, against the linear solves of (a) where both exist. Pass conditions where rows
>    reach (15 to 70 N); in the gaps, error and sd beside the truth's departure from the prior mean.
>    The stress case: recovered where rows reach; elsewhere error near the departure and sd the
>    prior's, with no artifact from the edges.
> 3. If (a) passes, run `cassini_fit_1` and the plan's variants; if it fails, stop and report.
> 4. `voyager_fit_4.toml` keeps 200 m/s. At the commit, acceptance 1 with the prior mean set to zero,
>    and the mean's effect on `voyager_fit_4` from one solve.
> 5. Report only: in 15 to 70 N, mean error against scatter by latitude, and whether the bias near
>    40 to 55 N comes from truth structure finer than the basis or the rows, or from nonlinearity;
>    and why the Cassini hemisphere runs take 11 to 16 outer passes (which latitudes or layers hold
>    the last change). No change to the stopping rule unless ruled.

## 5. The author's ruling (7 December)

All of §2 as recommended: acceptance 2 restated in two parts (coverage over many truths about one
linearization; real winds through the full model, reported); the stress case as §2.2; the fit after
part (a) passes; `voyager_fit_4.toml` keeps 200 m/s with acceptance 1 checked at a zero prior mean.
§3's two items report only. The message of §4 stands as ruled. Recorded in SPEC_24 v0.14 §11l.

