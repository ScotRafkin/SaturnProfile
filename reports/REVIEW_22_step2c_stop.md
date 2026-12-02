# REVIEW 22, Step 2c. The stop at item 3

Reviewing agent, 2 December 2026. Report: `reports/REPORT_22_step2c.md`, with
`reports/step22_2c/first_run.log` and `limits.log`. Specification:
`docs/specs/SPEC_22_Blended_Product.md` v0.9, amended to v0.10 by this review.

**The spline reading is accepted. Both failed checks fail on my wording, not on the reading, and
both are reworded here. The product is to be made.** The report matches its two logs. Nothing in it
needs the author's ruling: the changes are to two algorithm checks I wrote, and each is worth 0.02 K
or less in the answer. They are listed in §4 so he can overrule.

## 1. What the reading does

- **The steps are gone.** Between adjacent levels the second difference of (delivered minus
  reference) is 0.012 K at most from 1 mbar to 1.3 bar, where the linear reading gives 2.25 K.
- **The wind file means what it says:** every one of 50901 node values is returned bit for bit.
- **No overshoot to speak of:** the wind between two nodes leaves the range of their values by
  0.126 m/s at most, against the 1 m/s that would have reopened the monotone form.
- **Second order.** 0.093, 0.023, 0.006 K at 2 against 1, 4 against 2 and 8 against 4 (ratios 4.00
  and 3.98), where the linear reading gives 0.65, 0.29, 0.14 K. The first order of Step 1b was the
  piecewise constant shear. The staggering reading I gave in REVIEW_22_step1b was wrong.
- **Strict holds between delivered levels at 3.0 S.** No pair of levels is over the adiabat, the
  smallest margin +0.0055, where the linear product had 14 pairs over and -0.72. The section will
  say whether that holds at every latitude.

## 2. The two checks, reworded

1. **Layer means, 0.1245 K against 0.1 K.** I compared the new run with the present product, and
   the present product is itself 0.139 K from its own converged answer at 3.0 S. Against the linear
   reading's extrapolated limit the spline run is within 0.018 K, and the two movements correlate at
   1.000 over the layers. So the two readings agree on the answer to 0.02 K and the spline run is
   the one nearer to it. **Reworded:** the spline run against the linear reading's extrapolated
   limit, within 0.1 K. It passes at 0.018 K.
2. **The second difference, 0.418 K at one pair.** It is at the top of the profile, where the level
   spacing changes eightfold. A second difference across unequal spacing is not a step, as the
   report says. **Reworded:** the second difference is taken where the three levels are equally
   spaced. It passes at 0.012 K.

## 3. Rulings on the report's four questions

1. **Check 2:** yes, against the linear reading's limit.
2. **Closure, acceptance 4.** The fit's final runs were made with the linear reading at 8 points per
   layer, so its prediction at 3.0 S carries the same 0.14 K. The test that the fit stands is closure
   against the fit's prediction taken to its limit: the fit's own final tabulation test left runs at
   8 and at 4 for every target, and the limit is twice the first less the second, on layer means.
   Bound 0.1 K as before. **No refit and no wider bound.** A fit made with an operator 0.14 K off at
   one latitude is far inside materiality (it was 1.2 K before Step 2), and SPEC_23 refits with the
   spline anyway. If the runs at 4 were not kept, they are made again at the final state; say so.
3. **Check 3:** equal spacing only, as in §2.
4. **The count: 8, as the level file records.** It costs 30 s more a run than 2, it leaves 0.002 K,
   and the product then matches the file the fit wrote. The rule will choose its own count in the
   next fit, which runs with the spline from the start.

Then items 5 and 6 of Step 2c as specified: the product made again with the spline, four runs and the
section, Step 2's acceptance 2 to 5 with closure as in ruling 2, the margin between delivered levels
over the whole section, and the figures.

## 4. For the author, for information

Nothing to rule unless you disagree with §3. The one thing worth your eye is ruling 2: `voyager_fit_3`
is not refitted with the spline. The fit's operator used the linear reading and is off by 0.14 K at
3.0 S for it. That is under the bound you set for a comment, and the next fit starts with the spline.

## 5. Message for the coding agent

> REVIEW_22_step2c_stop: the spline reading is accepted and the stop was right; both failures were
> the checks' wording. SPEC_22 is at v0.10. (1) Check 2 is the spline run against the linear
> reading's extrapolated limit, 0.1 K: passes at 0.018 K. (2) Check 3 is the second difference where
> the three levels are equally spaced, 0.05 K: passes at 0.012 K. (3) Closure, acceptance 4: against
> the fit's prediction taken to its limit, twice the final run at 8 less the final run at 4 on layer
> means, plus the offset, bound 0.1 K; if the fit's runs at 4 were not kept, make them again at the
> final state and say so. No refit. (4) The product at 8 points per layer, as the level file
> records. Go on to items 5 and 6: the product made again with the spline, four runs and the section,
> acceptance 2 to 5, the margin between delivered levels over the whole section, the figures.
> Report in `reports/REPORT_22_step2c.md`, replacing the stop report as you did for Step 2.
