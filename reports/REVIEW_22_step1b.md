# REVIEW 22, Step 1b. The tabulation and the stability sizing

Reviewing agent, 1 December 2026. Report: `reports/REPORT_22_step1b.md`, with
`reports/step22_1b/tabulation.log`, `stability.log`, `build.log` and
`reports/figures/step22_1b_tabulation.png`. Specification: `docs/specs/SPEC_22_Blended_Product.md` v0.5.

**The measurement is accepted. It decides both failed checks of Step 1.** The report's numbers match
the two logs line for line, and I read the figure. Three points go to the author (§5); my
recommendation on each is given. Step 2 is specified once he rules.

## 1. What Step 1b found

- **Both failures of Step 1 are the forward run's vertical truncation.** Nothing is wrong in the level
  offset, the smoothing or the fit's algebra.
  - Closure with both sides at the same tabulation: 0.034 K at 3.0 S and 0.043 K at 74.2 S, against
    0.1 K. It passes.
  - The reference swap at 3.0 S: 2.02 K at 2 points per layer, 1.19 K at 8, 0.92 K at the limit, with
    no layer of 62 over 1 K. It passes at the limit. The other latitudes passed before.
- **A forward run converges at first order in its anchor's spacing.** Successive halvings halve the
  difference (ratios 1.97 to 2.48 over four cases), and the pressure identity falls by 4.0 to 4.1 from
  2 to 8 points per layer. The error of the product's run against the extrapolated limit:

  | Points per layer | Levels | 3.0 S | 74.2 S |
  |---|---|---|---|
  | 2 (Step 1) | 153 | 0.63 K | 0.17 K |
  | 4 | 303 | 0.31 K | 0.08 K |
  | 8 | 603 | 0.15 K | 0.04 K |

  It is largest between 30 and 5 mbar at 3.0 S, where the fitted shear is strongest, and under 0.06 K
  below 100 mbar at every tabulation.
- **`voyager_fit_2`'s operator carries the same error, larger.** The fit ran from Lindal's 66 levels.
  Against the limit that run is off by 1.21 K on layer means at 3.0 S near 6 mbar (2.1 K at one of
  his levels), 0.53 K at 74.2 S, and 0.08 K RMS below 100 mbar.
- **The cost of levels is small.** The derived reference at 303 levels built in 210 s and at 603 in
  216 s (`build.log`). Level count is not what a run's time is spent on.
- **The stability rows are cheap in the answer.** 52 layers of 5325 are over the normal adiabat, all
  between 45 and 77.5 N and 708 and 1259 mbar, by 0.016 at most. One linear solve removes every one
  with at most 0.92 m/s of wind north of 40 N, 0.4 K at the three targets and 0.25 K in `Λ`. The
  fitted wind there is up to 145 m/s, so the unstable layers sat inside the noise of the wind.

## 2. Tabulation: recommended, 8 points per layer, and no diagnosis now

- **8 points per layer for every anchor a run uses,** the product's reference and the fit's anchors
  alike. It leaves 0.15 K at the worst place, well under the materiality bound, and costs seconds.
  Even 2 per layer is under 1 K, so this choice is about margin, not need.
- **What matters more than the number is that both sides use the same one.** The 1.2 to 1.5 K of Step
  1 came from comparing a 66-level operator with a 153-level product. With one tabulation for the fit
  and the product, the product is what the fit predicted, to 0.04 K.
- **The rule, general:** before a run uses an anchor, it is tabulated at a set number of points per
  layer of the wind grid. For the product that is the smoothed reference. For the fit's own anchors it
  is the profile unsmoothed, its own rows kept, linear in `ln T` against `ln p` between them, as Step
  1b did. No registered file changes; the fine tabulation is derived under the fit's directory.
- **The first order is not looked into in SPEC_22.** I recommend against the report's second option,
  for three reasons:
  1. It is bounded and controlled at no cost. A diagnosis would buy the difference between 0.15 K
     and less.
  2. The likely cause is already written down. The staggering design note of 3 October (tabled by the
     author) reads the pressure identity as the difference between two discretizations of one layer
     integral, the transfer sampling the shear at the layer's two labels and the tracing integrating
     it, summed from the top. An error that accumulates down the column that way gives first order,
     and the identity here falls exactly as the temperature error does. That is a reading, not a
     measurement.
  3. If it is that, the cure is the staggered arrangement, a change of formulation that reaches the
     manuscript. It is not a Step 2.

  This result is recorded in SPEC_22 §4 as the second piece of evidence for that note, and the
  question stays tabled.

## 3. The refit: recommended, yes, as Step 2

Judged on temperature alone the refit is at the bound: about 1 K at the equator between 30 and 5 mbar,
where the errors are 5 to 10 K. Alone that would be a comment. Three things make it a step:

1. **The author has ruled that an unstable delivered profile is adjusted where the wind is built.**
   The product has 52 such layers today. They can only be removed by a fit.
2. **The stability rows at every latitude and the tabulated anchors are needed by every later fit.**
   Built and accepted now, on four profiles that are understood, SPEC_23 then adds cloud winds to a
   fit whose machinery is known. Built inside SPEC_23, a change in the answer could not be assigned
   to the cloud winds or to the machinery.
3. **Closure holds only when the fit and the product share a tabulation,** so the product of
   `voyager_fit_2` can never pass acceptance 2 as written.

So Step 2: a new fitted wind, `voyager_fit_3`, from anchors at 8 points per layer with stability rows
at the section's 71 latitudes; its level file; its product. `voyager_fit_2` stays as it is, kept and
not delivered. Proposed acceptance:

- No layer of the product's section over the normal adiabat.
- Closure at the three targets within 0.1 K (acceptance 2 as written).
- The swap is **not** refitted. The existing swap product, tabulated at 8 per layer, against the new
  product: within about 1 K on layer means to 1 mbar, reported above.
- The change from `voyager_fit_2` reported as wind and as delivered temperature. Expected from Step
  1b: about 1 K at 3.0 S between 30 and 5 mbar, under 0.5 K elsewhere, a few m/s. A change well
  beyond that is reported before anything else is done.
- Each observation group's misfit before and after.
- Every run and the section report the smallest stability margin, as the report's §4 lays out: one
  variable and two attributes on kind `profile`. This was ruled on 1 December.

## 4. The stability rows

- **The hinge overshoots, and that should be fixed in Step 2.** With sigma and width both 0.005 the
  rows push the layers 0.007 inside the adiabat. Over the layers that were unstable the slope changed
  by 0.0193 on average against a mean excess of 0.0059: three times the adjustment asked for. The
  ruling was the adiabat held strictly, which means to it and not past it. The overshoot is also the
  likely reason the IRIS misfits at 290 and 730 mbar rose by 12 and 27 percent.
  - **Recommended:** the two existing keys set small enough that an adjusted layer ends within 0.002
    of the adiabat (0.002 in slope is about 0.02 K across a layer). The coding agent picks the values
    that still converge and reports them. No new key. If no pair of values does both, report that
    before building anything else.
  - The same keys govern the present rows at the targets, so those tighten too. That is intended.
- **A hand-built wind keeps its own grid.** The projection onto the fit's basis changes the initial
  hypothesis by up to 9.5 m/s below 100 mbar and 38.8 m/s to 1 mbar. A stabilization that moved a
  given wind that far where nothing is unstable would not be a stabilization. So the solve is for a
  change on the fit's basis, with prior mean zero, added to the given wind on the given wind's own
  grid. Where no row is active the wind is the one that was given.
- **And it is not built in Step 2.** No hand-built wind is delivered as a product today, and the
  driver needs four branches for a fit without targets. Every run will report its stability margin, so
  an unstable hand-built run is seen (the initial hypothesis with Lindal's anchor has 124 unstable
  layers, by up to 0.045). The tool is built when such a wind is next delivered. This narrows the
  scope I proposed on 1 December; the ruling itself stands.
- **A comment, not a request.** The fit starts from the projection of the initial hypothesis, not
  from the hypothesis: they differ by up to 9.5 m/s below 100 mbar. It is the prior mean only and the
  data move it, but I had not known it, and the status note should say it.

## 5. For the author

1. **Tabulation.** 8 points per layer for every anchor a run uses, and the first-order convergence
   recorded against the tabled staggering note, not diagnosed now?
2. **The refit.** Step 2 as in §3: `voyager_fit_3`, with the stability rows at every latitude, about
   six hours of machine time for the acceptance run?
3. **The stability rows.** The hinge tightened to hold a layer within 0.002 of the adiabat; a
   hand-built wind stabilized by a change added on its own grid, and that tool deferred until one is
   delivered?

Two things I am not asking for, and say so that they are not lost:

- **Above 1 mbar the two references still disagree** by 4.7 K at 3.0 S and 1.9 K at 74.2 S whatever
  the tabulation. That is outside the swap's bound and inside the posterior sd there. A comment.
- **The swap's remaining 0.9 K at 3.0 S** is the report's 66-level operator error carried into
  `voyager_fit_2`. Step 2 should shrink it. If it does not, that is a finding.

## 6. Ruled by the author, 1 December

1. **8 points per layer, conditionally.** Future data will come at other resolutions and cover other
   layers, so no configuration is tuned to the present data. Ideally the number is found from the
   nature and quality of the data.
2. **The refit: yes.**
3. **The stability rows: yes, conditionally,** on the same ground: settings that work over a range of
   inputs.

How SPEC_22 v0.6 meets the two conditions:

- **The count is not set. A tolerance is.** Because the run converges at first order, a run at `n`
  against a run at `n/2` estimates its own truncation. `n` is doubled until that is within 0.2 K at
  every target. For the present data the rule lands on 8 (0.15 K), but by measurement on each fit.
- **One place I differ from the ruling's wording.** The tolerance follows from what the product must
  deliver, not from the quality of the data. The error is the operator's, and it is set by the wind's
  shear, not by the profile's noise. A noisier profile does not make a coarser operator acceptable
  for the other profiles it is compared with. What the data decide is `n`.
- **The stability rows are held to an outcome,** no layer over the adiabat and none pushed more than
  0.002 past it, with the hinge keys derived from that tolerance by a rule. The range of inputs is in
  the refit itself: it starts from 124 unstable layers by up to 0.045 and ends near 52 by up to
  0.016, and the outcome is reported at every pass.

## 7. Message for the coding agent

> REVIEW_22_step1b accepts the measurement; SPEC_22 is at v0.6 and Step 2 has the author's go. Read
> §3b. In short: (1) no points-per-layer is set: the fit doubles `n` from 2 until a run at `n` against
> `n/2` differs by under the truncation tolerance, 0.2 K on layer means, at every target, tests it
> again at the final state, and records `n` in the level file for the product to read; (2) stability
> rows at the section's 71 latitudes against the normal adiabat, acting on the shear, held to an
> outcome: no layer over the adiabat and none pushed more than 0.002 past it; derive the two hinge
> keys from that tolerance by a rule you propose, and report unstable count, largest excess and
> largest overshoot at every pass; (3) kind `profile` and the section report the stability margin as
> your §4 lays out; (4) a new fit `voyager_fit_3`, same observations, errors and prior; `voyager_fit_2`
> kept; (5) no swap refit. The author's condition on all of it: nothing tuned to the present data.
> Two stop-and-report points: if changing `n` between passes is not simple in the driver, and if no
> hinge rule meets the outcome over the refit's range. The stabilization of a hand-built wind is not
> built. The first order is not diagnosed. Report as `reports/REPORT_22_step2.md`; nothing committed
> before the review.
