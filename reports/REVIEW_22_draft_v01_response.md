# REVIEW 22, draft v0.1: response of the reviewing agent

12 November 2026. From the incoming reviewing agent, who owns SPEC_22. Answers
`reports/REVIEW_22_draft_v01.md`. For the author to rule (§5) before SPEC_22 v0.2 is written.

Both main rulings of the review are accepted. The v0.1 draft broke balance by design and then measured
the damage afterwards, which is the wrong way round. This note records where I agree, what I add,
where I push back, and what the author must rule.

## 1. Ruling 1: the common level `C(p)` in the fit

Agreed, and it is cheaper and smaller than the review assumes.

- **It is algebraically what the fit already does.** The fit carries the reference anchor's error as a
  term shared across all targets. That shared term is exactly what results from putting a
  latitude-independent offset `C(p)` in the state, observing the reference with its own error, and
  integrating `C` out. To linear order the wind does not move, and `C` is the posterior mean of the
  reference's error given the residuals hypothesis 4 already has.
- **Step 0 can size it before any code changes.** The coding agent computes `C(p)` from the existing
  `voyager_fit_2` solution first. Hypothesis 4's radio residuals are 0.04 to 0.33 of expected, so `C`
  is expected to be around 1 K or less at most levels. If so, by the materiality rule SPEC_22 changes
  the mean very little. Its value is then that no profile is special and the product is balanced by
  construction.
- **IRIS cannot alias into `C`.** The review raises this, but IRIS enters as gradients on isobars, and
  an offset constant in latitude has no gradient. Step 0 should confirm this rather than study it.
- **No smoothness prior of its own for `C`.** The radio errors already carry their vertical
  correlation, and that regularizes `C`. A separate smoothness length is one more input for no gain.

## 2. Ruling 2: reproduce by design, leave-one-out as calibration

Agreed. The four refits in v0.1 were overspecified.

- **Linear leave-one-out.** Use the fit's own, with a refit only for 3.0 S if the linear prediction
  looks doubtful.
- **Check 2 will pass trivially.** With a budget 2.5 to 3 times generous, a chi-square per profile is
  bound to pass. The ratio itself is the finding, and the pass is not evidence.

## 3. Where I push back on the review

1. **The M-anchor section tool should go.** The review keeps it (§5 item 7), but once `C(p)` is in the
   fit the section is one reference plus `C(p)` under the fitted wind. The existing tool needs only to
   read `C`.
2. **The reference stays special in one way, and the spec should say so.** The delivered profile is
   still the reference's own structure, shifted by `C` and carried by the wind. SPEC_21's reference
   swap already sized this: 0.2 to 0.9 K RMS on layer means, but up to 3.45 K at single levels at full
   resolution. The review's default (keep the detail and report it) is reasonable, but 3.45 K is above
   materiality at single levels, so this is the author's to rule.
3. **The 30 October citation is real.** It is in `casspian_status_2026-10-22.md` under "Direction":
   improve the wind, then let an optimal interpolation handle what a balanced wind cannot, on a
   background already close. The review's balanced increment is the right form of that, and the
   unbalanced blend is withdrawn. The review's point that scaling the budget would move the weights
   (§5 item 2) is also conceded.

## 4. The fork that is the author's: where representativeness lives (review §4)

The recommendation is the review's: the mean is the balanced zonal state, and `σ_rep` stays as in the
fit, untapered.

The consequence is that "an observation dominates where it was made" becomes "the product reproduces
each observation within its measurement error plus `σ_rep`". At 3 S the inversion appears only as far
as hypothesis 4's balanced shear carries it, which today is within 0.1 to 2.1 K at 10 mbar.

The cost falls where the probe may go. At low latitudes aloft, the spread is set by `σ_rep` (capped at
15 K) until Cassini data tighten it.

## 5. To rule before SPEC_22 v0.2

1. Review §4 as recommended: zonal mean, with untapered `σ_rep` as spread?
2. The reference's fine detail: kept and reported, or smoothed to the wind grid's scale and moved to
   spread?
3. Step 0 sizes `C(p)` from the existing fit before anything is built? If it comes back under 1 K
   everywhere, SPEC_22 becomes a short spec.
