# REVIEW 22, draft v0.1: the blended product

12 November 2026. Reviewer: the outgoing reviewing agent, at the author's request. For the incoming
reviewing agent, who owns SPEC_22. **Verdict: revise before v0.2.** The author has read this review and
agrees with its two main rulings (§2 and §3); §4 is his to rule.

## 1. Context the draft needs

These are facts from SPEC_19 to SPEC_21 and the design note that bear on SPEC_22. Some are not obvious
from the specs alone.

1. **What the product is for.** CASSPIAN delivers a reference atmosphere for probe design. The probe's
   entry longitude and time are not known in advance. The author frames the product as a balanced
   base state plus perturbations: the mean is a zonal, balanced state, and everything a balanced zonal
   model cannot represent (waves, layering, longitude structure) is spread, sampled by the Monte Carlo
   (design note §9). The Monte Carlo's envelope comes from its members; no variance is counted twice.
2. **Materiality** (author, 9 November). Success is a Monte Carlo mean within a few kelvin of what a
   probe measures and winds within about 10 percent. A change worth under about 1 K in delivered
   temperature or about 5 percent in wind at probe levels gets a comment, not a specification. Test
   every proposal against this, including your own.
3. **The fit already does most of the work.** Hypothesis 4 (`fits/voyager_fit_2`, SPEC_21) uses all
   four Voyager profiles and IRIS. Every profile is matched within its error budget; the overall
   consistency ratio is 0.14, so the budget is about 2.5 to 3 times generous in sd (not tuned; CIRS
   will set it). At 110 mbar the southern profiles now miss each other by 2.7 K (6.7 K under
   hypothesis 3). The 3.0 S misses at 10 mbar are 0.1 to 2.1 K. Hypothesis 4 carries the 3.0 S
   inversion as balanced equatorial shear, on one profile's support.
4. **One reference, every pair** (design note §6). The four profiles enter the fit as one reference
   anchor with its error shared, the others against it. That carries the same information as every
   pair once. The reference does not matter: the Voyager 2 egress as reference changed delivered
   temperatures by 0.2 to 0.9 K RMS on layer means (SPEC_21 check 5, accepted on materiality).
5. **Scales are matched** (design note v0.9). The fit compares every profile as layer means between the
   forward wind grid's nodes (121 levels, 0.115 in ln p), with a 0.3 K uncorrelated floor once per
   layer. The forward run takes the wind as linear in ln p between nodes, so nothing the wind does can
   act below that scale. Any row or constraint must see the wind as the forward run does (the lesson of
   SPEC_21 v0.4, where stability rows inside one grid interval stalled the fit). The delivered profile
   itself keeps the anchor's full resolution; only the fit's comparison is averaged.
6. **The equator.** The balance ties shear to the curvature of temperature there, not to its gradient.
   The prior is stated in temperature (σ_T 2 K at 1 bar growing as `(1 bar / p)^(1/2)`, capped at
   15 K; Matérn 5/2; 5 deg in latitude with a deformation-radius floor, 7 to 9.3 deg in the equatorial
   stratosphere; one scale height in ln p). Any structure placed near the equator by hand implies
   shear through its curvature.
7. **The 3.0 S inversion** (28 K between 20 and 11 mbar, Lindal Fig. 6 as drawn). The author is
   skeptical of it. Artifact or real: Cassini will tell. The manuscript is general and names no
   dataset's features.
8. **The fit already computes a linear leave-one-out** for each radio profile and each IRIS level
   (SPEC_21 acceptance 3), and a full posterior covariance.
9. **Other standing rules.** The lean rule (no key unless code reads it; nothing accepts only one
   kind of source or one file name). Lindal's registered files untouched. Absolute profiles first in
   every figure set, with both hydrogen adiabats, `c_p` from composition. Sections with zonal wind as
   dashed contours, no hatching. Latitudes planetographic, planetocentric in parentheses. The author's
   prose rule: no dashes as parentheticals.

## 2. Ruling 1: the product must be balanced

**The draft breaks balance by design.** Under the target gauge (§1 item 1) each latitude gets its own
weighted mean of the anchors' transfers, with weights that vary in latitude and pressure. The
delivered `(∂ ln T/∂φ)_p` then gains a term the wind does not hold: the weights' latitude derivative
times the anchors' disagreement. Heights integrated column by column inherit it, so the isobars'
height across latitude no longer satisfies the gradient wind, and the density does not either. Check 4
measures the departure afterwards and accepts it under materiality. The author's requirement is that
temperature, pressure and wind are balanced in the final profile. That is a property of the
construction, not a check.

**The equator is where it does most harm.** With representativeness tapered to zero at the anchor,
the 3.0 S inversion takes nearly full weight at 3 S (note 3), and the weights spread 28 K over a few
degrees, exactly where balance turns curvature into shear (§1 item 6). The implied shear would be
large, and check 4 would either fail or pass only because the wind's posterior sd is wide there.

**The balanced alternative.**
1. **The common level is balanced already.** Eq. A29/A30 adds an anchor constant `C(p)` on each
   isobar. A constant in latitude changes no gradient, so blending every anchor into one `C(p)` per
   level keeps the field exactly balanced. The draft's objection to the centroid gauge is that no
   anchor dominates near its own latitude. After hypothesis 4, little latitude structure is left for
   local domination to supply: the fit used all four profiles to shape the shear, and every profile
   is already within its error (§1 item 3).
2. **Put `C(p)` into the fit's state.** A latitude-independent offset per level in ln T, on the
   forward wind grid's levels or a basis no finer than them (§1 item 5), smooth in ln p, with a broad
   prior so the data set it. Every radio profile, the reference included, then enters as an
   observation with its own error; the reference stops being special. The delivered product is the
   fit's posterior mean, and temperature, pressure, density and wind are consistent by construction.
3. **What falls away:** the target gauge rule, the path-integral transfer variance (§1 item 2), the
   full-covariance blend as a separate estimator (§1 item 4; the posterior is Eq. A32), check 5, the
   reference swap, and the centroid rule as a kept alternative.
4. **If a delivered profile misses an observation beyond its error,** the fix is in the fit's budget
   or prior, after a report. If local correction is still wanted, it is a balanced increment: a smooth
   temperature correction `δ(φ, p)` on isobars with its shear `(1/w) ∂δ/∂φ` added to the wind, so the
   two stay consistent. Never an unbalanced weighted mean.

**What Step 0 must answer under this design.**
1. How `C(p)` enters the state and the prior; its basis; whether it is identifiable from the four
   profiles alone and how IRIS bears on it (IRIS's systematic part is long-correlated in latitude and
   could alias into `C`).
2. Whether the transfer is additive in ln T to the accuracy needed (the kernel and `balance_weight`
   may depend on the base temperature); a few-kelvin `C` should be well within linearization.
3. The stability constraint (SPEC_21 §1 item 1b) is stated relative to the source anchor's own excess.
   With `C` in the state the source is the blended level; say what the constraint compares against.
4. How the run receives `C(p)` and the wind together, so the forward model delivers the posterior mean
   with hydrostatic heights and density.
5. Cost: one more refit of hypothesis 4 with the larger state. Lindal's single-anchor runs must come
   out the same when `C` is held at his anchor (regression check 1 stays).

## 3. Ruling 2: reproduce the data by design; leave-one-out is a calibration

**The author's position, which I share.** All data are used, so the product should reproduce every
observation within its error by design. What cannot be known directly is the model's error where no
anchor or nearby data constrain it. Leave-one-out estimates that, but it is not the modeling process
and not "the real test."

1. **Check 2 becomes the primary test.** Each delivered profile against its observation, on layer
   means, within measurement error plus `σ_rep` (§4). Under the draft's target gauge this check is
   nearly empty: with zero transfer and representativeness variance at the anchor, the anchor
   reproduces itself. Under §2 it tests something. It needs a statistical pass criterion, a chi-square
   per profile or the fraction of layers within 2 sd, because "within error at every layer" over 121
   layers and four profiles fails by chance.
2. **Leave-one-out calibrates the posterior.** The fit's posterior sd is the model's own estimate of
   its error away from data; leave-one-out checks whether that sd is honest. Report the leave-one-out
   misses against the posterior sd at the left-out latitude, not against a bound.
3. **Use the fit's linear leave-one-out** (§1 item 8), not four nonlinear refits. Refit only where the
   linear prediction is doubtful; 3.0 S is the likely case, since leaving it out returns the equator to
   the prior. The Lindal-out case is SPEC_21 check 5 already.
4. **Weight it accordingly.** Four profiles give four numbers: enough to show the posterior is badly
   overconfident, not to measure the error. Keep the machinery; leave-one-out becomes a strong test
   with Cassini's radio profiles and CIRS.

## 4. For the author to rule: where representativeness lives

This is the fork under both rulings. In the fit, `σ_rep` is a single profile's departure from the
zonal mean: the anchor's waves and layering are noise. In the draft (§1 item 3), `σ_rep² (1 - ρ)`
makes the same structure signal at the anchor's latitude. The two cannot both hold.

**Recommendation:** the mean is the balanced zonal state; the anchors' layering is spread for the Monte
Carlo, with `σ_rep` as in the fit, not tapered. "Reproduce within error" then means within measurement
error plus `σ_rep`. The 3.0 S inversion appears in the mean only as far as balance carries it, which
hypothesis 4 already does.

**A related question, also the author's:** the delivered profile keeps the reference anchor's
sub-grid detail (§1 item 5). With `C(p)` blended on the wind grid, the detail below the grid's scale
is still the reference anchor's, at every latitude. Options: keep it (current behavior, regression
unchanged; the reference matters only below the grid scale, and its size is reported); remove it
(the mean is smooth at the wind grid's resolution, detail goes to spread); or take it from the nearest
anchor (unbalanced at sub-grid scale; not recommended). Default until ruled: keep it and report its
size against materiality.

## 5. Other points in the draft

1. **§1 item 1, "the order the author set on 30 October".** I cannot confirm this from my record.
   Cite the source; if the author did say to let an optimal interpolation handle what a balanced wind
   cannot, §2 item 4 is the balanced form of it.
2. **§3, "the budget scales every term alike, so it moves the variance, not the weights."** Not so:
   the posterior transfer terms do not scale like the measurement terms, so the weights move. Moot
   under §2.
3. **The centroid rule kept "as the other value of the rule"** is a key for an old behavior. Under §2
   neither rule remains.
4. **Matérn 3/2 for representativeness against 5/2 for the prior.** Harmless; say why they differ, or
   drop the latitude correlation under §4.
5. **Note 3, the 3.0 S inversion "will dominate."** Fine in a spec, but it conflicts with the author's
   skepticism and with representativeness as spread. Rewrite after §4 is ruled.
6. **Note 2, the manuscript.** Simpler under §2: §B6.4 and the Eq. A31 paragraph become "the common
   level is estimated with the wind." Goes to the next manuscript pass, not Draft 9.3 unless the author
   says so.
7. **Keep as drafted:** regression check 1; `casspian-section` with M anchors; the density figure;
   the lapse rate against both adiabats; the run variance as a diagnostic only; the figure rules.

## 6. What v0.2 should contain

1. §0 and §1 rewritten: the product is the fit's posterior with `C(p)` in the state; balanced by
   construction; the balanced increment (§2 item 4) named as the only permitted local correction.
2. §1 representativeness per the author's ruling on §4.
3. Acceptance: check 1 unchanged; check 2 primary with a statistical criterion; check 3 as the
   linear leave-one-out against the posterior sd, refits only where doubtful; check 4 kept only as an
   algorithm check (balance residual at round-off); check 5 removed; check 6 and the figures kept.
4. Step 0 per §2's list.
5. A revision history entry citing this review.

## 7. Message for the coding agent

None yet. SPEC_22 goes to the coding agent at v0.2, after the author rules on §4.
