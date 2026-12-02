# REVIEW 22, Step 1. The blended product

Reviewing agent, 1 December 2026. Report: `reports/REPORT_22_step1.md` (12 November), with
`reports/step22_1/acceptance.log`, `check_flat.log` and the six figures. Specification:
`docs/specs/SPEC_22_Blended_Product.md` v0.4.

**Not yet accepted. One measurement first (§3), then the rulings of §4. The author's rulings of
1 December are in §6.** Everything was built, the
tables match the log, and I read all six figures. Five of seven bounded checks pass. The two that fail
are honest failures with one likely cause, and that cause is in the forward model's numerics, not in
the product's design. It is at the materiality bound at the equator, so it is measured before it is
accepted or fixed.

Names. The report follows the author's usage: "hypothesis" is the initial wind only, and the fitted
winds are named by their fit (`voyager_fit_2`). This review does the same, and so will the documents
from here on. SPEC_19 to SPEC_22 call `voyager_fit_1` and `voyager_fit_2` hypotheses 3 and 4.

## 1. What passes, and what it shows

- **Lindal's files and answer are unchanged,** and the fit's rerun reproduces the committed wind with
  a difference of 0 in every variable.
- **The level offset behaves as designed.** It arrives as the same number of kelvin at every latitude
  (spread 0.034 K over 71 latitudes), and its own part of closure holds to 0.043 K.
- **The section is balanced with the wind** to 2 to 10 percent of the step between neighboring
  latitudes, the accuracy of the linear operator against a run.
- **The product reproduces every profile within its measurement error alone:** ratios 0.10 to 0.39
  without `σ_rep`.
- **Leave-one-out is as Step 0 found:** 0 to 3 K at 290 mbar and deeper, 3 to 13 K at 30 mbar and above,
  no miss over the posterior sd.
- **The spread.** The residuals' vertical correlation matches `σ_rep`'s form and length (0.96, 0.86,
  0.58, 0.16 against 0.94, 0.81, 0.53, 0.17). Their amplitude above 100 mbar is a quarter to a half of
  `σ_rep`. Density spread at fixed altitude is 1.7 percent at 100 mbar either way, and between 5 and 15
  percent at 0.3 mbar.
- **Heights.** The offset moves the reference's heights by +510 m at 10 mbar, -478 m at 1 mbar and
  -1774 m at 0.2 mbar. That is what a temperature offset of 1 to 3 K must do, and it is reported, not a
  fault.

## 2. The two failures, and what I think they are

**Closure (acceptance 2): 0.45, 0.54 and 1.48 K at the three targets, against 0.1 K.** The report's
separation is convincing: the offset is not the cause, and neither is the smoothing. The same profile
run from 153 levels and from Lindal's 66 differs by up to 1.47 K on layer means at 3.0 S near 6 mbar.

- **The likely cause is truncation in the forward run's vertical.** A run works on its anchor's
  levels. Lindal's table is spaced 0.23 in `ln p` above 10 mbar, twice the wind grid's 0.115, so a run
  from his table cannot see the wind's structure at the scale the fit writes it. The pressure identity
  improves with the anchor's level count: 4.5e-3 from 66 levels, 2.7e-3 from 153, 5e-4 from 345 to
  392.
- **Neither 66 nor 153 levels is shown to be converged.** From 66 to 153 the identity improves by a
  factor of 1.7 only. The product may still carry part of this error.
- **It reaches the fit.** The Lindal-referenced fit linearizes about 66-level runs, so `voyager_fit_2`
  carries this error in its radio rows: up to about 1.5 to 2 K at 3.0 S between 15 and 5 mbar. That is
  inside the errors there (5 to 10 K), but it is above 1 K, and it is at the equator.

**The reference swap (acceptance 4): 2.02 K at 3.0 S, the other three within 0.63 K.** The swap fit
runs from 392 levels and the Lindal fit from 66, and the two products differ exactly where the level
dependence is largest (3.0 S, 100 to 1 mbar). I expect most of this failure to be the same cause. The
report rightly does not claim it.

**Why this is not accepted under materiality as it stands.** The author's rule accepts small changes
unless they point to an error in the code or the physics. This one is a numerical dependence of the
answer on how an input is tabulated, it reaches 1.5 to 2 K, and it sits where the probe may go. It
may also be nearly free to remove, since the product's reference is a spline that can be tabulated as
finely as needed. So it is measured first.

## 3. The measurement asked for (Step 1b)

No change to the forward model or the fit. Runs of minutes each.

1. **The product's reference at finer tabulations:** 4 and 8 points per layer beside the present 2
   (about 305 and 609 levels beside 153). The product's runs to 3.0 S and 74.2 S from each. Report the
   layer-mean differences between successive tabulations and the pressure identity, so the converged
   answer and the error of the 153-level run are known.
2. **Lindal's own profile, not smoothed and without the offset, tabulated at 4 points per layer** by
   the interpolation his kind T already implies between rows. One run to 3.0 S, against the 66-level
   run. This isolates the error in `voyager_fit_2`'s operator from the smoothing.
3. **With the converged product at 3.0 S,** acceptance 2 and acceptance 4 recomputed there, to see how
   much of each failure remains.

The tool's points per layer becomes an argument, with the present value as its default.

## 4. Rulings

On the report's six points:

1. **Closure.** Check 2a is not the closure the specification meant; check 2 is, and it stays failed
   until Step 1b. The level dependence is looked into to the extent of §3 and no further for now.
2. **The reference swap** is held at 3.0 S until Step 1b. The other three latitudes pass.
3. **Superadiabatic layers.** Nothing is done in SPEC_22, and it is not dropped:
   - The product's reference has none. Its smallest margin fell from 0.0168 to 0.0076 near 840 mbar,
     because the offset warms upward there.
   - The section has 104 points against the normal adiabat, all north of 45 N between 724 and 1184
     mbar, by up to 0.0166 in `κ - d ln T / d ln p`, about 5 percent. Half were already in the
     Lindal-only section. No radio profile lies there, and the fit's stability constraint acts only at
     its targets.
   - The author's rule is that a nonphysical state is fixed at its source. The source is that the
     constraint covers the targets and not the field. **Carried to the next fit as a requirement:** the
     stability constraint applies at every latitude the product delivers.
   - The swap's derived reference has a layer at 1122 to 1259 mbar that appears with the smoothing, at
     the profile's lower end. A comment: it is the check's product, not the delivered one.
4. **What is committed.** The two level files and the swap's wind, as products of the fit. The derived
   references are not committed: `casspian-level-reference` regenerates them in seconds from committed
   files, and the repository holds what cannot be recreated.
5. **The smoothed-only runs and section** stay in the acceptance script, built when it runs. Their run
   directories are not committed.
6. **The wind figure** is kept. The author asked for it.

Further:

7. **The 12 mbar bump in `Λ` is the 3.0 S profile's.** With every profile `Λ` peaks at +1.8 K near 12
   mbar; without 3.0 S the peak is gone (about +0.5 K); without either southern profile it stays. I
   told the author on 12 November that the bump was probably not that profile's. That was wrong. The
   offset has no prior and the equatorial shear has one, so the fit puts part of the inversion in the
   level. The effect is about 1.4 K added to the mean at every latitude near 12 mbar, under a third of
   the offset's sd there. **For the author to rule** (§5).
8. **Without Lindal's own data,** the other three profiles put the zonal mean at his latitude up to
   10 K warmer near 12 mbar and 9 K colder near 1.5 mbar, with a posterior sd of 17 K. Four profiles
   do not agree on the stratosphere's level to better than that.
9. **The factor of 1e4 standing for a flat prior** in the reference's leave-out is accepted: the
   withheld offset moves by under 0.1 K for a factor of ten either way.
10. **The optional argument added to `hydrostatic_height`** is accepted; Lindal's registered files are
    unchanged by md5.

## 5. For the author

1. **Go for Step 1b?** I recommend it. It is an hour's work and decides both failures.
2. **After Step 1b, most likely:** the product's tabulation is set where the answer has converged,
   which costs nothing. Whether the fit is made again from finely tabulated anchors, as a new fitted
   wind, depends on the size found in §3 item 2. A general rule would follow either way: an anchor
   is tabulated no coarser than the wind grid before a run uses it.
3. **The 3.0 S inversion in the level offset** (ruling 7). Leave it, or enlarge that profile's error
   where the inversion sits? I recommend leaving it: 1.4 K at one level, well inside its uncertainty,
   and a larger error for one feature of one profile is a rule for one dataset. Cassini decides it.

## 6. Ruled by the author, 1 December

1. **Step 1b goes ahead** (§3).
2. **The 3.0 S inversion in the level offset is left as it is,** at least for now. There is no prior
   reason to change that profile's error where the inversion sits.
3. **An unstable delivered profile is adjusted, consistently with the wind.** This replaces ruling 3
   of §4, which only carried the matter forward. As ruled:
   - **The criterion is the dry adiabat for normal hydrogen,** heat capacity from composition, held
     strictly: nothing may exceed it, observed or not. The equilibrium adiabat is not used: conversion
     is slow beside convection, and Lindal's own measured profile exceeds it from 467 to 1250 mbar.
   - **No observation is contradicted.** Lindal's profile is 6 to 7 percent below the normal adiabat
     between 1.3 and 0.7 bar, as he states. The one observed layer over it, in our trace of the
     Voyager 2 egress near 840 mbar, amounts to about 0.4 K and is tracing noise. The 104 points north
     of 45 N are made by the fitted wind, not observed.
   - **Stability is a property of the wind, set where the wind is built.** The fit's one-sided
     stability rows apply at every latitude the product delivers, not only at the targets. Temperature
     and shear are then solved together and stay balanced.
   - **The rows act on the shear only.** The level offset is read off after the solve, as now. It has
     no prior, so it must not be the cheap way to stabilize a layer at a few latitudes.
   - **Every wind goes through it.** A hypothesis built by hand is stabilized by the same solver with
     no observations: the prior mean is the given wind and the only rows are the stability rows. The
     result is a new wind file beside the original.
   - **The model never adjusts, and always reports:** every run states its smallest stability margin
     and flags any superadiabatic layer.
   - **Not done:** no enthalpy conservation and no mixing of momentum or composition. It is an
     adjustment to neutral that keeps thermal wind balance, not a convective scheme.
4. **Lindal on the lapse rate,** for the record: he reads the region below about 0.5 bar as convective,
   and attributes the 6 percent shortfall from the normal adiabat to ammonia condensing and to ortho
   hydrogen converting to para on the ammonia crystals, citing Massie and Hunten (1982) for a
   reduction of the adiabatic lapse rate of up to 10 percent in the aerosol layers. So the true
   neutral lapse rate there may lie below the normal adiabat. A reduction of that kind is a candidate
   input for the Monte Carlo; none is added now.

**When.** If Step 1b shows the fit should be made again from finely tabulated anchors, both changes go
into that one refit, as Step 2 of SPEC_22. Otherwise the stability rows go into SPEC_23's refit. Step
1b sizes the change first (item 4 of the message).

## 7. Message for the coding agent

> REVIEW_22_step1: Step 1 is built and five of seven checks pass; closure and the swap at 3.0 S are held
> for one measurement, Step 1b, which has the author's go. No change to the forward model or the fit.
> (1) Give `casspian-level-reference` a points-per-layer argument, default 2. Tabulate the product's
> reference at 4 and 8 points per layer; run the product to 3.0 S and 74.2 S from each; report
> layer-mean differences between successive tabulations and the pressure identity. (2) Tabulate
> Lindal's own profile, not smoothed and without the offset, at 4 points per layer by the interpolation
> his kind T implies; run to 3.0 S; compare with the 66-level run. (3) With the converged product at
> 3.0 S, recompute acceptance 2 and 4 there. (4) Size, without building it, the stability change the
> author has ruled (review §6 item 3): the fit's stability rows at every latitude of the section,
> strict against the normal hydrogen adiabat, acting on the shear only, with the level offset read off
> afterwards. Report how many rows that is, the cost per pass, and a linear estimate from the existing
> linearization of the wind and temperature change needed to remove the 104 superadiabatic points. Say
> also what it takes to run the solver with no observations on a hand-built wind, and for a forward
> run to report its smallest stability margin. Report as `reports/REPORT_22_step1b.md` and stop. Rulings
> on your six points are in the review's §4, with ruling 3 replaced by §6: the derived references and
> the smoothed-only run directories are not committed; the level files, the swap's wind and the wind
> figure are kept. Nothing is committed yet.
