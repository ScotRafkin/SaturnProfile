# SPEC 22. The blended product

Version 1.0, 2 December 2026. Author of record: S. Rafkin. **Status: closed, 2 December 2026. Steps 0 to 2c accepted
(REVIEW_22_step0 to REVIEW_22_step2c). The product of `voyager_fit_3`, read with the spline, is the
delivered answer for the Voyager epoch, with the one exception of §3b.**
Depends on SPEC_04 (the estimate), SPEC_20 (the Voyager anchors, `casspian-section`), SPEC_21
(hypothesis 4, `voyager_fit_2`) and `docs/CASSPIAN_Wind_Estimation_Design_Note_2026-11-05.md` v0.9.
Rests on `reports/REVIEW_22_draft_v01.md`, `reports/REVIEW_22_draft_v01_response.md` and
`reports/REVIEW_22_rulings_response.md`, which hold the reasoning; this file holds the result.

## 0. Purpose

The single answer for the Voyager epoch, and what it is.

- **The product is the fit's posterior:** the estimated wind and one level offset `Λ(p)`, estimated
  together from every observation. No profile is special.
- **It is balanced by construction.** Temperature, pressure, density and wind are consistent at every
  latitude, as a property of how the field is built and not as a check passed afterwards.
- **The mean is the zonal, balanced state.** What a zonal balanced model cannot hold (waves, layering,
  structure in longitude and time) is spread, described by `σ_rep` and sampled by the Monte Carlo. The
  product reproduces each observation within its measurement error plus `σ_rep`.
- **Leave-one-out calibrates** the posterior's own error away from data. It is not the modeling
  process and not a pass test.

Not here: cloud winds and a free reference wind (SPEC_23), time, Pioneer 11, the Monte Carlo. Protocol
as SPEC_04 §0. No regression: Lindal's registered files are untouched and his single-anchor runs come
out the same. Reports, reviews and figures go to disk under `reports/`.

## 1. The product

1. **The level offset `Λ(p)`,** in kelvin (written `C(p)` in the Step 0 report and the reviews of
   12 November; renamed because kind C is composition and the manuscript's 𝒞 is the anchor constant).
   An offset at the reference, one value per layer of the forward wind
   grid, that takes the reference to the zonal mean. Every radio profile, the reference included, bears
   on it with its own error.
   - **It is carried in `T`.** With the wind given against pressure, the balance moves `T` along an
     isobar by an amount that does not depend on `T`. So `Λ` arrives as the same number of kelvin at
     every latitude, and the field stays balanced with the same wind exactly. The forward run does
     this by its own physics.
   - **It is read off after the solve** (REVIEW_22_step0 ruling 2). The fit's shared reference term is
     `Λ` integrated out with a flat prior. After the final solve the fit computes `Λ` by layer, with its
     posterior covariance, from the same factors. The wind is hypothesis 4 exactly, and there is no
     breadth to set. The fit's rows are in `ln T`, so in its linear prediction `Λ` enters each profile
     as `Λ / T` at that profile's own delivered temperature.
   - **The product does not depend on the reference, to within materiality.** Another reference is
     another way of writing the same common level, up to the fit's discretization (0.5 K, 1.7 m/s;
     REPORT_22_preexecution §2.2).
2. **The reference is smoothed to the wind grid in the product.** The product carries the reference's
   layer means of `T` in `ln p` on the forward wind grid's layers, reconstructed as a continuous
   profile. Its detail below that scale goes to spread (item 5).
   - The reconstruction must keep each layer's mean `T` in `ln p` while staying continuous, so that
     layer thicknesses, the heights at the nodes and the anchor's radius tie do not move. Either a
     reconstruction solved to conserve the layer means, or a simpler one with its thickness error and
     radius tie shift reported against materiality. Step 0 proposes which.
   - **Ruled (REVIEW_22_step0):** the conserving reconstruction, the cubic spline through the
     cumulative integral of `T` in `ln p` at the layers' edges, differentiated. A part layer at the
     profile's end keeps its full-resolution values. The smoothed reference is tabulated on the wind
     grid's nodes and layer midpoints.
   - Single-anchor runs keep full resolution. Nothing registered changes.
3. **No unbalanced correction.** If the product misses an observation beyond its error, the fix is in
   the fit's budget or prior, after a report. A local correction, if ever wanted, is a balanced
   increment: a smooth `δ(φ, p)` on isobars with its shear `(1/w) ∂δ/∂φ` added to the wind. Not in this
   specification.
4. **Representativeness is spread, untapered.** `σ_rep(p)` is as in the fit (SPEC_21 §2), the same at
   an anchor's latitude as away from it. It has two roles, which are not the same draw:
   - as observation error in the fit, it sets the uncertainty of the zonal mean;
   - as spread, it is what a probe meets about that mean. The density spread reported here (§3
     acceptance 6) is this second role.
5. **The sub-grid part of the spread.** The detail below the wind grid's scale holds real waves of
   short vertical wavelength as well as tracing and interpolation noise, and the Voyager data cannot
   separate them. That part of the spread is not constrained by the Voyager data: it is an assumption
   for the Monte Carlo until Cassini.
6. **The Monte Carlo.** `Λ` is rebuilt per member with the wind (design note §9), so its error is in
   the ensemble without a separate draw. If the posterior is ever sampled directly, `Λ` and the wind
   are drawn jointly: the level error trades against the shear on every path.
7. **How a run receives `Λ`** (REVIEW_22_step0 ruling 5). The fit writes `Λ(p)` by layer with its
   posterior sd to a level file beside the wind, `<fit name>_level.nc`, with `level_offset_K` and its
   sd, and no new key. It is a product of the fit and is committed with it, as the wind file is. It
   is not a kind and has no schema: one tool reads it, and the forward model never does (author, 12
   November). A kind for the fit's products is for the Monte Carlo specification to decide. A derived
   reference is built from it: the reference smoothed (item 2) with `Λ` added, as kind T, then through
   the existing reduction to kind N, under the fit's directory. Its heights are hydrostatic from the
   tie isobar, as SPEC_20 ruled for an anchor without its own. The product's runs and the section name
   that file as their anchor. The forward model does not change. The tool is general: any reference.
8. **Stability** (author, 1 December; REVIEW_22_step1 §6). An unstable delivered profile is adjusted,
   consistently with the wind.
   - The criterion is the dry adiabat for normal hydrogen, heat capacity from composition, held
     strictly: nothing may exceed it, observed or not.
   - Strict is on the layers of the wind grid, the product's resolution (author, 1 December;
     REVIEW_22_step2_stop §3). The margin between delivered levels is reported by every run.
   - Stability is a property of the wind. The fit's one-sided stability rows apply at every latitude
     the product delivers, and act on the shear only; `Λ` is read off after the solve, as in item 1.
   - A wind built by hand is stabilized by the same solver with no observations, its prior mean the
     given wind, and written as a new wind file beside the original.
   - The model never adjusts. Every run reports its smallest stability margin and flags any
     superadiabatic layer.
   - No enthalpy conservation and no mixing of momentum or composition: an adjustment to neutral that
     keeps thermal wind balance, not a convective scheme.
   - Until Step 2 builds this, the comparison is against the smoothed reference with `Λ`, checked
     after the solve, and a superadiabatic layer is reported.
9. **The section tool** stays a one-reference tool. It does not take M anchors.

Every amplitude, length and form is an input with its basis in a comment. No key unless code reads it.
Nothing accepts only one kind of source or one file name.

## 2. Step 0: sizing, before anything is built

`reports/REPORT_22_preexecution.md`. No code changes to the model or the fit; numbers come from the
existing `voyager_fit_2` solution. **Done and accepted (REVIEW_22_step0); its rulings are in §1 and §3.**

**Sized from the existing fit.**
1. **`Λ(p)`** as the posterior mean of the reference's error, with its posterior sd, by layer; its
   size at 730, 290, 110, 30, 10 and 1 mbar; and that the wind does not move (the equivalence of §1
   item 1, shown, not assumed).
2. **The smoothing's effect:** the product against the full-resolution delivered profile at the four
   Voyager latitudes, by level.
3. **Each anchor's sub-grid departure,** as a size: one number per anchor per decade of pressure. With
   it, Lindal's actual sampling in `ln p` against the grid's 0.115, and how his kind T is interpolated
   between rows.

**Proposed.**
4. **The smoothing operator** (§1 item 2): conserving, or simple with its errors stated.
5. **How `Λ` enters the state and the prior:** the breadth of its prior, such that halving or doubling
   it changes `Λ` by less than 0.1 K.
6. **How a run receives `Λ` with the wind,** so the forward model delivers the posterior mean with
   hydrostatic heights and density; where `Λ` is stored; what keys change.
7. **The stability constraint** (SPEC_21 §1 item 1b): what it compares against, now that the source
   is the smoothed reference plus `Λ`.

**Stated.**
8. That no IRIS row sees `Λ` (IRIS enters as gradients on isobars).
9. That the transfer is additive in `ln T` for a `Λ` of the size found.
10. The vertical correlation `σ_rep` carries as implemented (REVIEW_21_step0 has Matérn 3/2 over 0.5
    scale height), since the density spread at fixed altitude depends on it.
11. That each anchor's measurement error in the fit is what SPEC_21 wrote at ingest.
12. The fit's linear leave-one-out with `Λ` in the state: what it needs, and whether 3.0 S left out is
    within the linear range.
13. Anything that blocks.

**After Step 0.** The smoothing moves the mean by at most 0.35 K. `Λ` is within 1.0 K to 100 mbar and
reaches 2.8 K above, everywhere under half its posterior sd. Step 1 is a short build.

## 3. Step 1

**Deliverables.**
1. **The twelve hypothesis 4 runs under `forward/` rebuilt** at the committed wind, first. They date
   from before the layer averaging (REPORT_22_preexecution §1.2).
2. **The level file.** `casspian-wind-fit` writes `Λ(p)` at the end of its run (§1 items 1 and 7).
   `voyager_fit_2` is run once more; its wind comes out equal in value to the committed one.
3. **The derived reference:** the smoothing and `Λ` (§1 items 2 and 7). If the reduction refuses a
   kind T on levels other than a source's own, stop and report before changing it.
4. **The product:** runs at 36.3 N, 31.2 S, 74.2 S and 3.0 S (planetographic, as SPEC_20 labels
   them), and the section, 87.5 S to 87.5 N every 2.5 deg.
5. **The swap:** the Voyager 2 egress as reference refitted, its level file, derived reference and
   product, for acceptance 4. Its wind is committed as this step writes it.
6. **A leave-out of the reference in the solver.**

**Acceptance (`tests/step22_1/accept_step22_1.py`, under `reports/step22_1/`).**
1. **Lindal's answer is unchanged.** Every registered Lindal file is unchanged; his full-resolution
   single-anchor runs of hypothesis 4 come out the same.
2. **Closure.** The forward run with the wind and `Λ` delivers the fit's prediction for the same final
   state at each observation, on layer means, to about 0.1 K, the prediction carrying `Λ` as `Λ / T`
   at each profile's delivered temperature. The fit's stopping tolerance does not enter: both sides are
   the same state.
3. **Balance, as an algorithm check.** On the product's section, `(∂ ln T/∂φ)_p` is the wind's (Eq.
   A39) to the kernel's own discretization, and every run holds the pressure identity.
4. **The reference does not matter.** The product with the Voyager 2 egress as reference against the
   product with Lindal's, on layer means to 1 mbar: under about 1 K, by materiality. The values
   above 1 mbar are reported.
5. **The smoothing and the heights:** layer means conserved in the run; the heights of the derived
   reference against the reference's own, with the change `Λ` makes at 10, 1 and 0.2 mbar.
6. **Reported, not bounded.**
   - **Misfit ratios** per profile, with and without `σ_rep`. The ratio is the finding.
   - **Linear leave-one-out,** the reference included: each profile's miss against the posterior sd
     at its latitude. No nonlinear refit. Four numbers: enough to show a badly overconfident
     posterior, not to measure the error.
   - **Which profile sets `Λ`:** `Λ(p)` with each profile left out in turn, on the full `Λ`.
   - **The resolved spectrum of the spread:** each anchor's residual from the fitted state on layer
     means, by pressure and by vertical scale, against `σ_rep`'s amplitude, growth with height and
     vertical correlation. Four samples of what `σ_rep` describes.
   - **The sub-grid departure,** as in Step 0, with §1 item 5's statement beside it.
   - **The density spread aloft,** at fixed pressure and at fixed altitude, twice: from `σ_rep` with
     its vertical correlation, Matérn 3/2 over half a scale height (near an upper bound, the budget
     being generous) and from the residuals
     (a lower bound, since the fit took some real structure into shear).
7. **For the author, absolute first.**
   - At each of the four latitudes: the observed profile with two bands (measurement error; with
     `σ_rep` added), the product, the full-resolution single-anchor delivery of hypothesis 4, and both
     hydrogen adiabats. Then delivered minus observed at 730, 290, 110, 30, 10 and 1 mbar.
   - `Λ(p)` with its posterior sd, and with each profile left out.
   - The product's section: labeled temperature contours on log pressure over the zonal wind shaded,
     the five profile latitudes marked, no hatching, no IRIS points (the coding agent's standing
     rule). Its difference from the Lindal-only section of hypothesis 4 on one diverging scale.
   - The lapse rate of the section against both adiabats, any superadiabatic region flagged.
   - Density at 1 bar, 100 mbar and 10 mbar against latitude, the product and Lindal-only.

   Every profile and section is shown to 0.2 mbar, not only to 1 mbar. Latitudes planetographic,
   planetocentric in parentheses.

## 3b. Step 1b and Step 2

**Step 1b** (REVIEW_22_step1 §3 and §7), a measurement with no change to the forward model or the fit:
how a forward run depends on its anchor's tabulation, which is the likely cause of both failed checks
of Step 1, and the size of the stability change of §1 item 8. Report: `reports/REPORT_22_step1b.md`.

**What Step 1b found** (REVIEW_22_step1b). Both failed checks of Step 1 are the forward run's vertical
truncation. A run converges at first order in its anchor's spacing: 0.63, 0.31 and 0.15 K at 3.0 S for
2, 4 and 8 points per layer. `voyager_fit_2` was fitted from Lindal's 66 levels and its operator is off
by 1.2 K at 3.0 S near 6 mbar. The product has 52 layers over the normal adiabat, removable with under
1 m/s of wind.

**Step 2. A fit that sets its own tabulation and delivers a stable field: `voyager_fit_3`.** The
author's two conditions (1 December) govern it: nothing is set to suit the present data. Each setting
below is either a physical tolerance or follows from one, and holds for anchors of any resolution and
any range of pressure.

1. **Tabulation by tolerance, not by a count.**
   - Every anchor a run uses is tabulated at `n` points per layer of the wind grid, over whatever
     layers the anchor covers. The fit's anchors are tabulated unsmoothed, their own rows kept, linear
     in `ln T` against `ln p` between rows. The product's reference is the smoothed one. All are
     derived under the fit's directory. No registered file changes.
   - `n` is not given. It is found: because the run converges at first order, the difference between
     a run at `n` and at `n/2` estimates the error of the run at `n`. `n` is doubled from 2 until that
     difference, on layer means, is within the **truncation tolerance** at every target of the fit.
   - The truncation tolerance is one physical number, 0.2 K, a key of the fit's control file. It
     follows from the success scale (a mean within a few kelvin), not from any dataset. What the data
     decide is `n`: a stronger shear or a wider range asks for more.
   - The fit finds `n` at its first pass and tests it again at its final state, or at each pass. When
     a test fails, `n` is doubled and the passes continue.
   - One `n` serves a fit and its product. The level file records it, and `casspian-level-reference`
     reads it from there; its `--points-per-layer` argument stays as an override for measurements.
   - Every fit reports `n` and the estimated truncation at each target.
2. **Stability rows at every delivered latitude** (§1 item 8), against the normal adiabat, acting on
   the shear, `Λ` read off afterwards.
   - The rows stand at the section's latitudes and the fit's targets. The reference's own latitude
     has none.
   - **The outcome, the same for any input** (author, 1 December; REVIEW_22_step2_stop): no delivered
     layer of the wind grid over the adiabat, and the least stable layer of the delivered field within
     the **stability tolerance** of it, 0.002 in `κ - d ln T / d ln p`. The second says that something
     binds, so the adjustment is no larger than it must be. It is in the fit's stopping rule.
   - How far the other layers move is reported, not bounded. The adjustment is made through a smooth
     wind, so it is smooth: layers near one that binds move with it (up to 0.015 inside the adiabat
     in REPORT_22_step2, about 0.13 K across a layer). v0.6 bounded this, and that was an error.
   - The two hinge keys are each a quarter of the tolerance.
   - A pass is solved by the convex minimization of REPORT_22_step2 §3, the solve then made once at
     its minimum. The repeated solve diverges at a narrow hinge.
   - The report gives, for every pass, the count of layers over the adiabat, the largest excess, the
     least stable layer after the solve, and the rounds between Huber's weights and the settled rows.
3. **Every run reports its stability margin.** Kind `profile` gains two margins, between delivered
   levels and on the layers of the wind grid, and for each the smallest margin, its pressure and the
   count of superadiabatic layers; the section writes the same by latitude (REPORT_22_step2 §5).
4. **The new fit,** `fits/voyager_fit_3/`: the same observations, errors and prior as
   `voyager_fit_2`, which is kept and no longer delivered. Its level file, its derived reference, the
   product's four runs and section.
5. **Not built now:** the stabilization of a hand-built wind. When it is built, the solve is for a
   change on the fit's basis with prior mean zero, added to the given wind on its own grid.

**Acceptance of Step 2.**

1. Lindal's registered files and answer unchanged.
2. `n` found by the rule, and the estimated truncation within 0.2 K at every target at the final
   state.
3. No layer of the wind grid over the normal adiabat anywhere in the product's section or runs, and
   the least stable within 0.002 of it. Any excess between delivered levels stated with its size.
4. Closure at the three targets within 0.1 K (acceptance 2 of Step 1, as written).
5. The reference swap, without a refit of the swap: its existing product tabulated at the same `n`
   against the new product, within about 1 K on layer means to 1 mbar, the values above reported.
6. Reported: the change from `voyager_fit_2` in wind and in delivered temperature (expected about
   1 K at 3.0 S between 30 and 5 mbar, under 0.5 K elsewhere, a few m/s; a change well beyond that is
   reported before anything else is done); each observation group's misfit before and after; `Λ`
   against Step 1's.
7. Figures by the standing rules: absolute profiles first with both adiabats, then the section, then
   the differences. To disk.

Report: `reports/REPORT_22_step2.md`. Nothing is committed before the review.

**Step 2 accepted for the fit** (REVIEW_22_step2; author, 2 December). `voyager_fit_3` is the fitted
wind. Its product is not yet delivered.

**Step 2b,** a measurement with no change to the fit (REVIEW_22_step2 §2 to §4). The delivered
profiles carry a step at every node of the wind grid, up to 2.25 K at 3.0 S between 3 and 30 mbar,
because the wind is linear in `ln p` between nodes and its shear is therefore piecewise constant. The
layer means are right. The step is very probably also the cause of the first-order convergence of
Step 1b.

1. Confirm that the steps in delivered `T` sit at the wind file's nodes and nowhere else, at 3.0 S
   and 31.2 S.
2. One run of the 3.0 S product with a shear continuous in `ln p`: SPEC_07's second interpolant if it
   is still in the code and gives that. If not, state the smallest change that reads the shear as
   linear between layer midpoints, and stop.
3. From that run: the largest step and the margin between delivered levels; the layer means against
   the present product; the tabulation test at 2 against 1, 4 against 2 and 8 against 4.

Report: `reports/REPORT_22_step2b.md`. What is built follows from it. If the layer means hold, the
fix is in the forward model's reading of the wind and only the product is made again.

**Step 2b accepted** (REVIEW_22_step2b). The steps sit at the wind file's nodes and nowhere else
(2.25 K at 3.0 S, 0.62 K at 31.2 S, 0.94 K at 74.2 S). SPEC_07's second interpolant is not in `main`,
so no run was made.

**Step 2c. The wind read with a continuous shear, and the product delivered** (author, 2 December).

1. **The reading.** In `lib/windfield.py` only: the wind in `ln p` is a cubic spline through the wind
   file's node values, latitude read as now. The file's values are returned at the nodes, so every
   layer's mean shear is what the fit set. The end condition is the coding agent's to choose and
   state. It is the construction of §1 item 2 applied to the wind: the node values are the cumulative
   integral of the shear at the layers' edges.
2. **Selected by a key** in the wind's block of a run's control file: the vertical reading, linear or
   spline, default linear. Nothing registered changes and no regression is run. `voyager_fit_3`'s
   product selects the spline. The fit is not rerun.
3. **The 3.0 S product first.** Stop and report if any of these fails:
   - the wind at every node equal to the file's;
   - layer means of delivered `T` within 0.1 K of the linear reading's extrapolated limit (the
     present product is itself 0.14 K from it at 3.0 S; REVIEW_22_step2c_stop);
   - the second difference of (delivered minus reference) between adjacent levels under 0.05 K,
     where the three levels are equally spaced.
4. **The tabulation test** at 3.0 S, 2 against 1, 4 against 2 and 8 against 4: the order of
   convergence, and the count the rule would now choose.
5. **The product made again,** four runs and the section, at the level file's 8 points per layer,
   with Step 2's acceptance 2 to 5 on it. Closure is against the fit's prediction taken to its limit
   (twice its final run at 8 less its final run at 4, on layer means), since the fit ran with the
   linear reading. `voyager_fit_3` is not refitted.
6. **Reported, not bounded:** the margin between delivered levels (count and largest excess; it was
   295 pairs and 0.74); whether the wind between nodes leaves the range of its two node values by
   more than 1 m/s anywhere to 0.2 mbar; the figures of Step 2 remade, the stability figure to
   0.2 mbar.

Report: `reports/REPORT_22_step2c.md`. If its checks pass, the product of `voyager_fit_3` is the
delivered answer for the Voyager epoch. An excess between delivered levels of a size that matters
goes back to the author, whose ruling on "strict" (§1 item 8) was made before the steps were known.

**Step 2c accepted; SPEC_22 closed** (REVIEW_22_step2c; author, 2 December). The steps are gone at
every latitude (0.012 K at most). Closure 0.035 to 0.049 K, the swap about 0.4 K. A run with the
spline converges at second order.

**The one exception, stated with the product.** Five of 5550 layers of the wind grid are over the
normal adiabat, between 57.5 and 70 N near 1.1 to 1.2 bar, by 0.0017 at most (about 0.02 K across a
layer); the 31.2 S run has one, by 0.0003. The fit held those layers for the linear reading, and the
product is read with the spline. Accepted by the author at that size and held for SPEC_23's fit.

**Carried to SPEC_23.** A fit and its product use one reading: the fit runs with the spline from its
first pass, and its stability rows are formed on those runs. The tabulation rule then chooses its own
count (2 at the present shear).

## 4. Notes

1. **Not a tuning step.** What the reports show goes to the status note; changes to the budget wait
   for new data (SPEC_20 note 4).
2. **The 3.0 S inversion** appears in the mean only as far as hypothesis 4's balanced shear carries it.
   Whether it is real stays for Cassini.
3. **The low latitudes aloft.** The spread there is `σ_rep`, capped at 15 K, until Cassini tightens it.
   The two density spreads of acceptance 6 bracket what that means for a probe.
4. **The manuscript follows,** at its next pass: §B6.4 and the Eq. A31 paragraph become "the common
   level is estimated with the wind", and the product is the smoothed zonal mean with its spread.
5. **The budget.** After the refit the overall misfit ratio is 0.21, so the stated uncertainties are
   about 2.2 times the misfits in sd (it was 0.14 before the layer averaging).
6. **Away from data** (REPORT_22_preexecution item 12): a withheld profile is predicted to 0 to 3 K at
   290 mbar and deeper, and to 3 to 13 K at 30 mbar and above.
7. **Materiality throughout.** A change worth under about 1 K in delivered temperature or 5 percent in
   wind at probe levels is a comment. The algorithm checks (acceptance 2 to 4) stay tight because they
   test the tool, not the answer.
8. **The first-order convergence** of a forward run in its anchor's spacing is not diagnosed here.
   The staggering design note of 3 October reads the pressure identity as two discretizations of one
   layer integral, summed from the top, which would give first order. That is a reading, not a
   measurement, and the note stays tabled. **Settled by Step 2c:** the first order was the wind's
   piecewise constant shear. With the spline reading a run converges at second order (ratios 4.00
   and 3.98). The staggering reading was wrong.
9. **Where the fit starts.** The fit starts from the initial hypothesis projected onto its basis,
   which differs from the hypothesis by up to 9.5 m/s below 100 mbar (REPORT_22_step1b §4). The prior
   mean is zero shear. (Corrected 2 December: v0.5 to v1.0 called this the prior mean.)
10. **The wind's vertical reading.** The linear reading stays the default until the next regression,
    when it is switched. Fits from SPEC_23 on run with the spline throughout. SPEC_07 recorded the
    linear reading's steps in October (4.4 K against a dense reference) and was closed without
    adoption before any fitted wind had strong shear.

## 5. Revision history

- v0.1, 11 November 2026: first draft. A weighted mean of the anchors at each target latitude.
- v0.2, 12 November 2026: rewritten after REVIEW_22_draft_v01 and the author's rulings of 12 November.
  The product is the fit's posterior with `C(p)` in the state, balanced by construction; the mean is
  zonal, `σ_rep` untapered as spread; the reference smoothed to the wind grid in the product; Step 0
  sizes `C` and the smoothing first; closure in place of the reproduction test, misfit ratios
  reported; linear leave-one-out as calibration; `C` rebuilt per Monte Carlo member, not drawn
  separately; the resolved residual spectrum and the density spread reported; the target gauge, the
  path transfer variance, the separate Eq. A32 blend and the M-anchor section tool removed.
  Accepted by the author the same day; Step 0 handed to the coding agent.
- v0.3, 12 November 2026: Step 0 accepted (REVIEW_22_step0). `C` read off after the solve, not in the
  state (option A), and carried in `T`; the conserving smoothing; the level file and the derived
  reference; the stale runs rebuilt first; reference independence and the heights by materiality; the
  leave-out figure for `C`; section figures by the coding agent's standing rule; the budget restated.
- v0.4, 12 November 2026: the common level renamed the level offset, `Λ(p)`, in kelvin; its file
  `<fit name>_level.nc` with `level_offset_K`, a product of the fit and not a kind (author).
- v0.5, 1 December 2026: Step 1 reviewed (REVIEW_22_step1), held for Step 1b. §1 item 8, stability as
  ruled by the author: the normal adiabat held strictly, rows at every delivered latitude acting on the
  shear only, hand-built winds through the same solver, the model reporting. §3b added.
- v0.6, 1 December 2026: Step 1b accepted (REVIEW_22_step1b). Step 2 specified to the author's
  rulings of 1 December: tabulation found by a truncation tolerance and not set as a count; stability
  rows at every delivered latitude held to an outcome with a tolerance; a new fitted wind
  `voyager_fit_3`; every run reports its stability margin; the stabilization of a hand-built wind
  deferred.
- v0.7, 1 December 2026: after the stop of REPORT_22_step2 and the author's rulings
  (REVIEW_22_step2_stop). The stability outcome is no layer over the adiabat and the least stable
  within the tolerance; the bound on how far adjusted layers move is withdrawn. Strict is on the
  layers of the wind grid. The convex solve, the 74 latitudes, the two margins and the hinge rule
  as built.
- v0.8, 2 December 2026: Step 2 accepted for the fit (REVIEW_22_step2). Step 2b added: the step at
  the wind grid's nodes in the delivered profiles, measured before the product is delivered.
- v0.9, 2 December 2026: Step 2b accepted (REVIEW_22_step2b). Step 2c: the wind read in `ln p` as a
  cubic spline through its node values, selected by a key, default linear; the product made again.
- v0.10, 2 December 2026: after the stop of REPORT_22_step2c (REVIEW_22_step2c_stop). The spline
  reading accepted; two checks of Step 2c reworded; closure against the fit's prediction at its
  limit; the product at 8 points per layer.
- v1.0, 2 December 2026: Step 2c accepted (REVIEW_22_step2c) and the specification closed. The
  exception on five layers recorded; one reading for a fit and its product carried to SPEC_23.
