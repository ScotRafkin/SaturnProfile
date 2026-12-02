# REVIEW 22, Step 0. The blended product, sized before building

Reviewing agent, 12 November 2026. Report: `reports/REPORT_22_preexecution.md`, with
`reports/step22_0/sizing.log` and `linearize_h4.log`, and the two figures. Specification:
`docs/specs/SPEC_22_Blended_Product.md` v0.2, amended to v0.3 by this review.

**Accepted. Step 1 is a short build, on the author's go.** The report's tables match the logs. Nothing
in it points to an error in the code or the physics. Three of my own statements in v0.2 were wrong or
too strong, and the report corrects them (§2).

## 1. What Step 0 found

- **The smoothing is immaterial:** at most 0.20 K to 1 mbar and 0.35 K to 0.2 mbar. Lindal's table is
  coarser than the wind grid above 100 mbar, so there is little to remove.
- **`C(p)` is small where the data are good and not where they are not.** Within 1.0 K from 1.3 bar to
  100 mbar; up to 1.8 K to 10 mbar, 2.7 K to 1 mbar, 2.8 K above. Everywhere under half its posterior
  sd, so nowhere distinguishable from zero. It is kept: it is the posterior mean, and it is what makes
  no profile special.
- **The sub-grid departure** is 0.3 K RMS or less in every decade for every anchor, an order of
  magnitude under `σ_rep` above 100 mbar.
- **The leave-one-out is the finding that matters to the author's yardstick.** A withheld profile is
  predicted from the rest:

  | Withheld | 730 | 290 | 110 | 30 | 10 | 1 mbar | RMS to 1 mbar | over posterior sd |
  |---|---|---|---|---|---|---|---|---|
  | 36.3 N (30.8 N) | +1.3 | +0.1 | -2.4 | -2.9 | -9.6 | +8.2 | 4.9 K | 0.39 |
  | 31.2 S (26.1 S) | -0.0 | -0.3 | -0.2 | +4.2 | -4.0 | +1.2 | 2.1 K | 0.20 |
  | 74.2 S (71.1 S) | -2.8 | +2.4 | +5.5 | +6.9 | +4.3 | +2.9 | 5.5 K | 0.74 |
  | 3.0 S (2.4 S) | -0.8 | -1.7 | +0.8 | -6.4 | +7.2 | -13.2 | 7.3 K | 0.62 |

  At 290 mbar and deeper the misses are 0 to 3 K: the "few kelvin" is met away from data. At 30 mbar
  and above they are 3 to 13 K: it is not, from Voyager data alone. No ratio exceeds 1, so the
  posterior is not overconfident, by four numbers.

## 2. Corrections to my own v0.2

1. **`C` is not about 1 K everywhere.** I expected that from the misfit ratios. It holds below 100
   mbar. Above, the reference's own error is 4 to 17 K and `C` takes a share of it.
2. **The equivalence is not exact.** The fit's shared term is the flat-prior limit of `C` in the
   state, but only to 0.5 K and 1.7 m/s, because the shared term sits on each target's delivered
   pressures and a per-layer `C` on the isobars' labels (the report's §2.2, which accounts for the whole
   difference). Reference independence is therefore a materiality check, not a closure check.
3. **The offset is carried in `T`, not in `ln T`.** With the wind given against pressure, the balance
   moves `T` along an isobar by an amount that does not depend on `T` (the report's item 9; `w` goes
   as `1/T`). So an offset at the reference arrives as the same number of kelvin at every latitude.
   That is the form that is balanced exactly: an offset constant in `ln T` would scale the gradient.
   The review's "a constant in latitude changes no gradient" is true of `T`. The forward run carries
   it correctly without being told; only the fit's linear prediction needs the factor
   `T_reference / T_delivered`.

## 3. Rulings on the report's six points

1. **Step 1 goes ahead as a short build.** `C` above 100 mbar is 1.8 to 2.8 K against a posterior sd of
   2 to 13 K. Reported, not chased.
2. **Option A.** `C` stays integrated out of the solve and is read off after it, with its posterior
   covariance. The wind is hypothesis 4 exactly, there is no breadth key, and nothing is refitted to
   move the answer by 0.5 K. Option B's only gain is exactness below materiality.
3. **The 0.6 percent sensitivity is not looked into.** The movement is along directions the data
   hardly constrain: 0.6 K where the posterior sd is 12 K. It does not arise under option A.
4. **The conserving smoothing,** as proposed: the bottom part layer keeps its full-resolution values;
   the smoothed reference is tabulated on the wind grid's nodes and layer midpoints.
5. **`C` in a level file beside the wind, and a derived reference,** as proposed, with no change to the
   forward model. Four conditions:
   - **No new key.** The level file's name follows from the wind file's.
   - **The derived reference is general:** any reference, nothing named for Lindal. It lives under the
     fit's directory, not under `occul_data/lindal/`.
   - **Its heights are hydrostatic from the tie isobar,** as SPEC_20 ruled for an anchor without its
     own heights. The smoothing moves no node; `C` does change thicknesses, and the report states by
     how much at 10, 1 and 0.2 mbar.
   - **If the reduction refuses a kind T on levels other than a source's own, stop and report** before
     changing it. It is shared with Lindal.
6. **The stability comparison** is against the smoothed reference with `C`, checked after the solve; a
   superadiabatic layer is reported. Today the smallest margin is 0.0110 at 841 mbar, down from 0.0168,
   and no layer is superadiabatic.

## 4. Further rulings for Step 1

1. **The twelve stale runs are rebuilt first,** at the committed wind. SPEC_21's figures are not
   regenerated: the refit changed delivered temperature by at most 0.75 K to 1 mbar, and SPEC_22's
   figures supersede them.
2. **The fit writes the level file at the end of its run.** For `voyager_fit_2` the fit is run once
   more, and its wind must come out equal in value to the committed one. No projection mode in the
   tool.
3. **Acceptance 4, the reference swap, is judged by materiality:** under about 1 K on layer means to
   1 mbar, the values above reported. The swap fit's wind is committed as Step 1 writes it.
4. **Closure (acceptance 2)** uses the fit's prediction with the factor `T_reference / T_delivered` on
   `C`.
5. **The leave-out of the reference** goes into the solver, as proposed: every later dataset will want
   it. No nonlinear refit for 36.3 N or 3.0 S withheld; a tenth of the miss does not change what the
   four numbers say.
6. **One figure added: which profile sets `C`.** `C(p)` with each profile left out in turn, four curves
   on the full `C`. `C` has a bump of +1.8 K near 12 mbar, the level of the 3.0 S inversion. If that
   profile makes it, a feature the author doubts is adding nearly 2 K to the mean at every latitude,
   and he should see that.
7. **Section figures follow the coding agent's standing rule** (handoff of 11 November, §6): the zonal
   wind shaded under labeled temperature contours, no hatching, no IRIS points. SPEC_22 is amended to
   match.
8. **The budget's generosity is restated:** the overall ratio is 0.21 after the refit, so stated
   uncertainties are about 2.2 times the misfits in sd, not 2.5 to 3.

## 5. Naming (author, 12 November, after this review)

`C(p)` is renamed **the level offset, `Λ(p)`**, in kelvin: kind C is composition, and the manuscript's
𝒞 is the anchor constant. Its file is `<fit name>_level.nc`, with `level_offset_K` and its sd. It is a
product of the fit, committed with it, and not a kind: one tool reads it and the forward model never
does. SPEC_22 v0.4 uses the new name throughout; this review keeps `C` above, as the report does.

## 6. Message for the coding agent

> REVIEW_22_step0 accepts Step 0; SPEC_22 is at v0.4. Naming first: what the Step 0 report calls
> `C(p)` is now the level offset, `Λ(p)`, in kelvin; in files it is `level_offset_K` in
> `<fit name>_level.nc`. Do not call it `C` in code, files or reports (kind C is composition). On the
> author's go, Step 1: (1) rebuild the twelve stale hypothesis 4 runs at the committed wind first;
> (2) option A: `casspian-wind-fit` writes the level offset by layer with its posterior sd to the
> level file, no new key and no new kind, and `voyager_fit_2` is run once more with its wind equal in
> value to the committed one; (3) the conserving smoothing and the derived reference as you proposed,
> general, under the fit's directory, heights hydrostatic from the tie isobar; if the reduction
> refuses kind T on new levels, stop and report; (4) the product's four runs and section; (5) the swap
> refit and its product for acceptance 4, judged at about 1 K on layer means; (6) the reports of
> acceptance 6 and the figures of acceptance 7, with the offset leaving out each profile in turn.
> Section figures by your standing rule. Stop and report at the end; nothing is committed before the
> review. Lindal's files untouched.
