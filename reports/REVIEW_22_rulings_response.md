# REVIEW 22: response to the author's rulings of 12 November

12 November 2026. From the reviewing agent, who owns SPEC_22. Follows
`reports/REVIEW_22_draft_v01.md` and `reports/REVIEW_22_draft_v01_response.md`.

## 0. The rulings answered (author, 12 November)

On the response's §5:
1. Zonal mean with untapered `σ_rep` as spread; report the density spread it implies aloft.
2. Smooth the reference's sub-grid detail to the wind grid in the product, with the detail going to
   spread. Single-anchor runs keep full resolution, so regression is unchanged. Report each anchor's
   departure from its layer means as the first spectrum of that spread.
3. Step 0 sizes `C(p)` and the smoothing's effect from the existing fit before anything is built.

Also: check 2 is dropped as a pass test and replaced by a closure check (the forward run delivers the
fit's prediction at each observation to about 0.1 K) plus reported misfit ratios with and without
`σ_rep`. `C`'s posterior error enters the Monte Carlo as one level error shared by every latitude. The
M-anchor section tool goes.

Mostly agreed. Four points need correction or tightening before SPEC_22 v0.2, and the first two matter
most.

## 1. `C`'s error in the Monte Carlo: not a separate draw

As worded, the ruling would count `C`'s error twice.

- **It is already in the ensemble.** Under design note §9 each member perturbs every observation and
  rebuilds its own wind. With `C` in the state, each member rebuilds its own `C` too, so `C`'s
  uncertainty appears without being added.
- **It is not independent of the wind.** The reference's level error trades against the shear
  corrections on every path. If the posterior is ever sampled directly instead, `C` and the wind must
  be drawn jointly.

Proposed wording: `C` is rebuilt per member with the wind, and it is latitude-independent by
construction. For proportion, its error should be about a kelvin, well under the helium term, which is
also shared by every latitude.

## 2. The sub-grid departure is the wrong spectrum

The wind grid is 0.115 in `ln p`, about a ninth of a scale height. What sits below that scale is mostly
not atmosphere:

- **Lindal's table** is sampled at about that spacing, so his "departure" is our interpolation between
  his rows.
- **The traced profiles** carry hand tracing and line width at that scale.

The spread that matters, the kelvins of `σ_rep`, lives at resolved scales and survives the smoothing
untouched. Two things should be reported:

- **The sub-grid departure, as a size only.** One number per anchor per decade of pressure. It shows
  what the smoothing removed.
- **Each anchor's residual from the fitted state on layer means, by pressure and vertical scale.**
  This is the informative spectrum. It is four samples of what `σ_rep` is meant to describe, and it
  tests its amplitude, its growth with height and its vertical correlation.

This bears on the low-latitude worry. The budget is 2.5 to 3 times generous, so a density spread
computed from `σ_rep` is closer to an upper bound. The residuals give a lower bound, because the fit
absorbed some real structure into shear (the 3.0 S inversion). Reporting both brackets the answer.

## 3. Ruling 2 is better than it looks, with one condition

Smoothing plus `C` makes the product independent of the reference by construction, not just to within
0.2 to 0.9 K. A different reference is then only a different way of writing the same common level. That
holds only if `C` is free per layer with no smoothness prior of its own, which is another reason to
leave that prior out. The reference swap then becomes an algorithm check at closure precision.

The spec must define the smoothing operator, which the ruling leaves open:

- **Average `T` in `ln p`, not `ln T`.** This preserves each layer's thickness exactly, so heights at
  the grid nodes and the anchor's radius tie do not move.
- **Keep it continuous.** A piecewise-constant profile would put spikes in the lapse rate. Step 0
  proposes the form, expected to be linear in `ln p` through the layer means.

## 4. Smaller points

- **Density spread needs a coordinate.** At fixed pressure it is just `σ_rep / T`, about 11 percent at
  the 15 K cap. At fixed altitude it accumulates hydrostatically and depends on the vertical
  correlation, so it can be larger. Engineering needs the fixed-altitude number, so both are reported.
- **`σ_rep` has two roles in the Monte Carlo.** As observation error it sets the uncertainty of the
  zonal mean. As spread it is what a probe meets about that mean. The envelope needs both, and they are
  not the same draw. This belongs in the Monte Carlo spec, but SPEC_22's density spread is the second
  role, and the spec will say so.
- **Closure at 0.1 K.** Fine as an algorithm check, on layer means and with `C` included. It only works
  if the fit's own convergence tolerance is tighter than 0.1 K, which has not been checked. Step 0 will
  state it.
- **Misfit ratios with and without `σ_rep`.** Agreed, no change.

## 5. What may happen at Step 0

Step 0 may show that `C` and the smoothing each move the mean by under 1 K. SPEC_22 is then mostly a
definition of what the product is, plus the reports above and a small build. That is the right outcome,
not a disappointment.

## 6. To rule

Accept points 1 and 2 as corrections, so that v0.2 is written on that basis?

## 7. Ruled (author, 12 November)

Points 1 and 2 are accepted as corrections, with three refinements, all in SPEC_22 v0.2:

- **(A) On point 2.** Sub-grid detail includes real waves of short vertical wavelength as well as
  tracing and interpolation noise. Step 0 states Lindal's actual sampling. The spec says the sub-grid
  part of the spread is not constrained by the Voyager data and is an assumption for the Monte Carlo
  until Cassini.
- **(B) The smoothing operator** must keep each layer's mean `T` in `ln p` while staying continuous:
  either a reconstruction solved to conserve layer means, or the thickness error and the anchor radius
  tie shift reported against materiality. Step 0 proposes which.
- **(C) Closure** compares the forward run with the fit's prediction for the same final state, so the
  fit's 0.1 K stopping tolerance does not enter. Step 0 also states the vertical correlation `σ_rep`
  carries, since the density spread at fixed altitude depends on it.
