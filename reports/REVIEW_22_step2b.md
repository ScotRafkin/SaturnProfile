# REVIEW 22, Step 2b. The steps at the wind nodes

Reviewing agent, 2 December 2026. Report: `reports/REPORT_22_step2b.md`, with
`reports/step22_2b/steps.log` and `size_change.log`. Specification:
`docs/specs/SPEC_22_Blended_Product.md` v0.8.

**The measurement is accepted as far as it could go. The cause is confirmed; the run was rightly not
made.** SPEC_07's second interpolant is not in `main`, and the coding agent stopped as directed. One
decision goes to the author (§4): how the forward model reads the wind between its nodes. I
recommend a reading different from the one the report sizes, and say why.

## 1. What is confirmed

- **The steps sit at the wind file's nodes and nowhere else,** at all three transferred latitudes: up
  to 2.25 K at 3.0 S, 0.62 K at 31.2 S, 0.94 K at 74.2 S, against 0.015 K at most inside a layer. At
  the reference's own latitude there is none (0.004 K). The report's numbers match what I read from
  the 3.0 S file on my own.
- **This was known in October and lost.** SPEC_07's closure records decision L "off by up to 4.4 K,
  alternating level to level" against a dense reference, where the second interpolant was within
  0.15 K. It was closed without adoption on 3 October, before any fitted wind had strong shear. With
  `voyager_fit_3` the effect is 2 K at the equator, so that closure no longer holds.
- **The commit** `77193a6` of Steps 0 to 2 is noted, with `voyager_fit_3` as fitted.

## 2. The reading: three candidates

The shear must be continuous in `ln p`. Three ways to get that:

| | A. The report's: shear linear between layer midpoints | B. A cubic spline through the file's node values in `ln p` | C. SPEC_07's L2 brought forward |
|---|---|---|---|
| The wind at a node | departs from the file by up to 0.33 m/s | the file's value | the file's value |
| The layer's mean shear, which the fit set | changed by an eighth of its second difference | kept exactly | kept exactly |
| Layer means of delivered `T` | predicted to move by up to 0.093 K, bound 0.1 K | expected well inside the bound | expected well inside the bound |
| Linear in the wind's values | yes | yes | no (limiters) |
| Shear | continuous, kinked at midpoints | continuous and smooth | continuous, kinked at nodes |
| Where the change is | `lib/windfield.py` | `lib/windfield.py` | 7 modules, a branch 41 commits behind |
| Risk | none in value; the file no longer means what it says | overshoot where the shear turns sharply | a stale merge |

**Recommended: B.**

- **The wind file should mean what it says.** It is the fit's committed product. A reading that
  returns 313.3 m/s where the file says 313.0 is harmless in size and wrong in kind.
- **B keeps what the fit determined.** The fit's rows and its stability rows act on layer means.
  Keeping the node values keeps every layer's mean shear, so `voyager_fit_3` should stand with room
  to spare, where A lands at 0.093 against 0.1.
- **B is the construction already ruled for the reference.** The smoothed reference is a cubic
  spline through the cumulative integral of `T` at the layers' edges, differentiated. The wind's node
  values are the cumulative integral of the shear at the same edges. So the wind and the reference
  are then read the same way.
- **B stays linear,** so the fit's operator stays linear in the wind. C's limiters would not.
- **Against B, honestly:** a cubic spline can overshoot where the shear changes abruptly, and it is
  not local, so a sharp feature rings into the layers beside it. The equatorial shear changes by
  about 2 K per layer in a smooth run of layers, which a spline handles. The run will show it: if
  the wind between nodes leaves the range of its two node values by more than 1 m/s anywhere to
  0.2 mbar, that is reported and C's monotone form is reconsidered.
- **Latitude is read as now.** A spline in `ln p` and a linear reading in latitude commute, so the
  order does not matter.

## 3. How it is selected, and what does not change

- **A key the run reads,** in the wind's block of a run's control file: the vertical reading, linear
  or spline. Default linear. So every registered product and every run made before today comes out
  the same, and there is no regression now.
- **`voyager_fit_3`'s product selects spline.** The fit itself ran with the linear reading; closure
  against it is the test that the fit stands.
- **Fits from here on run with the spline throughout.** That is a line for SPEC_23.
- **The default is switched at the next regression,** not now. A note in SPEC_22, not a step.

## 4. Proposed Step 2c, which also delivers the product

Build B in `lib/windfield.py`, selected as in §3. Then:

1. **The 3.0 S product run with it.** Stop and report first if any of these fails:
   - the wind at every node equal to the file's;
   - layer means of delivered `T` within 0.1 K of the present product;
   - no step: the second difference of (delivered minus reference) between adjacent levels under
     0.05 K, where it is now up to 2.25 K.
2. **The tabulation test** at 2 against 1, 4 against 2 and 8 against 4 at 3.0 S: the order of
   convergence, and the count the rule would now choose. If it is second order, the hypothesis of
   REVIEW_22_step2 §2 is confirmed and later fits are cheaper.
3. **The product made again,** four runs and the section, and Step 2's acceptance 2 to 5 run on it:
   truncation, the stability outcome on the wind grid's layers, closure, the swap.
4. **Reported, not bounded:** the margin between delivered levels, with its count and largest excess
   (it was 295 pairs and 0.74); the overshoot test of §2; the figures of Step 2 remade, the stability
   figure to 0.2 mbar.

If the margin between delivered levels still shows an excess of any size that matters, it comes back
to the author with its size, as his ruling of 1 December on "strict" was made on a wrong number of
mine.

## 5. Other rulings

1. **The comparison run directories** under `forward/step22_2_*` and `sections/step22_2_fit2` may be
   deleted. They are made again by the acceptance script.
2. **Files under `docs/` the coding agent did not write** (three modified, two new): left alone is
   right. They are the author's to commit or not; some are likely this agent's earlier briefs.

## 6. For the author

1. **The reading: B,** a cubic spline through the wind file's node values in `ln p`, selected by a
   key with the linear reading as default?
2. **Step 2c as in §4,** which ends with the product delivered if its checks pass?

**Ruled by the author, 2 December:** agreed on both. SPEC_22 v0.9 carries Step 2c.

## 7. Message for the coding agent

> REVIEW_22_step2b: the measurement is accepted and the stop was right. Do not build the midpoint
> reading of your section 3 and do not bring L2 forward. Step 2c, in SPEC_22 v0.9 §3b: in
> `lib/windfield.py` only, read the wind in `ln p` as a cubic spline through the file's node values
> (latitude as now), so the node values and every layer's mean shear are kept; state the end
> condition you choose. Selected by a key in the wind's block of a run's control file, default
> linear, so nothing registered changes. Then (1) the 3.0 S product with it; stop and report if the
> node values are not the file's, if layer means move by more than 0.1 K from the present product,
> or if the second difference of delivered minus reference between adjacent levels exceeds 0.05 K;
> (2) the tabulation test at 2 against 1, 4 against 2, 8 against 4 at 3.0 S; (3) the product made
> again, four runs and the section, with Step 2's acceptance 2 to 5; (4) reported: the margin
> between delivered levels, and whether the wind between nodes leaves the range of its two node
> values by more than 1 m/s anywhere to 0.2 mbar; the figures remade, stability to 0.2 mbar. The
> fit is not rerun. You may delete the step22_2 comparison run directories. Report as
> `reports/REPORT_22_step2c.md`.
