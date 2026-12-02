# REVIEW 22, Step 2. The stop at the stability outcome

Reviewing agent, 1 December 2026. Report: `reports/REPORT_22_step2.md`, with
`reports/step22_2/hinge_rule.log`, `hinge_rule_repeat.log`, `first_pass.log`, `fit2_unchanged.log` and
`reports/figures/step22_2_hinge_rule.png`. Specification: `docs/specs/SPEC_22_Blended_Product.md` v0.6.

**The stop was right, and the fault is in my specification, not in the build.** The report matches its
four logs, and I read the figure. The outcome I wrote in v0.6 had two halves. The first is met. The
second cannot be met by any smooth wind, and should not have been asked. Two points went to the author
(§5), and he agreed to both and to the rest on 1 December. SPEC_22 is at v0.7 and `voyager_fit_3` has the go.

## 1. What the stop found

- **No layer is left over the adiabat,** at either end of the refit's range, for 1.6 to 1.7 m/s of
  wind at the final state and 0.9 m/s at the starting state. The least stable layer afterwards rests
  0.0011 inside the adiabat, within the tolerance.
- **The layers around it go further.** Of the 158 layers that were over, 150 end more than 0.002
  inside, the median 0.009 and the farthest 0.0155. Narrowing the hinge by sixteen changes that from
  0.0155 to 0.0149. So it is not the hinge.
- **Why.** With a narrow hinge 9 to 28 rows carry the whole constraint. The shear they need is a
  smooth field: the basis has knots every 0.5 in `ln p` and 2.5 deg, and the prior correlates it over
  a scale height and 5 deg, against layers of 0.115. The figure shows the change the rows make as one
  smooth lobe, five to six layers deep and 40 deg wide. A wind that smooth cannot move one layer and
  leave the next.
- **My reading of Step 1b was wrong in part.** I called the 0.007 there the hinge's overshoot and
  blamed the IRIS misfits on it. The hinge was part of it (the wind change halves, 3.05 to 1.66 m/s,
  with the narrow hinge), but the larger part is this.

## 2. Why the second half of the outcome goes

- **It asked for the wrong thing.** "Adjusted to the adiabat and not past it, layer by layer" is what
  a convective scheme does to a column. The author ruled the opposite on 1 December: the adjustment
  is made through the wind, in balance, and is not a convective scheme. An adjustment through a
  smooth wind is smooth. The two cannot both hold, and the ruling is the one that stands.
- **What the smooth adjustment leaves is physically unremarkable.** The adjusted region ends between
  0 and 0.015 inside the adiabat, which is 0 to 5 percent of `κ`. Lindal's own profile at these
  pressures is 6 to 7 percent inside it. So the adjusted region is still nearer neutral than the one
  measured profile there.
- **It is immaterial in the answer.** 0.009 in slope is about 0.13 K across a layer, under 1 K down
  the whole region, for under 2 m/s where the wind is up to 145 m/s.
- **Option (c) of the report is not recommended.** Letting a layer move alone means a state and a
  prior with shear structure at the layer scale. The prior says the wind does not have that, on
  purpose, and the observations could not constrain it. It would be a change to SPEC_21 made to
  satisfy a requirement that should not exist.

**Recommended outcome, in place of v0.6's:** no delivered layer over the normal adiabat, and the
least stable layer of the delivered field within the stability tolerance (0.002) of it. The first is
the author's ruling. The second says the adjustment is no larger than it must be: something binds.
It is the report's (a) and (b) together, and both are met today (0 layers, -0.0011). How far the
other layers move is reported, not bounded. The hinge rule stands as proposed: both keys a quarter of
the tolerance.

## 3. Which margin "strict" means

This one is the author's, because it touches his word.

- The fit can hold only the mean slope of a layer of the wind grid: the shear is constant across a
  layer. The product's reference is the derivative of a spline, so the slope varies inside a layer.
  At 74.2 S the margin is +0.0068 on the layers and +0.0022 between delivered levels.
- So a layer the rows hold at the adiabat can be over it between two delivered levels inside the
  layer, by a few thousandths in slope. As temperature that is about 0.04 K across half a layer.
- **Recommended: strict on the layers of the wind grid.** That is the product's stated resolution.
  The reference is smoothed to it, and SPEC_22 §1 item 5 already says that structure below it is
  spread, not mean. The margin between delivered levels is reported by every run, as built, and
  any excess there is stated with its size in the Step 2 report.
- **What that concedes, plainly:** the delivered table may show, between two adjacent levels, a
  slope over the adiabat by an amount no probe design would notice. If "nothing may exceed it" is to
  hold between every pair of delivered levels, the remedy is in how the smoothed reference is
  reconstructed inside a layer, not in the fit, and I would size that before specifying it.

## 4. The rest of the report

1. **The convex solve is accepted,** and it is the better method. With Huber's weights held the
   problem is convex, so it has one minimum and Newton's method with a line search finds it; the
   solve made once at that minimum agrees to 1e-9 and gives the factors `Λ` and the posterior need.
   The repeated solve of Step 1b diverging at a narrow hinge (480 layers over, 5063 m/s) is a real
   finding and would have been met in the refit. The fit's report gives the number of rounds between
   Huber's weights and the settled rows at each pass.
2. **74 latitudes,** the section's 71 and the three targets: accepted. It is what "every latitude the
   product delivers" means; my message's "71" was loose. No row at the reference's own latitude is
   right.
3. **The tabulation rule works.** At the starting state it stops at 2 points per layer (0.14 to 0.19
   K against 0.2), and the fitted wind will ask for more. That is the rule finding the count from the
   state, as the author asked. One refinement, allowed and not required: the test may be made at each
   pass, not only at the final state, so the count rises when the shear does and no passes are spent
   at a count that will be discarded.
4. **Two margins and six globals** in kind `profile`, one variable and three globals more than
   ruled: accepted. §3 shows why both are needed.
5. **`voyager_fit_2` equal in every value** against 12 November, and its path untouched: accepted.
6. **At the starting state** "moved past the adiabat" mixes what the rows did with what the
   observations did, as the report says. With the outcome of §2 the question does not arise.
7. **The section's isobars getting their own balance weights** (labels differing from the tabulated
   pressures by 5e-4 in `ln p`): accepted as the correct treatment. A comment only.
8. **A pass is now about 17 minutes** at 2 points per layer, against 5 before. With seven or more
   passes and the count rising, the refit is an overnight run. Accepted; say so if it exceeds about
   twelve hours.
9. **Commits.** Step 1 and Step 1b: the level files, the swap's wind and the Step 1 and 1b tests and
   scripts may be committed now, as REVIEW_22_step1 §4 ruled. Step 2's code is committed after its
   review.

## 5. For the author

1. **The stability outcome** as in §2: no delivered layer over the adiabat, the least stable within
   0.002 of it, the rest reported? This withdraws the bound I wrote in v0.6.
2. **"Strict" on the layers of the wind grid,** with the margin between delivered levels reported
   (§3)? Or strict between every pair of delivered levels, in which case I size a change to the
   reference's reconstruction first and the refit waits for it.

**Ruled by the author, 1 December:** agreed on both as recommended, and on every item of §4,
including the commit of the Step 1 and Step 1b products. SPEC_22 v0.7 carries it.

## 6. Message for the coding agent

> REVIEW_22_step2_stop: the stop was right and the fault was the specification's. The stability
> outcome is now: no delivered layer over the normal adiabat on the layers of the wind grid, and the
> least stable layer within 0.002 of it; how far other layers move is reported, not bounded. Put that
> in the stopping rule. Your hinge rule (both keys a quarter of the tolerance), the convex solve, the
> 74 latitudes and the two margins are accepted. The margin between delivered levels is reported, and
> any excess there stated with its size. You may test the tabulation at each pass, not only at the
> final state. Report the rounds between Huber's weights and the settled rows at each pass. Then run
> `voyager_fit_3` to acceptance as SPEC_22 §3b lists, and say so if the run will exceed about twelve
> hours. Step 1 and Step 1b products may be committed now as REVIEW_22_step1 §4 ruled; Step 2 after
> its review. SPEC_22 is at v0.7 with this outcome (§3b item 2 and acceptance 3); read it first.
