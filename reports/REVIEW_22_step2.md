# REVIEW 22, Step 2. `voyager_fit_3` and its product

Reviewing agent, 2 December 2026. Report: `reports/REPORT_22_step2.md`, with
`reports/step22_2/acceptance.log` and the four figures. Specification:
`docs/specs/SPEC_22_Blended_Product.md` v0.7.

**The fit is accepted. The product is not yet delivered: its profiles carry a step at every node of
the wind grid, up to 2.2 K at the equator, and I can say what it is (§2).** The five bounded checks
pass and the tables match the log. The step is not new with this fit and is not a fault of Step 2. It
is also, very probably, the cause of the first-order convergence that Step 1b found, which I had
attributed elsewhere.

I read the delivered 3.0 S profile file myself to characterize the step. Nothing was run and no code
was read or written.

## 1. The fit: accepted

- **The tabulation rule did its work.** 2 points per layer at the starting wind, 8 after the first
  pass (0.63, 0.29, 0.14 K at 3.0 S), steady at 0.137 K to the end. Found from the state, as the
  author asked.
- **The stability outcome holds** from the third pass on: no layer of the wind grid over the adiabat,
  the least stable 0.0009 inside it. `voyager_fit_2`'s product had 52 over.
- **Closure:** 0.042, 0.044, 0.034 K against 0.1 K.
- **The reference no longer matters at the equator.** The swap at 3.0 S fell from 1.18 K to 0.28 K,
  and is 0.4 K or less at every latitude. Step 1b's reading of the swap failure was right.
- **The radio profiles fit much closer:** misfit over expected 0.04, 0.04, 0.10 against 0.20, 0.19,
  0.33. Delivered temperature moved by under 1.2 K, so the old misfit was mostly the 66-level
  operator's own error, which §2 explains. **A comment for the status note:** the overall ratio is
  now 0.10, so stated uncertainties are about three times the misfits in sd. Not tuned now (SPEC_22
  note 1).

**The equatorial wind change (the report's question 1): accepted, no diagnosis.** My expectation of
"a few m/s" was careless. Near the equator the balance turns a small temperature gradient into a
large shear, because the Coriolis parameter is small: at 2.5 deg, 1 K across 5 deg of latitude is
about 50 m/s per scale height. Step 1b found 1.2 K of operator error at 3.0 S. Removing it moves the
wind by 26 m/s at 10 mbar and 45 m/s at 0.2 mbar, growing upward and confined to 10 deg of the
equator, which is what that arithmetic gives. It is 8 percent of the wind there and 5 percent of its
posterior sd. Away from the equator the change is 0.3 to 2.7 m/s RMS.

## 2. The excess between delivered levels is a step at every wind node

The report describes a sawtooth from level to level. In the file it is a staircase with the period of
the wind grid. For the 3.0 S product, the change in (delivered `T` minus the reference's `T`) between
adjacent levels:

| Band | Across a wind node: largest, RMS | Inside a wind layer: largest |
|---|---|---|
| 1 to 3 mbar | 0.97 K, 0.48 K | 0.005 K |
| 3 to 30 mbar | 2.25 K, 1.57 K | 0.008 K |
| 30 to 300 mbar | 0.36 K, 0.27 K | 0.003 K |
| 300 mbar to 1.3 bar | 0.25 K, 0.18 K | 0.015 K |

- **Inside a wind layer the transferred change is constant** to a hundredth of a kelvin. At each node
  it jumps. Between 4 and 12 mbar the eight successive layers carry -4.71, -3.19, -1.48, +0.46,
  +2.65, +4.91, +6.97 and +8.58 K. The shear kernel in the file jumps at the same levels.
- **What it is.** The wind is linear in `ln p` between its nodes, so its shear is constant in each
  layer and discontinuous at the nodes. The balance makes the temperature change along an isobar
  proportional to the shear. A piecewise constant shear therefore delivers a piecewise constant
  change: a staircase. The model is doing exactly what the wind file says.
- **Why it was not seen.** At 66 levels and at 2 points per layer the staircase was sampled too
  coarsely to show as steps. It appeared as jagged error on layer means. At 8 points per layer it is
  resolved.
- **It very probably explains Step 1b.** A column built through a discontinuous profile converges at
  first order in the level spacing, whatever the scheme. In REVIEW_22_step1b I read the first order
  as the staggering question of 3 October. That reading is probably wrong, or at least not the main
  part. It is a hypothesis from the file, to be confirmed by the measurement of §4.
- **What it is not.** The layer means are right: closure holds to 0.04 K and the stability outcome is
  on layers. The fit is not affected. It is the delivered profile within a layer that is wrong in
  shape.

**I told the author on 1 December that the excess between delivered levels would be a few thousandths
in slope, about 0.04 K. It is 0.74 in slope and up to 2.2 K.** I sized it from the reference's spline
and did not think of the wind's interpolant. His ruling that strict means the wind grid's layers
stands as a statement about what the fit can hold, but it was made on my number.

## 3. Why the product is not delivered as it is

- A step of 1 to 2 K between levels 1.4 percent apart in pressure is not a state of the atmosphere,
  and it is at the equator between 3 and 30 mbar. It is a density step of 1 to 2 percent at 20 fixed
  pressures in an entry profile.
- By the author's rule a small change is accepted unless it shows an error in the physics or the
  code. This one is above 1 K and is an artifact of how the wind is read. So it is fixed at its
  source, not accepted and not smoothed over afterwards.
- The source is the reading of the wind between its nodes. If the shear is read as continuous, the
  delivered change is continuous, the steps go, and the column may well converge at second order, in
  which case the tabulation rule would settle at 2 points per layer and every run would be cheaper.

## 4. Recommended: one measurement, then the fix (Step 2b)

No change to the fit. Minutes of machine time.

1. **Confirm the reading:** in the product's 3.0 S and 31.2 S runs, the steps in delivered `T` sit at
   the wind file's nodes and nowhere else.
2. **One run with a continuous shear.** SPEC_07 built a second interpolant for the wind (L2) and it
   was closed without adoption. If it is still in the code and gives a shear continuous in `ln p`,
   run the 3.0 S product with it. If it is not, say what the smallest change is that reads the shear
   as linear between layer midpoints, and stop there.
3. **Report from that run:** the largest step between delivered levels; the margin between delivered
   levels; the layer means against the present product (they should agree to the closure bound, so
   the fit stands); and the tabulation test at 2 against 1, 4 against 2 and 8 against 4, to see the
   order of convergence.

What follows depends on item 3. If the layer means hold, the fix is in the forward model's reading of
the wind, `voyager_fit_3` stands as fitted, and only the product is made again. If they do not hold,
that is reported before anything is built.

## 5. Rulings on the rest

1. **The crash and restart** (levels compared across a change of `n`): accepted, and the fix is the
   right one. The checkpoint after every pass is welcome.
2. **Commits, now:** the Step 2 code and tests, `fits/voyager_fit_3/voyager_fit_3.toml`, the wind and
   the level file. Not the derived references or work directories.
3. **The comparison runs** (the report's question 3): none kept. They are made again by the
   acceptance script.
4. **The stability figure** should show the whole column to 0.2 mbar when it is next made, by the
   standing rule.
5. **Above 1 mbar** the product moved by up to 4.6 K at 3.0 S with `Λ`, where its posterior sd is
   13 K. A comment.

## 6. For the author

1. **Accept `voyager_fit_3` as the fitted wind,** with the equatorial wind change explained as in
   §1?
2. **Step 2b as in §4,** before the product is called delivered? I recommend it. The alternative is
   to deliver layer means only and say so, which I would not do at the equator.

**Ruled by the author, 2 December:** `voyager_fit_3` accepted; the short measurement goes ahead.
SPEC_22 v0.8 carries Step 2b.

## 7. Message for the coding agent

> REVIEW_22_step2: `voyager_fit_3` is accepted; commit the Step 2 code, tests, control file, wind
> and level file. The equatorial wind change is accepted without diagnosis. The excess between
> delivered levels is not a sawtooth: in the 3.0 S product the transferred change is constant inside
> each wind layer and jumps at every wind node (up to 2.25 K between 3 and 30 mbar), because the
> wind is linear in `ln p` and its shear is piecewise constant. Step 2b, a measurement, no change to
> the fit: (1) confirm the steps sit at the wind file's nodes and nowhere else, at 3.0 S and 31.2 S;
> (2) if SPEC_07's L2 interpolant is still in the code and gives a shear continuous in `ln p`, run
> the 3.0 S product with it; if not, say what the smallest change is that reads the shear as linear
> between layer midpoints, and stop; (3) from that run report the largest step and the margin
> between delivered levels, the layer means against the present product, and the tabulation test at
> 2 against 1, 4 against 2 and 8 against 4. Report as `reports/REPORT_22_step2b.md` and stop. No
> comparison run is kept. The stability figure to 0.2 mbar next time.
