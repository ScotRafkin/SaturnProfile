# REVIEW 23, Step 1. The cloud winds in the fit, the reference wind freed, `voyager_fit_4`

Reviewing agent, 3 December 2026. Report: `reports/REPORT_23_step1.md`, with
`reports/step23_1/acceptance.log`, `synthetic.log`, `fit3_unchanged.log` and the figures.
Specification: `docs/specs/SPEC_23_Cloud_Winds.md` v0.5.

**Recommended for acceptance, and SPEC_23 for closing.** The one failed check fails on my wording and
passes on any fair reading. The report's numbers match the logs, and I read the reference wind
figure. Nothing is diagnosed. One thing is raised for the author that this step makes plain and
does not cause (§3).

## 1. What was built, and what it gives

- **Built as ruled:** the cloud table as a CSV of 260 rows; the wind tool unchanged; no kind W file
  for observations; the eight keys and no ninth; `voyager_fit_3`'s control file still gives
  `voyager_fit_3` in every value of 20 arrays; Lindal's files and answer unchanged.
- **The delivered wind now has an honest uncertainty at the cloud level.** At 1 bar the posterior sd
  is 7 m/s (median) where there are data between 10 and 60 deg, 14 m/s within 10 deg of the equator,
  58 m/s in the ring shadow and 71 m/s poleward of the last rows. Under `voyager_fit_3` the last of
  these was 3 m/s, which was the held wind pretending to be known.
- **The ring shadow:** 378 ± 29, 391 ± 61, 398 ± 64 and 417 ± 52 m/s from south to north, 7 to 22 m/s
  below the bridge held until now. The unused Smith points lie along the lower edge of that band.
- **The cloud rows fit to 2.8 m/s RMS,** 0.24 of `u_rms`; none is downweighted. The level error is
  0.4 m/s at the median.
- **The fit and its product now share one reading, and the exception of SPEC_22 is retired:** no
  layer of the wind grid is over the adiabat in the section or the runs (the least stable +0.00095);
  between delivered levels 4 pairs of 10792 are over, by 0.0076 K at most.
- **Closure** 0.044, 0.047 and 0.041 K. **The tabulation rule chose 2 points per layer,** as the
  second-order convergence predicted, and the fit took 2.8 h against 7.4.
- **Temperature hardly moved,** as expected: 0.31, 0.34, 0.15 and 0.22 K at the four profiles.
- **The reference wind is settled in the first pass:** it moves 1.1 m/s at most afterwards. Leaving
  the derivative out (REVIEW_23_step0 ruling 2) cost nothing.
- **The 100 mbar radii, as a check:** +0.8, +2.0, +6.2 and +5.7 km, slightly nearer than before.

## 2. Rulings on the report's points

1. **Acceptance 2, the gaps: reworded, and it passes.** I wrote "the truth inside two posterior sd
   across the gaps", and the coding agent read it as every node of every draw. For correct
   uncertainties about 4.6 percent of values lie beyond two sd, so that reading must fail sooner or
   later whatever the code does. **Reworded:** over the gap nodes and the draws, the RMS of
   (recovered minus truth) over the posterior sd is no more than 1, and no more than 5 percent of
   values lie beyond two sd; the same in each of the three named gaps. Measured: RMS 0.315, 0.1
   percent beyond; the ring shadow 0.45, the northern end 0.21, the southern end 0.19. It passes.
   - A caution on what this test shows. The synthetic truth is within 8 m/s of the held wind, which
     is smooth across the gaps, so an RMS of 0.2 to 0.45 says the algorithm is right and not that
     the stated uncertainty in a gap is three times too wide. The withheld bands are the better
     guide: 0.24 to 0.60 of the predicted sd on real data.
2. **The wind change above 100 mbar near the equator is accepted without diagnosis.** It is -22 m/s
   between 100 mbar and 1.3 bar, -40 m/s between 10 and 100 mbar and -44 m/s above, at 2.5 S, where
   I had written 13 m/s.
   - My expectation covered the level change only. The reference wind accounts for 11 m/s at most
     there. The rest is shear, and three small changes to the operator are known, each worth about
     0.1 K at 3.0 S: the spline in the fit's own runs (0.14 K, SPEC_22), 2 points per layer in place
     of 8 (0.09 K), and the freed reference wind in the ring shadow (up to 0.17 K).
   - Near the equator 1 K across 5 deg is about 50 m/s per scale height (REVIEW_22_step2). A tenth
     of a kelvin is then 5 m/s per scale height, and there are six scale heights from 100 mbar to
     0.2 mbar. Tens of m/s is the size to expect.
   - It is 0.04 to 0.16 of the posterior sd there. See §3.
3. **The 0.70 K at 70 N and 70 mbar is accepted as a comment.** It is under the bound for a comment,
   the RMS over the section is 0.18 K, and it goes with a better fit to IRIS at 290 mbar (0.64 to
   0.37) and a level offset 0.3 K smaller at 110 mbar.
4. **The 77.8 N jet** is still fitted 15 m/s below its peak row, at 1.28 of that row's error. A
   comment: the row's own `u_rms` is 15 m/s, so the data do not ask for more.
5. **Commit** as the report lists. `reports/step22_2c/linear/` may be deleted. The property file's
   changed hash will make wind files built from it earlier warn of a changed input; that is correct
   and is left.

## 3. For the author: the equatorial wind above 100 mbar is only weakly determined

This is the third time a change of method has moved it by tens of m/s (26 to 45 m/s from
`voyager_fit_2` to `voyager_fit_3`; 22 to 44 m/s now), each time for about a tenth of a kelvin to
one kelvin in the operator. The fit says so itself: the posterior sd of the wind within 10 deg of
the equator is 61 m/s at 100 mbar (median, 224 at most), 330 m/s at 10 mbar (761 at most) and above
1000 m/s at 0.2 mbar.

- **It is physics, not a fault, and the constraint is weak, not absent** (author, 3 December). The
  model keeps the full gradient balance, so the weight is `2 Ω_abs sin φ` with `Ω_abs` the absolute
  rotation, `Ω + u / (r cos φ)`. The wind's own term raises it by about 4 percent for 400 m/s. It
  does not remove the factor `sin φ`: both terms vanish at the equator together. On the equator the
  shear is tied to the curvature of temperature in latitude, not to its gradient, which is a real
  constraint and a weak one. Nothing is singular: the model integrates from wind to temperature,
  which is regular everywhere, and the fit inverts with a prior, not by dividing by the weight. The
  weakness is in how little a kelvin says about the wind there, and it falls off quickly with
  latitude: at 5 deg a kelvin across 5 deg is about 25 m/s per scale height, at 2.5 deg about 50.
  The Voyager epoch has no other data aloft at the equator.
- **The delivered mean wind there should be read with that sd beside it.** A change of 40 m/s
  between fits is noise at that level. The yardstick of winds within 10 percent cannot be met there
  from these data. More data there would change that; a refinement of the method would not.
- **It becomes a problem at the Monte Carlo.** A member drawn from a posterior with an sd of several
  hundred m/s will carry equatorial winds that no atmosphere has (the speed of sound is about
  800 m/s). The shear prior is stated in temperature, which bounds temperature everywhere and bounds
  the wind nowhere near the equator.
- **Recommended:** nothing in SPEC_23. Recorded as an open design question for the specification
  that brings Cassini and the Monte Carlo: a bound on the equatorial wind or shear stated in wind,
  from what is observed of the equatorial oscillation (of order 100 to 200 m/s peak to peak), as a
  second statement of the prior beside the one in temperature.

## 4. Status

**Confirmed by the author, 3 December.** Step 1 accepted; **SPEC_23 closed at v1.0;** the product of
`voyager_fit_4`, read with the spline, is the delivered answer for the Voyager epoch, in place of
`voyager_fit_3`'s, with no exception outstanding. The housekeeping specification follows (status
note of 2 December), and the design note is amended to v0.10.

## 5. Message for the coding agent

> REVIEW_23_step1 accepts Step 1 and SPEC_23 is closed at v1.0. Acceptance 2's gap half is reworded
> to a statistical reading (RMS of the normalized error no more than 1 and no more than 5 percent
> beyond two sd, over the gaps and in each named gap) and passes; change the test to that. The wind
> change above 100 mbar near the equator and the 0.70 K at 70 N are accepted without diagnosis.
> Commit as your report lists: the code, the CSV and its script, the property file,
> `fits/voyager_fit_4/` (control, wind, level), `tests/step23_1/`, the report and figures. You may
> delete `reports/step22_2c/linear/`. The product of `voyager_fit_4` is the delivered answer for the
> Voyager epoch. Next is a housekeeping specification with a full regression; wait for it.

## 6. After the rewording, confirmed (3 December)

The report's §7 and `reports/step23_1/acceptance.log` as run again: the test of acceptance 2 is the
statistical one, and **5 of 5 bounded checks pass** (all the gaps 0.315 and 0.1 percent; the ring
shadow 0.449; the northern end 0.209; the southern end 0.189). No other number changed. Committed as
`160ac41`. Nothing further to rule. SPEC_R2 Step 1 may start.
