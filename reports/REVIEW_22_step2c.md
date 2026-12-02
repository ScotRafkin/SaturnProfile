# REVIEW 22, Step 2c. The spline reading and the product made again

Reviewing agent, 2 December 2026. Report: `reports/REPORT_22_step2c.md`, with
`reports/step22_2c/acceptance.log`, `fit_runs_at_half.log` and the figures. Specification:
`docs/specs/SPEC_22_Blended_Product.md` v0.10.

**Recommended for acceptance, with one exception stated at its size and held for SPEC_23's refit. No
diagnosis is wanted.** Seven of eight bounded checks pass and the tables match the log. I read the
profile figure: the steps are gone at all four latitudes. The exception touches the author's ruling
on "strict", so it is his to confirm (§3).

## 1. What passes

- **The steps are gone at every latitude.** The second difference between equally spaced levels is
  0.012 K at most, against 2.25, 0.62 and 0.94 K with the linear reading.
- **Between delivered levels, the whole section:** 62 pairs of 42742 over the adiabat, by 0.0040 at
  most, which is 0.008 K across a pair. It was 295 pairs and 0.74. Above 300 mbar there is none.
- **Closure against the fit's prediction at its limit:** 0.046, 0.049, 0.035 K against 0.1 K. The
  fit's runs at 4 points per layer had not been kept and were made again; at 8 they equal what the
  fit kept, to 0 K, and reproduce its last test to four digits. That is the right way to have done
  it.
- **The swap:** 0.38 to 0.41 K at every latitude.
- **Truncation of the product:** 0.006 K at most. **Pressure identity:** 2.7e-05 at most, where the
  linear product gave 6.4e-04.
- **The default is unchanged,** checked three ways to 0 K. Lindal's files and answer are unchanged.

## 2. The one failure, and why no diagnosis is wanted

Acceptance 3: five of 5550 layers of the wind grid are over the normal adiabat, between 57.5 and
70 N near 1.1 to 1.2 bar, by 0.0017 at most. The 31.2 S run has one, by 0.0003.

- **The cause is in the report's own numbers.** The fit held those layers with the linear reading,
  the least stable 0.0009 inside the adiabat. The spline moves layer means by 0.02 to 0.03 K, which
  is 0.002 to 0.003 in a layer's slope. A layer held 0.0009 inside by one reading can be 0.0017
  outside by the other. Nothing else is needed to explain it.
- **Its size:** 0.0017 is half a percent of `κ`, about 0.02 K across a layer, in five layers of
  5550. `voyager_fit_2`'s product had 54 layers over, by 0.016.
- **It is the cost of a choice already made.** The author ruled this morning that `voyager_fit_3`
  is not refitted with the spline. The stability rows are part of the fit, so they hold the layers
  for the reading the fit used. A fit made with the spline holds them for the spline.

**The remedies, and the one recommended:**

| | What it costs | What it gives |
|---|---|---|
| A. Accept at its size, held for SPEC_23 | nothing | the product delivered today, 5 layers over by 0.0017, stated; SPEC_23's fit runs with the spline and its rows remove them |
| B. Refit now with the spline | about 7 hours of machine time, a `voyager_fit_4` | strict on the layers, for a product SPEC_23 replaces |
| C. Deliver the linear product | nothing | strict on the layers, with 2 K steps at the equator |
| D. Hold the layers a little inside the adiabat in the fit, so a change of reading cannot cross it | a margin chosen for this case | a setting tuned to the present data, which the author ruled out on 1 December |

**A is recommended.** It is immaterial by two orders of magnitude, its cause is understood, and the
next fit removes it by construction. C trades 0.02 K for 2 K. D is the kind of tuning the author
excluded.

## 3. For the author

**One confirmation.** Your ruling of 1 December is that nothing may exceed the normal adiabat,
strict on the wind grid's layers. The delivered product of `voyager_fit_3` would carry five layers
over it by at most 0.0017 (0.02 K across a layer) until SPEC_23's fit. Accept that as an exception
stated with the product (A), or refit now (B)?

**Confirmed by the author, 2 December: A.** SPEC_22 is closed at v1.0.

## 4. Rulings

1. **The spline reading is accepted,** with the not-a-knot end condition, which is the reference's
   own.
2. **The product of `voyager_fit_3` with the spline is the delivered answer for the Voyager epoch,**
   on the author's confirmation of §3.
3. **Commit Step 2c** on that confirmation: the four modules, the tests, the report and figures. Not
   the derived references, run directories or comparison runs.
4. **The `step22_2c` comparison runs may be deleted,** with `sections/step22_2c_fit2`. The linear
   product's four profiles under `reports/step22_2c/linear/` are kept on disk until SPEC_23's fit
   is accepted; they are the only record of the steps.
5. **For SPEC_23, carried forward:**
   - the fit runs with the spline from its first pass;
   - the tabulation rule will then choose its own count, 2 at the present shear;
   - its stability rows are formed on runs with the reading the product uses, which is the rule that
     this exception shows: **the fit and its product use one reading**;
   - the default reading is switched at the next regression.
6. **For the status note:** the first order of Step 1b was the piecewise constant shear; SPEC_07's
   closure is superseded; the overall misfit ratio is 0.10.

## 5. Message for the coding agent

> REVIEW_22_step2c: Step 2c is accepted. Acceptance 3 is accepted as it stands with its size (5
> layers over by 0.0017 at most), stated with the product and held for SPEC_23's fit; no diagnosis
> and no refit. The cause is yours as reported: the fit's rows held those layers for the linear
> reading. Commit Step 2c: the four modules, the tests, the report and figures; not the derived
> references or run directories. You may delete the `step22_2c` comparison runs and
> `sections/step22_2c_fit2`; keep `reports/step22_2c/linear/` on disk. The spline product of
> `voyager_fit_3` is the delivered answer for the Voyager epoch. SPEC_22 closes with this; SPEC_23
> will fit with the spline from the first pass, so that a fit and its product use one reading.
