# REPORT 24, Step 3f: the product's two faults diagnosed. No code changed

SPEC_24 v0.15 §11m. Follows `REPORT_24_step3e.md`. **Both are located and sized. §4.4 is the
heights of the derived reference, built with the wind at the reference level at every height. §4.2
is the tabulation: the rule applied to the product's reference finds 8 points per layer, not 2.
Closure at 8 points is 0.13 K, still over 0.1 K. Nothing in `src/` is changed; I wait for rulings
on the fixes.** Nothing of Step 3 is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. §4.4: where the 0.2 to 1.9 K enters

**Stage by stage, does the product use the reference reduced under the fitted wind?**

| stage | what it uses | consistent |
|---|---|---|
| the derived reference's temperature | the fit's last reduction of Rev 123E (`reduced/rev123e_reduced`), whose wind equals `cassini_fit_1_wind.nc` in every value | yes |
| **the derived reference's heights** | **hydrostatic with the wind at the reference level, 458.5 m/s, at every height** | **no** |
| the derived kind N (`casspian-refrac`) | made from those heights | carries it |
| the product runs' gravity, rotation, wind | equal to the reduced run's in every value (the wind's mean; its uncertainty field differs and is not used) | yes |
| the product runs' placement | target 1.5000001 N, gauge 1.5000072 N, pressure identity 1.6e-6 | yes |
| the section | the same anchor, the base run `cassini_fit_1_product_125i` | as the runs |

**The line:** `hydrostatic_height` in `src/casspian/tools/profile_inputs.py` (line 451) evaluates
gravity with `anchor.u_at_phi_c_ms`, one wind for the whole column. `reference.derive` calls it for
every derived reference. The forward run then integrates the same refractivity under the fitted
wind at each pressure: 458 m/s at 1 bar, 289 at 100 mbar, 253 at 10 mbar, 122 at 1 mbar. With less
eastward wind aloft the effective gravity is larger, by 0.65 percent at 100 mbar and 1.3 percent
at 1 mbar, and the run returns a warmer profile.

**Confirmed:** `tests/step24_3/product_at_reference.py` predicts the departure from the ratio of
the two gravities alone.

| mbar | gravity ratio minus 1 (%) | predicted (K) | measured (K) |
|---|---|---|---|
| 1292 | -0.06 | +0.23 | +0.21 |
| 501 | +0.24 | +0.36 | +0.35 |
| 158 | +0.59 | +0.65 | +0.65 |
| 50 | +0.68 | +0.65 | +0.66 |
| 16 | +0.74 | +0.84 | +0.88 |
| 8.9 | +0.80 | +1.88 | +1.96 |
| 2.8 | +0.98 | +1.72 | +1.62 |
| 0.9 | +1.32 | +2.04 | +1.77 |

From 9 mbar down the two agree within 0.08 K. Above, my prediction is rougher: it does not model
the run's upper boundary. The departure does not depend on the tabulation: RMS 1.178 to 1.184 K at
2, 4, 8 and 16 points per layer.

**Why Voyager did not show it:** the same line serves `voyager_fit_4`. At Lindal's 36.3 N (30.8 N)
the product returns its reference within 0.06 K.

**It is in the fit's own runs too.** The fit's anchors come from the same routine
(`driver._anchor_job`). Its final runs at the two targets, minus the reference's layer means:

| mbar | 0.9 | 2.8 | 5.6 | 8.9 | 11 | 22 | 35 |
|---|---|---|---|---|---|---|---|
| Rev 125I (K) | +1.62 | +1.61 | +1.94 | +1.89 | +1.20 | +0.84 | +0.72 |
| Rev 125E (K) | +1.88 | +1.81 | +1.96 | +1.89 | +1.18 | +0.78 | +0.65 |

A transfer over 3 deg of latitude should give tenths of a kelvin; these are the departure of the
table above. So:
- **The observed side of the radio rows is right** (reduced under the fitted wind, §11j item 2).
- **The model side carries a bias of 0.2 to 1.9 K, nearly the same at both targets.** The level
  offset and the shared anchor term take most of a bias common to the targets. What is left in
  the wind I have not measured.
- By your condition, this is the fit's own rows being formed inconsistently on the model side.
  The variants share it. Whether they are rerun is yours to rule after the fix.

**Not sized:** `src/casspian/refrac/reduce.py` line 337 takes the same one wind for the local
vertical at every level.

**The fix, for ruling:** `hydrostatic_height` given the wind at each pressure (the fit's wind at
the anchor's latitude) in place of one value. It is a general tool used by Lindal's ingest too,
so the change would have to leave every existing caller's values unchanged where the wind has no
shear. I have not written it.

## 2. §4.2: the tabulation rule on the product's reference

`tests/step24_3/product_tabulation.py`, `product_tabulation_read.py`; log
`reports/step24_3/product_tabulation.log`. The product's derived reference at 4, 8 and 16 points
per layer, transferred to Rev 125E, layer means to 1 mbar.

| n against n/2 | levels | largest (K) | RMS (K) | against 0.2 K |
|---|---|---|---|---|
| 2 against 1 | 86 | 1.391 | 0.410 | over |
| 4 against 2 | 168 | 0.358 | 0.104 | over |
| 8 against 4 | 332 | 0.089 | 0.026 | within |
| 16 against 8 | 660 | 0.022 | 0.006 | within |

- **The rule finds n = 8.** Each doubling divides the difference by four, second order as
  REPORT_22_step2c found. The largest is at 8.9 mbar every time.
- **Why the fit's test did not see it:** the fit's anchors are the reference as it is, on its own
  414 levels with the nodes added (456 and 497 levels), so 2 against 1 hardly changes them
  (0.0004 K). The product's reference is the smoothed profile on the tabulation's points alone.
  The rule is applied to one and the answer used for the other.

**Closure at Rev 125E, measured again at each n** (the product's run minus the fit's prediction):

| n | largest (K) | at | RMS (K) |
|---|---|---|---|
| 1 | 1.715 | 8.9 mbar | 0.521 |
| 2 | 0.324 | 8.9 mbar | 0.111 |
| 4 | 0.130 | 1.4 mbar | 0.045 |
| 8 | 0.132 | 1.4 mbar | 0.054 |
| 16 | 0.145 | 8.9 mbar | 0.058 |

- **Closure does not go under 0.1 K with n.** It settles near 0.13 to 0.15 K, at 1.4 and 8.9 mbar;
  elsewhere it is under 0.1 K (at 110 mbar 0.003 K, at 10 mbar 0.06 K).
- What is left is not tabulation. The fit's prediction is its run from the reference as it is,
  plus the offset; the product is the run from the smoothed reference with the offset. Where the
  profile bends hard within a layer the two differ. Not examined further.
- §1's fault is common to both sides, so it does not show in closure.

## 3. The 3 K step of the level offset near 5 mbar

**It is structure the radio carries.** Layer means of the profiles as reduced, each target minus
the reference, and the offset:

| layer (mbar) | Rev 125I minus Rev 123E (K) | Rev 125E minus Rev 123E (K) | offset (K) | its posterior sd (K) |
|---|---|---|---|---|
| 5.6 | -0.38 | -0.83 | -1.15 | 4.0 |
| 7.1 | -2.06 | -5.57 | -3.05 | 3.7 |
| 8.9 | +3.09 | -0.59 | +0.11 | 3.2 |
| 11.2 | +1.28 | +0.76 | +0.34 | 2.9 |

- From 7.1 to 8.9 mbar both targets step by about 5 K against the reference (+5.2 and +5.0 K),
  the same sign and size. The offset steps by +3.2 K.
- This is where the three profiles rise 40 K between 10 and 5 mbar. A small difference in the
  pressure of that rise between Rev 123 (26 December) and Rev 125 (27 January) gives such a step.
- The offset is not alternating freely: adjacent layers correlate at 0.84 in the posterior, so
  the sd of a difference between neighbors is about 2 K. The step is 1.6 of that.

## 4. Acceptance 4 under the reading now ruled

- **On the wind grid's layers: no layer is over the adiabat** in the section (0 of 5822) or the
  three runs. Acceptance 4 passes as §11m reads it.
- **Between delivered levels:** one pair per latitude, at all 71 latitudes, between 1261.6 and
  1265.8 mbar, over by 0.012 to 0.022. Nowhere else.
- It is where the smoothed part of the derived reference (its last node, 1258.9 mbar) meets the
  part layer below, kept on the reference's own levels (1263.1 and 1292.4 mbar) with the nearest
  layer's offset. The two levels are 0.3 percent apart in pressure and 0.17 K apart.

## 5. For ruling

1. The fix for §1: the wind at each pressure in the derived reference's heights; and whether
   `refrac/reduce.py`'s one wind for the local vertical is sized first.
2. After it: whether `cassini_fit_1` and the variants are fitted again (the model side of the
   radio rows changes by 0.2 to 1.9 K, mostly in common).
3. For §2: the tabulation rule applied to the product's reference as well, giving its own n (8
   here), or one n for both.
4. Closure at 0.13 to 0.15 K once the tabulation is converged: whether 0.1 K stands, and whether
   I examine the rest.
5. The join at 1259 to 1263 mbar (§4): left, or the part layer smoothed with the rest.

## 6. Still open from REPORT_24_step3e

- §11c waits for the HITRAN collision-induced absorption files in `docs/`.
- The variant fits run on; the first (`cassini_start_voyager`) has not ended. Their sections wait.
- Acceptance 1 with the prior mean set to zero, the restated suites, and the commit.

## 7. Timings

- The product at 4, 8 and 16 points per layer, three references and six runs: 801 s, a variant
  fit running beside it.
- `product_at_reference.py`: seconds. `product_tabulation_read.py`: about 3 minutes on the loaded
  machine.

## 8. Files since REPORT_24_step3e

New: `tests/step24_3/product_at_reference.py`, `product_tabulation.py`,
`product_tabulation_read.py`; `forward/step24_3_tab*`; `reports/step24_3/product_tabulation.log`;
this note. Changed: none.
