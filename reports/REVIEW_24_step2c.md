# REVIEW 24, Step 2c: the boundary rule, the identity, the adiabat, Sayanagi's table

Reviewer's report on `reports/REPORT_24_step2c.md` (10,119 bytes), with `reports/step24_2/acceptance.log`,
`adiabat_rev123e.log` and `.csv`, `transfers_unchanged.log`, and `data_static/winds/sayanagi2013_cb2_20100907.csv`
and `.toml`. Answers REVIEW_24_step2 §6 under SPEC_24 v0.7 §11e. 4 December 2026.

## 1. Verdict

**Step 2 accepted; commit it once the author agrees to items 3.1 and 3.2 (both recommended as built).**
Eight of eight checks pass as logged. The boundary rule does what §11e item 2 asks, the identity's
cause is found, and the steep layers near 1 bar are inside the tracing's reading error. One fix
is recommended to Sayanagi's widths (§3.3). It belongs to the Step 1 addendum (§11d item 5) and
does not hold Step 2.

## 2. What was checked

| item | result | reviewer's reading |
|---|---|---|
| Boundary rule, `source_boundary_temperature` | built | Refused unless kind T states a temperature boundary; closure mode refuses it; Lindal's and Kliore's runs untouched. As ruled. |
| Check 3 again | PASS | Top 0.000 percent, 1 mbar -3.151, 10 mbar -3.475, deep -3.507 to -3.511. The difference from the deep value now decays from zero at the top, as a held temperature should. The added condition (top within 0.001 percent) is accepted. |
| Check 5 again | PASS | Top levels 146.545 and 146.427 K, the same as under the paper's composition; identity 6.3e-3 K; margin unchanged. Delivered minus Rev 125I's own anchor fell from 4.2 to 4.1 K RMS, largest 19.4 to 18.8 K. |
| Checks 1 and 6 again | PASS | 219 variables, and 88 transfers with 15,530 variables, no difference. |
| Pressure identity | resolved | Composition read at the run's own pressures gives 1.08e-8 K; temperature differs by under 5e-5 K. The cause is the reading at the anchor's tabulated pressures, as supposed. A comment, no change. |
| Stability margin | resolved | `kappa` already uses the mixture, helium included. Over 912 to 1380 mbar Rev 123E is subadiabatic as a whole (slope 0.321 against `kappa` 0.335 to 0.348; 1.24 K colder than the adiabat at 1380 mbar). The two negative layers are 0.125 K and 0.023 K, inside the 0.14 K reading error of two traced points. A comment. |
| Check 8, Sayanagi's table | PASS | 89 rows, winds equal to his file, error median 14.1 m/s (8.4 to 46.3). See §3.3. |
| `data_static/composition/README.md` | done | As ruled. |

On the stability margin, the report cautions that a stability row placed on every pair of traced
points would mostly measure the tracing. That is right. Step 3's stability rows sit on the wind
grid and are read with the spline, not on traced points, so the caution is already met. It goes into
the record.

## 3. For ruling

### 3.1 Which temperature is held (report §7.1): yes or no

The coding agent holds the traced top-level temperature (146.45, 150.13 and 149.13 K at
0.10233 mbar), not the literal 150 K. **Recommendation: keep it as built.**
- The redo's purpose is to change the composition and nothing else. Holding the traced value
  reproduces the source's profile under its own composition and isolates the composition's effect.
  That is why the top's change is exactly 0.
- The literal 150 K is stated at 0.1 mbar, not at the tracing's top level. Holding it there would
  replace a reading with a value stated at a different pressure, and would add the reading
  difference to the composition change.
- This matches the author's words: the original boundary condition, with the pressure following
  from it.

**Comment, for the Step 3 report:** Step 1 read the curves' tops as 148.44, 149.71 and 149.99 K
(REPORT_24_step1, line 55). This report gives 146.45, 150.13 and 149.13 K at 0.10233 mbar, which
differ by -2.0, +0.4 and -0.9 K. The pressure difference is 0.023 in ln p, too small to account for
2 K at Rev 123E. This is probably a difference between the curve's endpoint and the first level of
kind T, but it should be explained. It is not material: no rows lie above 0.27 mbar, and by
0.27 mbar a 2 K difference at the top has shrunk to about 0.7 K.

### 3.2 Two attributes on kind T (report §7.2): yes or no

`boundary_temperature_K` (read by code, as the gate) and `boundary_pressure_Pa` (not read).
**Recommendation: keep both.** They are attributes, not variables, so §7's rule of no new variable
in any kind still holds. Together they are the source's stated boundary, a temperature at a pressure,
recorded with the data, and half of that pair would be an incomplete statement. Listed in
`docs/CONTROL_FILES.md` at the spec's close with `source_boundary_temperature`.

### 3.3 Sayanagi's widths near 40 N (report §7.3): decision needed

At three rows (40 to 41 N planetocentric) the half-depth walk crosses into a second trough next to
the first. The resulting widths, 35 to 46 m/s, exceed his own estimate of 20 to 30 m/s. §11d
item 3 asks for the width of **the trough through the table's speed**, so these rows do not follow
the rule as written. Taking the error at about twice its size cuts each row's weight by about
four, on three of 89 rows.

**Recommendation: fix the walk.** On each side, walk out from the trough's minimum and stop at
half depth or at the first local maximum of the signal, whichever comes first.
- If one side stops at a local maximum before reaching half depth, double the other side's
  half-width.
- If both sides stop that way, no row.
- Report the rows that changed, before and after.

This is part of the Step 1 addendum and does not hold Step 2.

The alternative is to keep the merged widths as a deliberately generous error. That has precedent
(§3 rule 4), but it departs from the rule the author approved.

**Comment:** the gray scale is taken as linear in the correlation signal, because the figure has no
scale bar. A ratio of widths at half depth does not change under a linear scale, but would under a
nonlinear one. To be stated in the table's property file, beside the basis of the error.

## 4. Message for the coding agent

> Step 2c is reviewed (reports/REVIEW_24_step2c.md). Step 2 is accepted, 8 of 8, with your added
> condition on the top level in check 3. [Author's rulings on 3.1 and 3.2.] If both are as built:
> commit Step 2 and its state row.
>
> Sayanagi's table, as part of the Step 1 addendum (SPEC_24 §11d item 5), reported with Step 3:
> 1. [Author's ruling on 3.3.] If the fix: measure the width within the trough through the table's
>    speed. On each side walk out from the trough's minimum and stop at half depth or at the first
>    local maximum of the signal, whichever comes first. If one side stops at a local maximum before
>    half depth, use twice the other side's half-width; if both do, no row. Report the rows that
>    changed, before and after, and redraw the widths over Fig. 14b.
> 2. Add to the table's property file, beside the error's basis, that the figure's gray scale is
>    taken as linear in the correlation signal (the figure has no scale bar).
>
> For the Step 3 report, explain the difference between the tops Step 1 read (148.44, 149.71 and
> 149.99 K at the curves' tops) and the top levels held now (146.45, 150.13 and 149.13 K at
> 0.10233 mbar). Report only.

## 5. The author's rulings, and his question (4 December)

Rulings: 3.1 as built; 3.2 as built; 3.3 the fix, with the condition that it is a general rule
applied alike to every row and to any source of the same kind, not a treatment of particular rows.
Written into SPEC_24 v0.8 §11f.

**3.1, the size.** The traced value held at the top differs from the literal 150 K only at the
top. The change there is 0 against +2.4 percent, which falls to about 0.8 percent at 0.27 mbar and
less below. The -3.5 percent of the deep profile is a different effect: it comes from the composition
and is the same under either choice.

**The tops, explained, and the Step 3 item withdrawn.** Rev 123E's traced profile falls 2.0 K over
its first 0.023 in ln p (146.45 K at 0.10233 mbar, 144.44 K at 0.10471), which is the boundary's own
transient. Carried up to 0.1 mbar at that slope it gives 148.45 K, which is Step 1's 148.44 K. The
two readings agree.

**Is there a dislocation against Voyager or expectation?** Checked by the reviewer in his own
workspace: the three Cassini profiles under the model's composition (`change_<profile>.csv`), against
Lindal's Voyager 1 egress at 3.0 S under the same composition, at common pressures. Nothing
committed.

| p (mbar) | Rev 123E | Rev 125E | Rev 125I | Voyager 1 egress, 3.0 S | Rev 123E minus Voyager |
|---|---|---|---|---|---|
| 1000 | 132.0 | 133.3 |  | 129.2 | +2.8 |
| 700 | 117.4 | 118.4 |  | 114.9 | +2.6 |
| 500 | 105.0 | 105.7 |  | 102.8 | +2.1 |
| 300 | 91.3 | 92.2 |  | 91.5 | -0.2 |
| 150 | 87.3 | 88.8 |  | 86.7 | +0.6 |
| 100 | 87.9 | 86.7 | 87.5 | 85.2 | +2.7 |
| 50 | 84.4 | 85.5 | 85.6 | 81.1 | +3.3 |
| 20 | 85.4 | 85.6 | 86.1 | 87.8 | -2.4 |
| 10 | 94.2 | 94.3 | 95.0 | 115.8 | -21.6 |
| 5 | 136.5 | 135.9 | 138.1 | 118.9 | +17.7 |
| 2 | 140.7 | 138.8 | 141.0 | 119.3 | +21.3 |
| 1 | 137.8 | 136.2 | 138.9 | 124.3 | +13.5 |

- **Troposphere, 150 mbar to 1 bar:** Cassini is 0 to 3 K warmer than Voyager at 3 S, inside
  Lindal's drawn bars there (about 3.5 K). Against the equatorial IRIS rows (within 5 deg) it is
  within about 3 to 4 K at 110, 290 and 730 mbar. **Undoing the composition moves Cassini toward
  Voyager:** at 1 bar the published profile is 4.6 K warmer than Voyager, the redone one 2.8 K.
- **The three Cassini profiles agree with each other** within about 1.5 K from 2 to 1000 mbar.
- **The stratosphere differs by up to 22 K,** with opposite signs at 10 mbar and at 2 to 5 mbar.
  That is the equatorial oscillation in the opposite phase, which is Schinder et al.'s (2011)
  finding, not a dislocation. Sinclair's CIRS minus IRIS of about 6 to 7 K at 2.1 mbar is smaller
  because a nadir retrieval averages over about a scale height, across both signs of this
  structure.
- **The open item stays the absolute level, not the comparison.** Both epochs use Lindal's 6 percent
  helium, so this comparison tests consistency only. The nominal helium sets both epochs'
  absolute temperature at the several-kelvin level, and its choice is for the Monte Carlo
  specification (§11b item 2).

## 6. Message for the coding agent, as ruled

> Step 2c is reviewed (reports/REVIEW_24_step2c.md) and ruled (SPEC_24 v0.8 §11f). Step 2 is
> accepted, 8 of 8, with your added condition on the top level in check 3. Holding the traced top
> temperature and the two boundary attributes on kind T stand as built. Commit Step 2 and its state
> row.
>
> Sayanagi's widths, as part of the Step 1 addendum (SPEC_24 §11d item 5), reported with Step 3:
> 1. One rule for every row, written as a general function (the width at half depth of a trough in a
>    one-dimensional signal) in a general module, which Sayanagi's ingest calls. Any later source of
>    the same kind uses the same function. No row or latitude is named in code. The rule: walk out
>    from the minimum of the trough through the table's speed on each side, and stop at half depth or
>    at the first local maximum of the signal, whichever comes first. If one side stops at a local
>    maximum before half depth, use twice the other side's half-width; if both do, no row. Then
>    divide by 2.355 and add 3.8 m/s in quadrature, as now.
> 2. Report every row whose error changed, before and after, and redraw the widths over Fig. 14b.
> 3. In the table's property file, beside the error's basis, state that the figure's gray scale is
>    taken as linear in the correlation signal (the figure has no scale bar).
>
> The Step 3 item on the profile tops is withdrawn: the traced profiles agree with Step 1's reading.
