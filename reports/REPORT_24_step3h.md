# REPORT 24, Step 3h: the stratosphere off the equator, diagnosed

SPEC_24 v0.17 section 11o. 8 December 2026. Nothing is committed. The variant fits are stopped and `voyager_fit_5`
is not started.

**The finding.** The fit's own model and the product agree off the equator, within 0.2 K at every row. The rows
are 14 to 42 times tighter than the prior and the fit meets every one of them at its own latitude. What fails is
between the rows: a row is taken as the gradient at one latitude, the rows stand 10 deg apart where the data do,
and the state varies over 2.5 to 5 deg. Between two rows the model's gradient is free, and it does not follow the
data there. The residual statistic is read at the rows only, so it does not show this.

Of the review's three cases it is nearest the second: the row's width, in latitude. It is not the first, and not
the weight of the third; the third's "the residual statistic hides it" does hold.

Latitudes planetographic, planetocentric in parentheses, unless a table says otherwise.

## 1. Closure off the equator (item 1)

`tests/step24_3/rows_off_equator.py`, logs `reports/step24_3/rows_off_equator_cassini.log` and `_voyager.log`.

The fit's own model temperature is the balance the rows use, `dT/dphi = w s + a T`, integrated along each isobar of
a row's layer from the reference's latitude, where it starts at the product's value, and averaged over the layer
as the row's operator averages. The product is its section read at the same pressures with the same average.
The rows' `h` recomputed here equal the fit's own at its final state exactly.

`cassini_fit_1`:

| group | row width (mbar) | fit's model minus product, largest (K) | product minus retrieved, RMS and largest (K) | observed minus the fit's row, RMS (K/deg) | observed minus the product's gradient, RMS and largest (K/deg) |
|---|---|---|---|---|---|
| Fletcher 110 mbar | 58 to 207 | 0.15 | 1.7, +3.5 | 0.028 | 0.075, -0.21 |
| Fletcher 330 mbar | 176 to 619 | 0.18 | 2.2, +3.2 | 0.027 | 0.067, -0.16 |
| Sinclair 145.1 mbar | 76 to 279 | 0.07 | 1.1, +1.5 | 0.053 | 0.065, -0.13 |
| Sinclair 2.1 mbar | 0.68 to 6.5 | 0.08 | 8.4, +14.6 | 0.020 | 0.109, -0.26 |
| Sylvestre 10 mbar | 4.8 to 21 | 0.10 | 2.9, +4.8 | 0.014 | 0.069, -0.15 |
| Sylvestre 1 mbar | 0.48 to 2.1 | 0.21 | 5.0, +12.4 | 0.011 | 0.124, -0.30 |

- **The fit's model and the product are the same field.** The largest difference at any row is 0.21 K.
- **The product's gradient at a row's latitude** is read from the section's 2.5 deg grid, so it is a mean over
  5 deg. It equals the row where the model's gradient is smooth (Sinclair 2.1 mbar at 45.8 N (40 N): observed
  -0.412, the row -0.411, the product -0.420 K/deg) and not where the model's gradient turns within 5 deg (at
  55.5 N (50 N): -0.431, -0.427, -0.169).

## 2. Which case holds (item 2)

**Not case 1.** Section 1: the model and the product agree within 0.2 K.

**Not the weight.** Each row's error against the prior's standard deviation of the same model gradient, K/deg:

| group | the row's own error, median | with the correlated parts, median | the prior's sd, median |
|---|---|---|---|
| Sinclair 2.1 mbar | 0.067 | 0.070 | 2.91 |
| Sylvestre 10 mbar | 0.205 | 0.207 | 2.87 |
| Sylvestre 1 mbar | 0.111 | 0.112 | 3.29 |
| Sinclair 145.1 mbar | 0.064 | 0.094 | 1.24 |
| Fletcher 110 mbar | 0.174 | 0.174 | 1.39 |
| Fletcher 330 mbar | 0.174 | 0.174 | 0.76 |

The stratospheric rows are 14 to 42 times tighter than the prior. The fit follows them: observed minus the row is
0.011 to 0.020 K/deg RMS. (At the equator the prior's sd is zero: the balance weight vanishes there.)

**Not the level registration or the latitude convention.** The rows' `h` and the product are compared here over the
same pressures and on planetocentric latitude, and agree where the gradient is smooth.

**The rows' spacing against the state's scale** (`tests/step24_3/rows_between.py`, `rows_between.log`). Between
adjacent rows of a group, the change of the retrieved temperature against the change of the fit's model:

| group | row spacing (deg, planetocentric) | model's change minus the retrieved one per gap, RMS (K) | largest (K) | model's gradient minus the observed between the rows, RMS and largest (K/deg) | first row to last: retrieved, model (K) |
|---|---|---|---|---|---|
| Fletcher 110 mbar | 4 | 0.33 | +0.72 | 0.08, +0.23 | -6.1, -2.5 |
| Fletcher 330 mbar | 4 | 0.20 | +0.50 | 0.05, +0.18 | -2.0, -0.1 |
| Sinclair 145.1 mbar | 10 | 1.29 | +2.54 | 0.17, -0.42 | -5.4, -2.9 |
| Sinclair 2.1 mbar | 10 | 3.27 | +6.54 | 0.33, +1.30 | -15.0, -3.7 |
| Sylvestre 10 mbar | 5, two gaps of 10 | 1.62 (4.33 over the two) | +6.03 | 0.26, +1.10 | -14.0, -6.2 |
| Sylvestre 1 mbar | 5, two gaps of 10 | 1.70 (4.42 over the two) | +5.00 | 0.34, +1.32 | -12.7, -2.5 |

One gap, Sinclair 2.1 mbar from 45.8 N (40 N) to 55.5 N (50 N):
- the retrieved temperature falls 4.4 K; the two rows' gradients, -0.41 and -0.43 K/deg, give -4.2 K across it;
- the fit's model meets both gradients, and between them its gradient is +0.57 K/deg at 45 N and +0.75 at 47.5 N
  (planetocentric), so the model rises 1.3 K across the gap.

The same turn stands at the same latitudes in Sylvestre's 1 and 10 mbar layers (the gap from 43 to 53 N,
planetocentric). The misses add up poleward: the model's stratosphere stays near 140 to 145 K to 65 N while the
data fall to 124 to 129 K. That is the 3 to 17 K of the review.

What sets the model's gradient between the rows I have not established: it is whatever the prior and the other
rows leave there. Where rows stand 4 deg apart the miss per gap is 0.2 to 0.7 K.

**The statistic.** `acceptance.log`'s residuals and the misfit over expected are formed at the rows' latitudes only.
They are right as far as they go and say nothing about the field between rows.

**Why the rows stand 10 deg apart.** `sample_deg` is the larger of 4 deg and the dataset's median spacing (section
11i item 3), so that rows are no denser than the data. A row is then the gradient of a local fit through bins 10 deg
wide, used as the gradient at a point.

## 3. `voyager_fit_4` at the equator, 2.1 mbar (item 3)

`tests/step24_3/voyager_at_sinclair.py`, `voyager_at_sinclair.log`. Sinclair's row width, 2.29 in `ln p` about
2.1 mbar (0.68 to 6.5 mbar), a uniform mean in `ln p`.

| quantity | K |
|---|---|
| Sinclair, the equator, Cassini epoch | 140.15 ± 0.88 |
| less his Table 2's 7.1 ± 1.2: 1980 by his retrieval | 133.05 |
| `voyager_fit_4`'s product at the equator over that width | 125.25 (125.81 over the latitudes within 5 deg) |
| `voyager_fit_4` minus the 1980 value | -7.80, 6.5 times the table's 1.2 K |
| `cassini_fit_1`'s product over that width, minus Sinclair | +0.05 |

The 7.8 K is on the Voyager side, as the review read it. I have not looked into where in Lindal's profile it
comes from.

## 4. `voyager_fit_4`'s IRIS rows (item 4)

| level | row width (mbar) | fit's model minus product, largest (K) | product minus retrieved, RMS and largest (K) | observed minus the fit's row, RMS (K/deg) | model's change minus the retrieved one per gap, RMS and largest (K) | first row to last: retrieved, model (K) |
|---|---|---|---|---|---|---|
| 110 mbar | 88 to 138 | 0.47 | 2.4, +4.2 | 0.031 | 0.65, -1.61 | -11.2, -6.9 |
| 290 mbar | 231 to 364 | 0.22 | 1.9, -3.0 | 0.014 | 0.44, -1.10 | -3.6, -3.1 |
| 730 mbar | 582 to 916 | 0.06 | 2.1, +2.8 | 0.030 | 0.35, -0.68 | -1.8, -1.1 |

The Voyager fit shares the mechanism at a smaller size: its rows are 4 deg apart, with three gaps of 8 deg, and the
largest misses are in those gaps (1.1 K RMS at 110 mbar). It has no stratospheric rows. The model and the product
agree within 0.5 K.

The run used the code as it stands for `voyager_fit_4`'s final state; the rows' operator is not among the changes
of sections 11n and 11o.

## 5. The two changes that went ahead

- **The composition check** (`refrac.reduce.composition_closure`): a declared partner that fits is accepted, also
  where another species fits; refused where the share species states no uncertainty or the declared partner does
  not fit. The 32 registered files rebuilt after it are equal in every value: 703 variables, no
  difference (`reports/step24_3/unchanged.log`). `cassini_ref_125i` is not run: the variants are held.
- **The part layer above the first node** is smoothed with the rest, as the one below
  (`estimation/reference.py`). The product is not remade yet: it waits with the rest.

**Registered level files** that hold `points_per_layer` under its old meaning: `fits/voyager_fit_2/voyager_fit_2_level.nc`,
`fits/voyager_fit_2/voyager_fit_2_reference_31s_level.nc`, `fits/voyager_fit_3/voyager_fit_3_level.nc`,
`fits/voyager_fit_4/voyager_fit_4_level.nc`. Making each again needs the product's reference's n, which the rule
finds with forward runs from each fit's final state. Not done: held with `voyager_fit_5`. `voyager_fit_4` is to be
kept as the record, so its file's remaking wants a word: made again in place, or left with the old fit.

## 6. For ruling

1. **How a temperature row stands in latitude.** The measurements say the fault is the row taken at a point with
   rows as far apart as the data. Two ways to close it that I can see, neither tried:
   - the row's operator averaged over the row's width in latitude (the bin, or the local fit's window), as it is
     already averaged over its width in pressure;
   - or rows at the state's own spacing from the same local fit, with their errors correlated as the fit makes them.
2. **Acceptance.** A check of the product against each dataset's temperatures between its rows, of the kind in
   section 2's table, would have caught this; none of Step 3's acceptances does.
3. **The Voyager equator at 2.1 mbar,** 7.8 K under the IRIS value Sinclair's table implies: whether it is examined
   before `voyager_fit_5`.
4. **`voyager_fit_4`'s level file** (section 5).

## 7. Timings

| job | seconds |
|---|---|
| the rows' measure, `voyager_fit_4` | 201 |
| the rows' measure, `cassini_fit_1` | about 900, most of it reading the control file (three profiles reduced under the base wind, in a copy) |
| the rebuild check | about 1,300 alone; longer beside the other jobs |

## 8. Files

- Code: `src/casspian/refrac/reduce.py`, `src/casspian/tools/estimation/reference.py`.
- Tests, new: `tests/step24_3/rows_off_equator.py`, `rows_between.py`, `voyager_at_sinclair.py`.
- Logs under `reports/step24_3/`: `rows_off_equator_cassini.log`, `rows_off_equator_voyager.log`,
  `rows_between.log`, `voyager_at_sinclair.log`; the arrays in `rows_off_equator_*.npz`.
