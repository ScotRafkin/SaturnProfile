# REVIEW 24, Step 3h: the stratosphere off the equator, diagnosed

Reviewing agent, 8 December 2026. On `reports/REPORT_24_step3h.md` against SPEC_24 v0.17 §11o item 5
and REVIEW_24_step3g_results_stop. Nothing is committed; the variants and `voyager_fit_5` are held.

**Verdict: the diagnosis is accepted and it is good news for the shared physics.**
- The fit's model and the product are the same field off the equator, within 0.21 K at every row.
  The march, the heights and the product are not at fault.
- The fault is in how a temperature row stands in latitude. A row is the gradient of a local fit
  through a bin 10 deg wide, but it is used as the gradient at one point. The state varies over 2.5
  to 5 deg, so between rows the model's gradient is free, and it turns against the data.
- The residual statistic is formed only at the rows, so it could not see this.

Latitudes planetographic, planetocentric in parentheses.

## 1. What the measurements show

- **Not case 1.** Model and product agree within 0.2 K.
- **Not the weight.** The stratospheric rows are 14 to 42 times tighter than the prior's sd of the
  same gradient, and the fit meets them (0.011 to 0.020 K/deg RMS).
- **The mechanism, one gap shown.** Sinclair at 2.1 mbar, between 45.8 N (40 N) and 55.5 N (50 N):
  - both rows say about −0.42 K/deg, and the retrieved temperature falls 4.4 K;
  - the model meets both rows at their points, but between them its gradient is +0.57 to +0.75 K/deg,
    so the model rises 1.3 K across the gap;
  - the misses add up poleward, to the 3 to 17 K of the stop.
- **The same turn** stands at the same latitudes in Sylvestre's 1 and 10 mbar layers.
- **Where rows stand 4 deg apart** (Fletcher), the miss per gap is 0.2 to 0.7 K.
- **The Voyager fit** shares the mechanism at a smaller size: 1.1 K RMS in its 8 deg gaps at 110 mbar.

## 2. What it says about the design (for the author)

The prior's sd of the stratospheric gradient is 2.9 to 3.3 K/deg. Over 5 deg that allows ±15 K of
structure the data never asked for. That prior on temperature is not designed. It is what the wind
shear prior implies through thermal wind, and it is loose exactly where the data are sparse. This is
the second structural cost named in SPEC_T01 §0, now measured: the core has no physical prior on how
temperature varies in latitude.

It is also a lesson for the fork. SPEC_T01 §5.2 as drafted reads an infrared row at a point in
latitude, the same error. I have amended SPEC_T01 to v0.2 (§5 below) so that the branch does not
repeat it.

## 3. The agent's two proposals for the row operator

- **(a) Average the row's operator over its width in latitude** (the bin, or the local fit's window),
  as it is already averaged over its width in pressure. This is the correct operator: the row is a
  statement about the mean gradient over its window, so with windows that tile the data's span, the
  temperature change across each window is held. One rule for every dataset.
- **(b) Rows at the state's spacing, with correlated errors.** This produces more rows from the same
  information, and the correlations have to be right for it to be honest. It is more work and more
  places to go wrong.

Recommend (a).

## 4. The other items

- **Acceptance.** The check that would have caught this is the product against each dataset's own
  retrieved temperatures at every point, not only at the rows: the change between adjacent retrieved
  points against the product's change across the same gap, over the error of that change. Recommend it
  as a bounded acceptance: RMS of the normalized differences within two standard errors of 1, by
  dataset. The same check belongs in SPEC_T01.
- **The Voyager equator at 2.1 mbar.** `voyager_fit_4` is 7.8 K under the 1980 value Sinclair's
  Table 2 implies. `voyager_fit_4` has no stratospheric rows, so its product there is Lindal's profile
  carried by the fit. The likely cause is the reduction's assumed top temperature, a few scale heights
  above 2 mbar.
  - Recommend a short diagnosis before `voyager_fit_5`: where 2.1 mbar sits against Lindal's top, the
    boundary term's size there (`boundary_uncertainty`), and whether the 7.8 K is inside the product's
    own posterior sd at that level.
  - If it is inside the sd, it is a comment. If not, it is a finding about the data, and refitting
    first would be wasted.
- **The registered level files.** `voyager_fit_2`, `_3` and `_4` hold `points_per_layer` under its
  old meaning. `voyager_fit_4` is the record, and so are the others. Remaking them in place would
  rewrite the record.
  - Recommend: leave them as committed.
  - The current code must refuse to tabulate a product from a level file written before the change,
    identified by provenance the file already carries (a commit or version attribute), with a message
    that says why.
  - If no such attribute exists, say so and the author rules again. This keeps the record intact and
    keeps any file from being read under the wrong meaning.
- **The two changes that went ahead** (the composition check, the upper part layer) are noted. The
  rebuild's result is awaited in `unchanged.log`.

## 5. SPEC_T01 amended to v0.2 (the reviewing agent's own spec; unapproved)

- §5.2: the infrared operator averages over the row's footprint in latitude as well as in pressure. A
  retrieval's latitude bin, or a nadir footprint, is part of its operator.
- §8: the between-points check of §4 added as a bounded acceptance for P1 and P2.

## 6. Decisions for the author

1. **The row operator.** Recommend (a): averaged over the row's latitude window, as over its pressure
   width; one rule for every dataset. *Reason:* it is the correct operator for what a row measures,
   and it is the smaller change.
2. **Refit, and when.** Recommend: after (a) and the acceptance check are built, refit
   `cassini_fit_1` and fit `voyager_fit_5`, each once, then restart the variants. The fork's P0 needs
   no machine time, so the two can proceed side by side. *Reason:* the main line stays the fallback,
   and the fork's comparison should be against the main line at its best, not with a known operator
   error.
3. **The acceptance check.** Recommend it bounded, as in §4. *Reason:* it tests the field where the
   data are, not only where rows are formed.
4. **The Voyager 2.1 mbar.** Recommend the short diagnosis before `voyager_fit_5`. *Reason:* a refit
   cannot change a radio profile's top; if the offset is real, it is a finding to know first.
5. **Old level files.** Recommend: leave the records; the current code refuses them by their
   provenance. *Reason:* the record stays intact and nothing is read under the wrong meaning.

## 7. For the coding agent, once ruled

> REVIEW_24_step3h: the diagnosis is accepted; the shared physics is clean (model and product
> within 0.21 K off the equator). After the author's rulings:
> 1. A temperature row's operator averaged over its window in latitude (the bin, or the local fit's
>    window), as it already is over its width in pressure; one rule for every dataset. Show
>    `voyager_fit_4`'s and `cassini_fit_1`'s rows recomputed under it at their final states before
>    any refit.
> 2. A bounded acceptance added to Step 3: for each temperature dataset, the change of the product
>    between adjacent retrieved points against the retrieved change, over the error of that change;
>    RMS within two standard errors of 1, by dataset. Report it for `cassini_fit_1` and
>    `voyager_fit_4` as they stand.
> 3. Before `voyager_fit_5`: where 2.1 mbar sits against Lindal's top for the 3.0 S (2.4 S) profile,
>    the boundary term's size there, and the product's posterior sd there, beside the 7.8 K.
> 4. The registered level files of `voyager_fit_2` to `_4` stay as committed. The current code refuses
>    to tabulate from a level file written before the change of `points_per_layer`, identified by
>    provenance it already carries, with a message; if there is none, report it.
> 5. Then, on the author's word: refit `cassini_fit_1`, fit `voyager_fit_5`, restart the variants.
> 6. Still open: the rebuild in `unchanged.log`; §11c's pair strength; acceptance 1 with the prior mean
>    set to zero; the restated suites; the commit.
