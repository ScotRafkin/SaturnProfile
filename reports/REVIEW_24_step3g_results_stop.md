# REVIEW 24, Step 3g results: the stratosphere off the equator. Stop

Reviewing agent, 8 December 2026. Raised by the author on `reports/figures/step24_3_equator.png` and
`step24_3_cassini_minus_voyager.png`. Read with `step24_3_profiles.png`,
`step24_3_infrared_absolute.png`, `step24_3_cassini_minus_voyager_wind.png`,
`reports/step24_3/acceptance.log` and `infrared_absolute.log`. Follows REVIEW_24_step3g.

**Verdict.** The equatorial profile is real and physically plausible. The Cassini minus Voyager
difference repeated at every latitude above 20 mbar is not. The infrared rows contradict it, by
3 to 17 K, more so toward the pole. In addition, the fit reports those same rows as fitted, so the
fit and the product disagree off the equator, where closure has never been measured.
`cassini_fit_1`'s product is not deliverable above about 20 mbar off the equator until this is
diagnosed.

Latitudes planetographic, planetocentric in parentheses.

## 1. The equator: real and plausible

- **In the data.** All three radio profiles as reduced, Rev 123E, 125I and 125E, carry it
  independently: about 86 K from 60 to 15 mbar, a rise of about 50 K between 10 and 4 mbar, about
  143 K above (`step24_3_profiles.png`).
- **It is Saturn's equatorial oscillation.** Schinder et al. (2011) published these profiles as
  evidence of the descending equatorial thermal structure.
- **The infrared agrees where it meets the radio:**
  - at 2.1 mbar, Sinclair minus the radio is within 0.5 to 1.9 K at the three profiles;
  - at 10 mbar, Sylvestre agrees within 1 to 4 K;
  - Guerlet's 2010 contours at 1 and 10 hPa agree within 0.9 to 3 K.
  - The one outlier is Sylvestre at 1 mbar against Rev 123E and 125I, 7 to 9 K. It is from one
    limb row against two of the three profiles and is a comment.

**Against Voyager at the equator.** A ±20 K difference is plausible for two phases of an
oscillation of ±10 K or more. One check fails, though. Sinclair's Table 2 gives the equatorial
2.1 mbar difference, 2009 minus 1980, as 7.1 ± 1.2 K. The delivered difference over his row width is
14.9 K. The Cassini side agrees with Sinclair's 2009 to 2010 values within 1 K, so the 8 K excess is
on the Voyager side. `voyager_fit_4` reads 125 K at 2.1 mbar, about 8 K colder than the IRIS 1980
value his table implies. At 2 mbar, Lindal's profile is within a few scale heights of the top
temperature its reduction assumed, and the radio's `sigma_rep` is large there. It should be measured
against IRIS, not assumed.

## 2. Off the equator: not plausible

- **The pattern.** In the Cassini minus Voyager section, +10 to +22 K at 1 to 5 mbar and −10 to
  −22 K at 7 to 15 mbar appear in the same layers from 85 S to 85 N. They exceed the combined
  posterior sd (RMS 1.4 to 2.1 sd in every band, `acceptance.log`).
- **Why it is not physical.**
  - The two epochs are one Saturn year apart, both near equinox (Voyager 1980 to 1981, Cassini 2009
    to 2010). The seasonal forcing is nearly the same, so a global difference of 20 K is not
    expected.
  - The equatorial oscillation is confined to about 15 to 20 deg of the equator. It does not
    repeat at 50 N or 70 S.
- **What it is.** Both products carry their equatorial reference's vertical structure to every
  latitude above about 20 mbar. Voyager's reference is smooth; Cassini's carries the oscillation.
  The difference of the two references then appears at every latitude.
- **The data say otherwise** (`step24_3_infrared_absolute.png`, `infrared_absolute.log`):

  | dataset | delivered minus retrieved, by latitude |
  |---|---|
  | Sinclair 2.1 mbar | the delivered field is flat near 140 to 145 K from 50 S to 70 N; the data fall from 140 K at the equator to 122 K at 70 N. +3 K at 50 S, +7 K at 20 to 50 N, +15 to +17 K at 60 to 70 N |
  | Sylvestre 10 mbar | −2 to −4 K from 20 S to 50 N, +5 to +9 K at 60 to 80 N |
  | Sylvestre 1 mbar | +1 to +4 K to 50 N, +9 to +18 K at 60 to 80 N |
  | Fletcher 110 mbar | 0 at 60 S rising to +4 K at 65 N |

  The tropospheric rows (Fletcher 110 and 330 mbar, Sinclair 145 mbar) are met within 1 to 3 K. The
  failure is in the stratosphere and grows toward the north pole.
- **Thermal wind does not stand in the way.** At 50 N, a gradient of 0.5 K/deg along an isobar needs
  only about 7 m/s of shear per scale height. The fit could reproduce the observed stratospheric
  gradients cheaply.

## 3. The finding that needs diagnosis: the fit says it fits these rows

`acceptance.log` gives the temperature rows' residuals at the fit's final state as RMS 0.020 K/deg
for Sinclair 2.1 mbar (largest 0.061), and 0.011 to 0.014 K/deg for Sylvestre. Their misfit over
expected is 1.51, 0.04 and 0.01. The product, by contrast, misses Sinclair's drop between 50 and
70 N by about 0.5 K/deg, eight times the largest residual the fit reports. Both cannot hold. One of
the following is the case:

1. The fit's own model of the temperature off the equator differs from the product's section, and
   closure (acceptance 5) is measured only at the two equatorial targets, so nothing tests it
   elsewhere.
2. The rows' model gradient is formed at other levels or latitudes than the product is read at:
   the level registration, the row width of 2.29 in ln p, or planetographic against planetocentric
   latitude.
3. The rows carry so little weight that the fit's model need not follow them, and the residual
   statistic is read in a way that hides it.

Item 1 would be a coding or physics fault of the same kind as Step 3f's, and the most important to
rule out. Under the materiality rule, a difference of 3 to 17 K is a spec matter whatever the cause.
The same machinery serves `voyager_fit_4`, so the Voyager product may share the fault; its
stratospheric rows are fewer, so it may not show it.

## 4. The wind difference

The Cassini minus Voyager wind is inside the combined posterior sd everywhere
(`step24_3_cassini_minus_voyager_wind.png`), including about −150 m/s at 100 mbar at the equator.
Above 100 mbar at the equator, the posterior sd is 460 to 800 m/s at 10 mbar. There the wind is not
determined at all, and a difference means nothing. That is honest, and a comment.

## 5. Decision for the author

**Diagnose before more fitting.** Recommend:
1. Measure closure off the equator: the fit's model temperature against the product's section at
   every temperature row's latitude and level, and the product's gradient against each row.
2. Find which of §3's three cases holds.
3. Measure `voyager_fit_4`'s product at the equator at 2.1 mbar against the IRIS 1980 value of
   Sinclair's Table 2.
4. Hold the Voyager refit (`voyager_fit_5`) and the variant fits until the diagnosis is ruled. The
   composition check's fix and the smoothing of the upper part layer may go ahead: they change no
   fit.

*Reason:* a refit or a variant runs about 5 hours each, and each would carry the fault if it is in
the shared machinery. The diagnosis reads existing results and should take minutes to an hour.

## 6. For the coding agent

> REVIEW_24_step3g and REVIEW_24_step3g_results_stop; SPEC_24 v0.17 §11o. The author's rulings on
> Step 3g: `voyager_fit_4` refitted as a new fit, `voyager_fit_5`, with `voyager_fit_4` kept as the
> record; the composition check accepts the declared partner where it fits; the part layer above the
> first node smoothed as the one below. Also the correction of REVIEW_24_step3g §2 item 3: every
> registered level file made again under the new meaning of `points_per_layer`.
>
> Stop first, if the author approves the hold. The product's stratosphere off the equator disagrees
> with the infrared rows by 3 to 17 K (Sinclair 2.1 mbar, Sylvestre 10 and 1 mbar), worst toward the
> north pole, while `acceptance.log` reports those rows fitted to 0.02 K/deg. Hold `voyager_fit_5`
> and the variant fits (stop `cassini_start_voyager`). The composition check's fix and the upper part
> layer may go ahead. Report, changing nothing else:
> 1. Closure off the equator: at every temperature row's latitude and level, over its row width,
>    the fit's own model temperature at its final state against the product's section; and each
>    row's observed gradient against the fit's model gradient and against the product's gradient.
> 2. Which holds: the fit's model and the product differ; the rows' model gradient is formed at
>    other levels or latitudes than the product is read at (level registration, row width,
>    planetographic against planetocentric); or the rows' weight lets the fit ignore them and the
>    residual statistic hides it. Give each stratospheric row's weight against the prior's.
> 3. `voyager_fit_4`'s product at the equator over Sinclair's 2.1 mbar row width against the 1980
>    value his Table 2 implies.
> 4. The same measure as item 1 for `voyager_fit_4`'s IRIS rows.
