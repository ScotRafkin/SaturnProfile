# REVIEW 23, Step 0. Cloud winds and the reference wind, sized

Reviewing agent, 2 December 2026. Report: `reports/REPORT_23_preexecution.md`, with the figures
`step23_0_reference_wind.png` and `step23_0_level_change.png`. Specification:
`docs/specs/SPEC_23_Cloud_Winds.md` v0.3.

**Accepted. Nothing blocks Step 1.** The report is careful and corrects two of my numbers. Its four
points are ruled in §2, with the author's remarks of 2 December. Three of the rulings change the
specification, which is at v0.4. The author agreed to all of it on 2 December.

## 1. What Step 0 found

- **The two-scale prior does what it was meant to** (author: it looks a lot better than one scale,
  which looks especially poor). Across the ring shadow it gives 400 to 410 m/s with an sd of 51 m/s
  in the middle, 4 to 10 m/s below the present bridge. The jet part alone falls to 248 m/s.
- **The level change is small.** Placing the cloud wind at 707 mbar in place of 398 mbar moves the
  wind by 13.4 m/s at most, near the equator, and 1.4 m/s RMS at mid-latitudes. I had estimated 40
  and 10 from typical shears. `voyager_fit_3` has little shear between those levels. The level error
  is 0.4 m/s at the median against 10.7 m/s for the source's own.
- **The error budget for a bin mean is 1.8 times the paper's own** (7.6 against 4.2 m/s per degree).
  Generous, as intended.
- **The poleward ends** get sensible means and an sd of 60 to 84 m/s, where the delivered wind's
  uncertainty is now zero.
- **A pass is about 17 minutes;** `voyager_fit_4` should take about 3 hours.
- **The 100 mbar radii, as a check:** the southern surface is 6 to 7 km high, 1.5 errors of 4 km. It
  was 7 to 8 km under hypothesis 1. Nothing of it enters a fit.

## 2. Rulings on the report's four points

1. **The level change.** The expectation in acceptance 6 is the report's §5: 13 m/s at most within
   10 deg of the equator, a few m/s elsewhere. The 40 m/s was mine and was wrong.
2. **The temperature rows and the reference wind: no derivative is written.** The rows are remade by
   the forward runs each pass, as now.
   - The coupling is 0.05 K for 10 m/s and 0.17 K for a 50 m/s change in the ring shadow, against a
     radio floor of 0.3 K and a materiality bound of 1 K.
   - Leaving it out of one pass's solve costs nothing in the answer: the cloud rows fix the reference
     wind in the first pass, exactly, and the runs of the next pass see it.
   - Leaving it out of the posterior covariance means the temperatures say nothing about the
     reference wind (they could say almost nothing) and the reference wind's uncertainty does not
     reach the temperature's (0.17 K at most).
   - Step 1 reports how far the reference wind moves after the first pass. If it moves by more than
     10 m/s where there are data, that is reported before anything else.
   - The same for the gradient rows' wind term. Noted for the Monte Carlo, whose linear shortcut
     would miss this coupling.
3. **The observations are the table's rows, at their own latitudes, in a file that holds nothing
   else** (the author's point 4, which is right).
   - A kind W file is a wind at a stated level on the file's own grid (SPEC_08). The source's
     observation file is the table's 260 rows at their own latitudes with their `u_rms`, at the
     source's level. No bridged value, no polar value, no resampling.
   - Then every value in the file is an observation, and **nothing asks which values or which
     column are observed.** The fit reads no provenance flag.
   - The present built input mixes rows with a bridge and a polar rule because a run needs a wind
     everywhere. A fit does not. Resampling also moved values by up to 26 m/s on the jets' flanks.
   - It is made once from the table by the wind tool and kept beside the table in
     `data_static/winds/`, tracked, as the registered profiles are: a product of the source's own
     ingest, from which the general tools start.
   - If the wind tool cannot write a file of rows on their own latitudes without a gap rule, or a
     reader demands pole values of every kind W, say what the smallest change is before making it.
4. **The key names** are accepted as proposed, with the eight unchanged.
   - `data` stays: it is the path of the file the fit is to read, which is a value code needs. What
     goes, by ruling 3, is any reading of flags inside that file.
   - `properties` stays, for the level's range, as `[gradient]` has it.
   - **Where the wind came from** (the author's point 3) is in the file itself: a kind file embeds
     the build file it was made from, comments included, with the hashes of its inputs. The property
     file's comments are corrected in Step 1 (they say the source states no pressure; it does).

## 3. Two further points

1. **The jet length becomes 2 deg, the basis step 1 deg.** At 1.5 deg the basis lowers the 77.9 N
   jet's peak by 15 m/s, which is 0.99 of its error and about 15 percent of that jet. At 1 deg the
   largest residual is 0.69 of the error. It is a change of one value, not a key. Step 1 draws the
   ring shadow again with it; the mean there rests on the broad part and should hardly move.
2. **The Smith points in the ring shadow sit 51 m/s below the estimate, and they are the only
   measurements there.** Nine points, 10.3 S to 7.5 S, at 1.8 posterior sd RMS. The report finds
   most of it is an offset between the two reductions (46 m/s just south of the shadow, where both
   have data), leaving 20 m/s. They stay unused, for two reasons: taking only the points of one
   source that fall in another's gap is a rule for one dataset, and the two reductions disagree by
   more than either's error where they overlap. **But the delivered wind in the shadow may be high by
   several tens of m/s,** and the posterior sd of 51 m/s is the honest statement of that. For the
   author to know; no action proposed.

## 4. The driver with the spline (report §8)

Accepted as listed. The gradient rows' wind term and `balance_weight` keep reading the wind's value
linearly, which differs from the spline by 0.25 m/s at most. A comment in the code says so. The
tabulation rule's comment is corrected to second order.

## 5. Message for the coding agent

> REVIEW_23_step0 accepts Step 0; SPEC_23 is at v0.4 and Step 1 has the author's go. (1) The
> expectation for the level change is your §5. (2) No derivative of the temperature or gradient rows
> with respect to the reference wind: remade by the forward runs each pass, as now; report how far
> the reference wind moves after the first pass. Also confirm in your report that the kind W file
> embeds its build and property files with their comments, so a user can see where the wind came
> from. (3) The observations are the table's 260 rows at
> their own latitudes with `u_rms`, in a kind W file that holds nothing else, made once by the wind
> tool and tracked beside the table in `data_static/winds/`. Every value in it is an observation; the
> fit reads no provenance flag. If the tool cannot write that file without a gap rule, or a reader
> demands pole values, say what the smallest change is before making it. (4) The eight keys as you
> named them. (5) The jet length is 2 deg and the basis step 1 deg; draw the ring shadow again. (6)
> The driver's four changes as your §8; correct the property file's comments with the pages. The
> Smith points stay unused. Then Step 1 as SPEC_23 §4, to acceptance. Stop and report.
