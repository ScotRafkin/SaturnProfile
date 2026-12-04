# REVIEW 24, Step 0: the pre-execution report

Reviewing agent, 4 December 2026. On `reports/REPORT_24_preexecution.md` (40072 bytes) and
`reports/step24_0/`. **Accepted as a report.** It is careful, it reads the papers and the code
rather than the specification's expectations, and it stops where it should. Twelve findings need
rulings; my recommendation and the reason follow each. Nothing here is acted on until the author
rules.

**Checked against the sources.**
- The radio rows are `∫ w Δs dφ` only: `radio.py` (`delivered`, the `path_integral` of the unit
  weight) and `driver.py` (`linearize`, its docstring). Finding G stands as stated.
- Schinder's drawn bars, the three profiles' tops at 0.1 mbar (148.4 to 150.0 K), Rev 125I's end at
  159.5 mbar, Sinclair's equatorial 2.1 mbar values (140.15 and 138.68 K), Fletcher's 269 rows per
  level in the cells wholly inside the window, and Sayanagi's 404 vertices at 0.1 deg agree with my
  own independent readings.
- **Correction to my own readings:** in Sinclair's Fig. 8 the fixed vertical stroke through every
  marker (±0.70 K, ±1.12 K) is not the error bar; the capped segments are. Sinclair's Table 2
  (140.1 ± 0.6, 138.8 ± 0.7 K) confirms the report. My sealed sigma column for Sinclair is wrong and
  is withdrawn; my temperatures are unaffected.

## Rulings needed, with recommendations

**A. Fletcher's months.** Recommend option 1: rows from the key's cells wholly inside the window,
each dated by its cell's span of `Ls`. Reason: it meets §1 item 1 exactly without guessing a
calendar month. The within-window check loses one cell of resolution at 27 April 2010; a comment.

**B. The February 2010 equatorial limb data.** Recommend option 2: Sylvestre's Fig. 7 squares as
rows, Guerlet 2018's contours as a check only. Reason: the squares are the data at the nine observed
latitudes with their own errors; a contour crossing between those latitudes is the map's
interpolation, not a datum, and an isobar meets two or three of them. The cost is the earlier of
two reductions, which Guerlet calls only "slightly" updated.

**C. Errors for Revs 125I and 125E.** Recommend the report's proposal: Rev 123E's bars serve all
three, factor 1, the reason in each scalars file, as the Voyager 1 profiles take the Voyager 2
curve. The reference rule then picks Rev 123E (it ties on errors and is the deepest).

**D. Rev 125I ends at 160 mbar.** Recommend: it is a target above 160 mbar only, and in the
reference swap (Step 3 acceptance 7) its comparison is reported above 160 mbar only.

**E. Gradient errors for binned data.** Recommend the report's proposal: where a row table carries a
`temperature_uncertainty_K` column, the gradient's error is the stated errors carried through the
same local fit; where it carries none, the scatter, as now. Reason: §3 rule 4 requires the source's
own error, and binned data have no scatter to give. A column is the standard form, so no key;
`voyager_fit_4` is unchanged because its table has no such column. Named as a Step 3 deliverable.

**F. Two papers missing.** For the author: Garcia-Melendo et al. (2011, Icarus 215, 62) for the CB2
level, and Fletcher et al. (2007) for the far-infrared functional derivatives. Until they are in
hand: the row width is the width in `ln p` of the source's own functional derivatives at half
maximum, read from its figure (Sinclair 2014 Fig. 5 for his levels); where a paper states a range
(the limb sets, 1 to 2 scale heights), the middle of it in `ln p`, with the range in a comment. A
width is part of the operator, not an error, so the generous end of §3 rule 4 does not apply.

**G. The equatorial linearization.** This is the important one. Recommend: write the missing term.
- The radio and stability rows carry the shear's direct term only. Near an equatorial reference the
  term left out, the wind term's change with the state, is the larger: 0.24 K against 0.031 K at
  10 mbar on the path Rev 123E to Rev 125I (report §7 risk 1). On Voyager's long paths it was
  1 percent, which is why SPEC_23 could leave its reference-wind part out.
- A Gauss-Newton fit with a Jacobian that misses most of the response may still converge in the
  mean, but its posterior covariance, which is the delivered uncertainty, is formed from the same
  rows and would be wrong. That is an error in the method, not a refinement, so materiality does
  not excuse it.
- "The machinery as it stands" was meant to test whether the fit is general. The test has found
  where it is not; fixing that is the specification's purpose.
- Scope: the derivative of the wind term with respect to the whole state, the shear and the
  reference wind, since it is one term. Step 3 deliverable, with a finite-difference check against
  forward runs, and acceptance 1 restated: one linearization of `voyager_fit_4` at its final state
  under the new code, the change in its rows and in one solve's step reported. `voyager_fit_4`
  stays the delivered Voyager answer unless that change exceeds materiality, in which case the
  author decides on a refit.
- Risks 2 and 3 (targets within 2 deg carry little shear; weak stability authority beside the
  reference) are the data's limit, already §0a item 1. Comments.

**H. One date and one `Ls` in the run files.** Recommend the report's proposal: the base, target
and product runs carry the reference sounding's own date and `Ls`, with a comment; the fit's wind
and level files carry the window as an interval. §1 item 2 is reworded to say so. Reason: no number
depends on it, and changing the model's reader for a label is not worth a ruling of its own.

**I. The two limb sets.** Recommend one table: both are in Sylvestre's Fig. 7 by one algorithm,
each row keeping its own date. Reason: as two datasets no gradient row spans 20 to 25 N and the
north loses 4 to 6 K of sd to the prior alone; the simultaneity ruling already accepts soundings
months apart in one fit.

**J. Rows above the fit's top.** Recommend: no row above the fit's top, and `top_Pa` unchanged.
- The limb rows at 0.1 and 0.01 hPa are not written. That leaves the limb at 10 and 1 hPa.
- For a radio profile whose source states an assumed boundary, no rows within one scale height of
  it (pressures below `e × p_b`, 0.27 mbar here). Reason: there the profile is the assumption, and
  the report shows the common error is material only above 0.3 mbar. This replaces a rank-one term,
  so no new error code. The `sigma_b` rule of §4 stays for the rows below.

**K. Overlapping bins.** Recommend: rows only from bins that do not share spectra, chosen by a rule
that names no source: bins whose centers fall on multiples of the bin width counted from the equator
(Sinclair 10 deg: 0, ±10, ±20; Fletcher 4 deg: 0, ±4, ±8). Fletcher's duplicates at two spectral
resolutions are kept as separate rows unless the paper says one is derived from the other; Step 1
reports how many there are.

**L. The radio error interpolation.** Recommend: the code stands (linear in `ln p` in sigma) and
§4 is reworded. Reason: changing `on_curve` would change the Voyager profiles' kind T.

## Further, each with a recommendation

1. **Representativeness of limb rows (§11 item 5, held for this report).** Recommend: none applied
   to rows from retrievals smoothed over a scale height or more, so the `zonal_mean` key is not
   needed. Reason: `sigma_rep` was sized on the layering of full-resolution radio profiles, which a
   smoothed retrieval averages out; the one measurement of longitudinal structure in the sources,
   Guerlet's 2.5 K peak to peak at 0.5 hPa (0.9 K rms), gives results within 0.2 K of none (report
   §9). Cited as the basis, not as a tuning.
2. **Sayanagi's rows.** The report proposes a row at every vertex, 0.1 deg, about 350 rows at 4 m/s
   each. I recommend rows every 0.5 deg until his table arrives. Reason: the curve comes from
   correlating strips of a 0.1 deg map, and cloud features span several pixels, so neighboring
   vertices are not independent; 350 independent rows at 4 m/s would outweigh every other wind
   constraint. 0.5 deg is the Voyager table's spacing. No row inside a bridged stretch (report §3).
3. **Lopsided errors** (Sinclair's widened bars, Sylvestre's Table 2): the larger half, by §3
   rule 4.
4. **Group labels:** the data file's stem, with acceptance comparing numbers, not label strings.
5. **Moves:** `hydrostatic_height` and the general stage two to `tools/profile_inputs.py`, `read_csv`
   to `lib/io.py`, and the local fit and its derivative from `tools/iris/` into
   `tools/estimation/`.
6. **The 7.1 K:** Sinclair's Table 2 gives 2009 minus 1980; SPEC_24 §0b and Step 3 acceptance 9 are
   corrected to say so, with 2010 minus 1980 = 5.9 ± 0.7 K beside it.
7. **For later, not this specification:** the stratosphere above 1 mbar is uncertain by 9 to 17 K in
   absolute temperature because the radio's own `sigma_rep` sits at its 15 K cap (report §6 and
   §9). That is `voyager_fit_4`'s value and belongs to the Monte Carlo specification.

## What proceeds

On the author's rulings, SPEC_24 goes to v0.3 and Step 1 has the go in full. Without them, Step 1
can begin for Schinder, Sinclair, Sylvestre and Sayanagi once C, D and K are ruled.
