# SPEC 23. Cloud-tracked winds and the reference wind

Version 1.0, 3 December 2026. Author of record: S. Rafkin. **Status: closed, 3 December 2026. Step 0 and
Step 1 accepted (REVIEW_23_step0, REVIEW_23_step1). The product of `voyager_fit_4`, read with the
spline, is the delivered answer for the Voyager epoch.**
Depends on SPEC_19, SPEC_21, SPEC_22 (closed at v1.0) and
`docs/CASSPIAN_Wind_Estimation_Design_Note_2026-11-05.md` v0.9, §3 and §10 item 2.

## 0. Purpose

Until now the fit has estimated the shear and held the reference wind at the cloud-tracked curve,
with no uncertainty. This specification makes the reference wind part of the estimate, and brings the
cloud-tracked winds in as what they are: observations of the wind at a level that is not well known.

- **A third observation type: a wind at a level.** It serves the Voyager cloud winds now and any
  later wind measurement (Cassini cloud winds at several levels, Doppler winds, a probe) without
  change.
- **The reference wind enters the state** with a prior of its own. The delivered wind then carries
  an uncertainty that includes it. Today that part is zero, which cannot be right for a result
  judged on winds within 10 percent.
- **A new fitted wind, `voyager_fit_4`,** read with the spline from its first pass, so the fit and
  its product use one reading (SPEC_22 §3b). Its stability rows retire the five layers left over
  the adiabat in the delivered product.

Not here: Cassini or HST winds (other epochs), time, Pioneer 11, the Monte Carlo. The 100 mbar
isobar's radius is reported as a check and enters no fit (§1 item 8). Protocol as SPEC_04 §0. No regression:
the forward model does not change. Lindal's registered files are untouched. Reports, reviews and
figures to disk under `reports/`.

**What to expect.** Delivered temperature should hardly move: the cloud wind changes it by 0.14 K at
most (status note of 8 October). What moves is the wind and its stated uncertainty.

## 1. Design

1. **The observation: a wind at a level, given as a plain table** (author, 2 December). The data
   are a table of the source's measured values: latitude, wind and its uncertainty, one row per
   measurement, as the IRIS temperatures are given. Every row is an observation. The fit reads no
   flag and asks nothing about which values are observed. Where there are no data there are no rows.
   - **Only the model is restricted to the kinds.** A kind W file is the wind a run reads, on a grid,
     with its gaps bridged and its poles filled. The fit is a tool outside the model and takes
     observations as tables. The wind tool is not changed and no kind W file is written for
     observations.
   - For this source: the 260 rows of the table with their `u_rms`, made once from
     `vasavada_saturn_winds.txt` by leaving out the two rows that file marks as fake, and kept,
     tracked, beside it in `data_static/winds/`.
   - **Where a wind came from** is found by the chain that exists: the fitted wind file records the
     hash of its control file, which names the table and its property file, whose comments give the
     source, the pages, the level and what the error is. Nothing is embedded in a kind file for it.
2. **The operator** is the model's wind at the observation's latitude and level: the reference wind
   plus the shear integrated in `ln p` from the state's reference level, read as the forward model
   reads it. It is linear in the state and exact, so it needs no forward run.
3. **The level belongs to the data.** The state's reference level stays the wind file's node
   (39810.7 Pa). It is a coordinate, not a statement about clouds. The cloud winds' level is a
   property of their source, with a range (§2). Their nominal level is the middle of that range in
   `ln p`.
4. **The reference wind in the state.** One coefficient array in latitude on its own B-spline
   basis, zero at the poles as the shear is. Its latitude step follows its own correlation length
   (no more than half of it), not the shear's.
5. **Its prior carries no observation, and has two scales** (author, 2 December). The state is the
   whole wind at the reference level, not a perturbation. The mean is zero in the rotating frame of
   the run's rotation; it cannot be the cloud curve, which is now data. The covariance is stated in
   wind, since balance says nothing about the wind at one level, and it is the sum of two parts:
   - a **broad** part, long in latitude and large, which the data on either side of a gap determine;
   - a **jet** part, short and smaller, for the jets about that background.

   A zero mean with one short scale would pull the estimate toward zero across a gap: near half the
   edge values in the middle of the ring shadow, which is not a sensible guess at the equatorial
   jet. With two scales the estimate in a gap relaxes to the local large-scale wind, and its
   uncertainty there is the jet part's amplitude. No observation is used twice: the background is
   estimated in the same solve. To be looked at again when another epoch's winds can supply a
   climatological mean.
6. **Errors,** each by what the observation is and never by its name:
   - **The source's own error,** written in its data at ingest: the uncertainty column of the
     carries. The bins are taken as independent. The source's smoothing correlates neighboring bins,
     but its `u_rms` is the scatter of features and overstates the error of a bin mean by about the
     same factor, so no correlation is modeled and no length is an input. The basis is in a comment.
   - **The uncertain level,** by the rule and the code already built for IRIS (design note §4;
     `gradient.py`): the error includes the operator's change across the level's range, as
     `d d^T / 12` for a uniform range. For a wind, `d` is the shear times the range in `ln p`, so it
     is evaluated at the current state and remade each pass. One level serves every latitude, which
     is also how the Monte Carlo will draw it (item 10). No length and no form is an input.
   - **No representativeness term.** The cloud winds are zonal means, and the type says so.
   - **Robust weighting and the consistency check** as for every group.
7. **No observation twice.** One reduction of the Voyager images is the data: Sanchez-Lavega, Rojas
   and Sada (2000), Table II. The Smith et al. (1982) points and the Ingersoll and Pollard (1982)
   curve are the same images and are not observations. They are drawn for comparison only.
8. **The 100 mbar isobar's radius is a reported check, not an observation** (author, 2 December).
   The slope of an isobar measures the wind at that isobar, and SPEC_17 found the delivered surface
   7 to 8 km high south of the equator. The delivered radius is compared with what was measured at
   the four occultation points, not with what Lindal's Fig. 9 computes between them. Nothing of it
   enters the fit. Whether an isobar's radius becomes an observation type is for the specification
   that brings in the Cassini occultations: it would be a general type, any occultation's own
   radii, and its error is correlated with the same occultation's temperatures.
9. **How the temperature rows see the reference wind.** The balance weight depends on the wind
   through the curvature terms. Step 0 sized it: 0.05 K at most for 10 m/s, and 0.17 K at 3.0 S for
   a 50 m/s change in the ring shadow. **No derivative is written** (REVIEW_23_step0 ruling 2): the
   temperature and gradient rows are remade by the forward runs each pass, as now. The coupling is
   left out of one pass's solve and of the posterior covariance. Step 1 reports how far the
   reference wind moves after the first pass.
10. **The level and the Monte Carlo.** The reference level stays a Monte Carlo parameter (design note
    §11 item 4): each member draws the cloud level within its range and rebuilds its wind. Nothing is
    built for that here.

No key unless code reads its value. Every amplitude, length, form and range is an input with its
basis in a comment. Nothing accepts only one source or one file name.

## 2. First values

First guesses from physics and from the source, to be varied by the Monte Carlo. Step 0 confirms or
replaces those marked with a dagger from the paper and the data.

| Input | First value | Basis |
|---|---|---|
| cloud level, range | 0.5 to 1 bar | Sanchez-Lavega et al. (2000) §5, after Tomasko et al. (1984): the tracers "somewhere between about 0.5 and 1 bar" outside storms |
| cloud level, nominal | 0.71 bar | the middle of the range in `ln p`; computed, not an input |
| source error | the table's `u_rms` | the standard deviation of the measurements in each 0.5 deg bin (their Eq. 6); median 10.6 m/s. It overstates the error of a bin mean and is kept as it is |
| reference wind prior, mean | zero | no observation in the prior |
| broad part: amplitude, latitude correlation | 200 m/s; 30 deg, Matérn 5/2 | the equatorial jet is about 470 m/s and tens of degrees wide |
| jet part: amplitude, latitude correlation | 60 m/s; 2 deg, Matérn 5/2 | the mid-latitude jets stand 50 to 100 m/s above their surroundings; 2 deg, basis step 1 deg, since a 1.5 deg step lowers the 77.9 N jet's peak by 15 m/s (REPORT_23_preexecution §3) |

### 2a. The keys and variables, in full

The rule (author, 2 December; SPEC_13 §2a item 3). A key, parameter or variable exists only if its
value must be passed to code that computes or selects with it. Information that is merely useful is a
comment. Two consequences:
- **Datasets differ in their properties, and the keys do not grow with them.** Every wind dataset
  has the same one property the fit needs, its level's range; a dataset whose level is known gives a
  range of zero width. Nothing is added to describe a particular source.
- **No code checks for a key it does not compute with.** A reader does not require, test or branch
  on descriptive information.
 This is the whole list. **A key or a variable beyond
it needs a ruling first;** Step 0 proposes names and says if one of these is not needed after all.

| Where | Key | Why code needs it |
|---|---|---|
| the source's property file (`data_static/winds/sanchezlavega2000.toml`) | the level's range, low and high, one key, as `iris_properties.toml` holds IRIS's | the level error and the nominal level are computed from it |
| the fit's control file, the reference wind's prior | broad amplitude; broad latitude length; jet amplitude; jet latitude length | the covariance. They replace `spread_ms`, which a control file with a held reference wind keeps |
| the fit's control file, one entry per wind dataset | the table; its property file | the path of the table to read, and where its level's range is |
| the fit's control file | the vertical reading of the fit's forward runs, linear where absent | `voyager_fit_3`'s control file must still give `voyager_fit_3` |

That is eight keys, one of them replacing an old one.

**Computed by a stated rule or fixed in code, with the basis in a comment, and not keys:**
- the nominal level (the mean of the range's ends in `ln p`) and the level error (`d d^T / 12`);
- the correlation form of both parts of the prior (the shear prior's `latitude_form`, already a key);
- the reference wind's basis step (half the jet length);
- the independence of the bins;
- the withheld bands of acceptance 6 and the comparison files (Smith, Ingersoll and Pollard), which
  belong to the test script.

**Comments only:** the source's citation, pages and quotations; what `u_rms` is; the smoothing
window; the navigation error; the history of the 398 mbar assignment; the epoch notes.

**No new variable, no schema change and no change to the wind tool.** The wind file's reference wind and its uncertainty
already exist and now hold fitted values. The level file, kind `profile` and the section are as
SPEC_22 left them. The existing `[observation_level] value_Pa` of the source's property file is left
as it is: older tools read it, and the fit does not.

**What Step 0 measured** (REPORT_23_preexecution). Placing the cloud wind at 707 mbar in place of
398 mbar moves the wind by 13.4 m/s at most, within 10 deg of the equator, and by 1.4 m/s RMS at
mid-latitudes. The level error is 0.4 m/s at the median. Under the two-scale prior the ring shadow
is 400 to 410 m/s with an sd of 51 m/s in the middle; the poleward ends have an sd of 60 to 84 m/s.
The Smith points in the shadow, unused, sit 51 m/s below that estimate, most of it an offset between
the two reductions.

## 3. Step 0: sizing, before anything is built

**Done and accepted (REVIEW_23_step0).** `reports/REPORT_23_preexecution.md`. No code changes. Numbers come from the paper
(`docs/Sanchez-Lavega_etal_cleanPDF.pdf`), the data files and `voyager_fit_3`.

1. **The source, read.** The level and its range as the paper states them; the smoothing window in
   degrees; what `u_rms` is and whether a count per bin is recoverable; the navigation error. Each
   with the page it comes from. These go into the property file's comments, not into keys. With
   them: whether taking the bins as independent with `u_rms` is a fair error for a bin mean (§1
   item 6), as one number against the paper's own estimate.
2. **The data as rows.** How many observed bins, their latitudes, the gaps (the ring shadow, the
   small gaps, the poles), and that no bridged value is among them.
3. **The basis.** The cloud curve projected on the reference wind's basis at the first step: the
   residual against the bins' errors. If the residual exceeds the errors, the step that brings it
   under them.
4. **The gaps under the prior.** For the first values of §2, the posterior mean and sd of the
   reference wind across the ring shadow and at the poleward ends, from the cloud rows alone. A
   linear calculation, no fit. Drawn with the Smith points in the shadow, which are not used, and
   beside the same calculation with the jet part alone, so that what the broad part does is seen.
   If the two-scale estimate in the shadow is not credible, say so and propose values.
5. **The level change, sized.** From `voyager_fit_3`'s shear: the map of the change in the wind when
   the cloud wind is placed at 0.71 bar in place of 398 mbar, and the level error it implies by
   latitude.
6. **The temperature rows and the reference wind** (§1 item 9): the change in delivered layer-mean
   temperature at the three targets for a 10 m/s change of the reference wind, and whether the
   linear operator carries it.
7. **The 100 mbar radii, as a check** (§1 item 8): at each occultation latitude, what was measured
   and its error; the delivered radius under `voyager_fit_3`; the miss in units of that error.
8. **The fit's forward runs with the spline:** what changes in the driver, and the cost of a pass.
9. **The keys** (§2a): the names proposed for the eight, any of them found unnecessary, and any
   further key or variable the build would need, each with what code would do with its value.
10. **Anything that blocks.**

## 4. Step 1, after Step 0 is ruled

**Deliverables.**
1. The observation type, in `tools/wind/estimation/`, with its reader, operator and errors (§1
   items 1 to 6).
2. The reference wind in the state with its prior (§1 items 4 and 5). A control file with zero
   spread and no wind observations behaves as now, so `voyager_fit_3`'s control file gives
   `voyager_fit_3`.
3. `fits/voyager_fit_4/`: `voyager_fit_3`'s observations, errors and shear prior, with the cloud
   winds added and the reference wind freed; the spline reading in every forward run; the
   tabulation rule and the stability rows as SPEC_22 left them.
4. Its product as SPEC_22 defines it: the level file, the derived reference, the four runs and the
   section. The wind file's uncertainty is the posterior sd of the whole wind.

**Acceptance (`tests/step23_1/accept_step23_1.py`, under `reports/step23_1/`).**
1. **Lindal's registered files and answer unchanged;** `voyager_fit_3`'s linearization equal in
   every value under the new code.
2. **Synthetic, before real data.** A known reference wind and shear, sampled as the cloud bins and
   the radio targets are with their errors: the recovered reference wind within its posterior sd at
   the bins, and the truth inside two posterior sd across the gaps.
3. **The fit converges** under the existing stopping rule, with `n` found by the tabulation rule.
4. **Stability:** no layer of the wind grid over the normal adiabat in the product's section or
   runs, read with the spline, and the least stable within 0.002 of it.
5. **Closure** at the three targets within 0.1 K on layer means, the fit and the product on one
   reading.
6. **Reported, not bounded.**
   - Each group's misfit over expected, the cloud winds among them.
   - The change from `voyager_fit_3` in wind and in delivered temperature. Expected: temperature
     under 0.5 K to 1 mbar; the wind by 13 m/s at most within 10 deg of the equator and a few m/s
     elsewhere (Step 0), apart from the gaps, where the bridge gives way to the prior. A change well beyond
     either is reported before anything else is done.
   - **A band of cloud winds withheld** (20 to 30 N, and the bins nearest the ring shadow on each
     side) and predicted from the rest, against the posterior sd. It calibrates the uncertainty the
     fit states in a gap.
   - The posterior sd of the wind at 1 bar, 100 mbar and 10 mbar against latitude.
   - The margin between delivered levels.
   - How far the reference wind moves after the first pass.
   - The ring shadow and the poleward ends drawn again with the 2 deg jet length.
   - The delivered 100 mbar radius against the measured one at the four occultation latitudes, beside
     Step 0's.
7. **For the author, absolute first.**
   - The four profiles with both hydrogen adiabats, then delivered minus observed.
   - The fitted reference wind against latitude with its posterior sd, the cloud bins with their
     errors, and the Smith points and the Ingersoll and Pollard curve for comparison.
   - The section: zonal wind shaded under labeled temperature contours. Its difference from
     `voyager_fit_3`'s product in temperature and in wind.
   - The wind's posterior sd as a section.
   - The stability margin to 0.2 mbar.

   Latitudes planetographic, planetocentric in parentheses.

The reference swap is not repeated: SPEC_22 settled it, and the new type does not involve the
reference profile.

## 4a. Step 1 accepted; SPEC_23 closed

REVIEW_23_step1; author, 3 December. `voyager_fit_4` replaces `voyager_fit_3` as the delivered wind.

- **Acceptance 2 reworded.** "The truth inside two posterior sd across the gaps" is read
  statistically: over the gap nodes and the draws, the RMS of (recovered minus truth) over the
  posterior sd no more than 1, and no more than 5 percent of values beyond two sd; the same in each
  named gap. Measured 0.315 and 0.1 percent.
- **Results.** Posterior sd of the wind at 1 bar: 7 m/s at data between 10 and 60 deg, 14 m/s within
  10 deg of the equator, 58 m/s in the ring shadow, 71 m/s poleward of the last rows. The ring shadow
  378 to 417 m/s. No layer of the wind grid over the adiabat. Closure 0.041 to 0.047 K. Delivered
  temperature moved by 0.15 to 0.34 K at the profiles and 0.70 K at most in the section. `n = 2`;
  2.8 h.
- **Accepted without diagnosis:** the wind above 100 mbar at 2.5 S moved by 22 to 44 m/s, where 13
  was expected; the expectation covered the level change only.

## 5. Notes

1. **What this does not do.** One level of wind data cannot constrain the shear. The equatorial
   shear aloft stays the prior's and the temperature data's until winds at two levels exist, which
   is Cassini.
2. **The frame.** A change of rotation period changes the wind's numbers and not the physics: the
   balance depends on the absolute rotation, and the run's rotation and wind files are checked
   against each other. Winds are stated in System III.
3. **The cloud winds' error is generous on purpose.** `u_rms` is the scatter of features, not the
   error of their mean. It is kept, by the rule that the budget is not tuned on one dataset.
5. **The equatorial wind above 100 mbar is weakly determined** (REVIEW_23_step1 §3; author, 3
   December). The balance weight is `2 Ω_abs sin φ`; the wind's own term does not remove the factor
   `sin φ`, and on the equator the shear is tied to the curvature of temperature, a real constraint
   and a weak one. The posterior sd within 10 deg of the equator is 61 m/s at 100 mbar and 330 m/s
   at 10 mbar (medians). Without a measurement of the wind there, only dynamics constrains it. **For
   the specification that brings Cassini and the Monte Carlo:** a bound on the equatorial wind or
   shear stated in wind, so that the spread is wide and still physical.
4. **The design note** is amended to v0.10 with this specification: the level offset, the product
   as the fit's posterior, stability at every delivered latitude, the tabulation rule, the spline
   reading and the wind observation type.

## 6. Ruled by the author, 2 December

1. **The cloud level is 0.5 to 1 bar, nominal 0.71 bar,** the mean of the two in `ln p`, in place of
   the 398 mbar assignment.
2. **The reference wind's prior has two scales** (§1 item 5), for now. It is looked at again when
   another epoch's winds are in hand.
3. **The cloud error is the table's `u_rms`,** not divided by the root of a count.
4. **The 100 mbar radii are reported only.** No dependence on one dataset enters the fit; winds at
   another epoch must work with no occultation at all.

## 7. Revision history

- v0.1, 2 December 2026: first draft.
- v0.2, 2 December 2026: accepted with the author's rulings: the cloud level from the source; a
  two-scale prior for the reference wind; `u_rms` as the error; the 100 mbar radii a reported check
  only.
- v0.3, 2 December 2026: the keys and variables listed in full (§2a), on the author's check. The
  cloud bins independent and the level error common to every latitude, as IRIS's is, so that
  neither needs a length or a form as an input.
- v0.4, 2 December 2026: Step 0 accepted (REVIEW_23_step0). The observation file holds the source's
  rows and nothing else, so no flag is read; no derivative of the temperature rows with respect to
  the reference wind; the jet length 2 deg; the level change as measured. The key names: `range_Pa`;
  `broad_amplitude_ms`, `broad_latitude_correlation_deg`, `jet_amplitude_ms`,
  `jet_latitude_correlation_deg`; `data`, `properties`; `vertical_reading`.
- v0.5, 2 December 2026: the observations are a plain table, as IRIS's are, not a kind W file; only
  the model is restricted to the kinds. The wind tool is unchanged. Nothing is embedded in a kind
  file for provenance.
- v1.0, 3 December 2026: Step 1 accepted (REVIEW_23_step1) and the specification closed.
  Acceptance 2 reworded; the equatorial wind aloft recorded as weakly determined, for the Monte
  Carlo.
