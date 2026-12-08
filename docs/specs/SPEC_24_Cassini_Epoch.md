# SPEC 24. The first Cassini epoch: the equinox before the storm

Version 0.16, 8 December 2026. Author of record: S. Rafkin. **Status: accepted by the author at v0.2
with his rulings (§11). Step 0 accepted (REVIEW_24_step0) and ruled (§11a); Step 1 accepted
(REVIEW_24_step1); Step 2 stopped and ruled (§11b, REVIEW_24_step2_stop), resumed, reviewed and ruled (§11e,
REVIEW_24_step2; §11f, REVIEW_24_step2c), and accepted. §11a, §11b, §11e, §11f, §11g, §11h, §11i, §11j, §11k, §11l, §11m and §11n govern any older wording below.** §11c adds one sizing to Step 3; §11d replaces the cloud winds' table and
error on the source's reply.
Depends on SPEC_23 and SPEC_R2 (closed at v1.0); `docs/CASSPIAN_Cassini_Epoch_Brief_2026-12-03.md`,
`docs/CASSPIAN_Cassini_Survey_2026-12-03.md` and `docs/CASSPIAN_Cassini_Figure_Inventory_2026-12-04.md`.

## 0. Purpose

Fit one Cassini epoch on its own, exactly as the Voyager epoch was fitted, with the machinery as it
stands. Only each source's ingest is new. This is the test of whether the fit is general (brief §5).

- **The data come from published figures** (author, 4 December). The requests to the teams go out
  in parallel; anything that arrives later replaces the traced version as a better reduction of the
  same data, with no change to the fit.
- **The fit becomes general in the number of datasets.** A second temperature-row source, and a
  sixth, enter by an entry in the control file and a table with a property file, as the cloud winds
  did in SPEC_23. Nothing accepts one source or one file name.
- **A new fitted wind, `cassini_fit_1`,** and its product as SPEC_22 defines it.

Not here: the time coupling, the storm, the Monte Carlo, the Voyager IRIS rows of Sinclair et al.
(2014) (deferred, §1 item 6), an isobar's radius as an observation (no radii are published for these
soundings). Protocol as SPEC_04 §0. Lindal's and Kliore's registered files are untouched, and
`voyager_fit_4` stays the delivered answer for the Voyager epoch. Reports, reviews and figures to disk
under `reports/`.

### 0a. The limits, stated first

These are properties of the published data, not of the method. Each goes beside the product.
1. **Every radio profile is within 2.1 deg of the equator.** The absolute temperature away from the
   equator is carried there by the temperature gradients, through the latitudes where balance is
   weakest. Nine unpublished soundings in the window would remove this limit (the letter to Flasar
   and Schinder).
2. **There is no cloud wind south of 15 N or north of 70 N in the window,** the equator included. The equatorial and
   southern winds rest on the temperatures and the prior. SPEC_23 note 5 applies in full: the
   equatorial wind aloft is weakly determined.
3. **The southern stratosphere above 2 mbar has no data in the window.**
4. **The window is treated as simultaneous.** Its 1.3 years span 0.3 to 0.5 scale height of the
   equatorial oscillation's descent (Guerlet et al. 2018, Table 4). §11 item 1 says how far this can
   be checked.

### 0b. What to expect

- **Undoing the radio team's composition is material.** Their He/H2 = 0.11 by number gives a mean
  molar mass near 2.21 amu; the fit's forward composition, `voyager_fit_4`'s (§11 item 3),
  is near 2.135. Temperatures from the same refractivity scale nearly as the molar mass, so the
  delivered profiles should sit about 3.5 percent, about 5 K, below the published ones. This is the
  apples-to-apples step of brief §4, not an error.
- **The equatorial stratosphere should differ from Voyager's by several kelvin.** Sinclair et al.
  (2014, Table 2) find CIRS warmer than IRIS near 2 mbar at the equator by 7.1 ± 1.2 K in 2009 and
  5.9 ± 0.7 K in 2010. A difference of that size
  is the oscillation's.

## 1. Carried rulings

1. **The window** (author, 4 December): `Ls` 0 to 16.2, 11 August 2009 to 5 December 2010, the
   equinox to the storm's onset. A datum dated by a period is in the window if the whole period is.
2. **Simultaneity:** the uncoupled fit treats every datum in the window as simultaneous. Every datum
   keeps its own date, and its `Ls` in comments. The product records the window's range and no nominal
   `Ls`. Once the time coupling exists, the window and this assumption have no meaning.
3. **The refit without the early data is a reported check, not a rule** (4 December). As ruled it cannot be run;
   §11 item 1 gives the ruled replacement, reported at Step 3 acceptance 8.
4. **No future date** appears in any document. The model answers for any epoch the user chooses.
5. **`prefix` is optional** in every build section (4 December). Where absent, the default title is
   made without it, and `[stage_two]` takes its manifest slug from the output names.
6. **Sinclair's IRIS 1980 rows are deferred** (4 December). They are new data for a closed fit.
7. **The extraction is the coding agent's,** as repository tools, reproducible and committed. The
   reviewing agent checks a sample of points independently from the same PDFs (§9, Step 1 acceptance 3).
8. **Materiality:** a mean within a few kelvin, winds within about 10 percent; under about 1 K or
   5 percent is a comment unless it points to an error in coding or physics.
9. **Nothing is tuned to the present data.** Every amplitude, length and range is an input with its
   basis in a comment; first guesses are those of SPEC_21 and SPEC_23 unless this specification says
   otherwise.
10. **Observations enter the fit as plain tables with a property file;** only the model is restricted
    to the kinds (SPEC_23 v0.5). A key exists only if code computes or selects with its value
    (SPEC_23 §2a).
11. **Ingest is named for its data product; a general tool for what it does** (SPEC_R2).

## 2. The data

All papers are in `docs/Cassini Epoch/`. Latitude conventions as each source states them; Step 0
confirms each against the paper.

| Dataset | Source | Enters as | Window date (`Ls`) | Form | Error | Latitude |
|---|---|---|---|---|---|---|
| three radio profiles: Rev 123E 1.5 N, Rev 125I 1.5 S, Rev 125E 2.1 N | Schinder et al. 2011, Fig. 1; Table 1 | radio reference and targets, through kind N | 26 Dec 2009 (4.7); 27 Jan 2010 (5.8) | vector | drawn bars, thermal noise by Monte Carlo | planetocentric, at 1 bar (Table 1 note b) |
| T at 145.1 and 2.1 mbar, CIRS 2009 and 2010 | Sinclair et al. 2014, Fig. 8 | temperature rows | about 3 and 14 | vector | drawn, 1 sigma | planetographic |
| T at 110 and 330 mbar, monthly | Fletcher et al. 2016, Fig. 4, the window's months by color | temperature rows | September 2009 to November 2010 | vector | stated, 0.5 to 1.0 K | planetographic |
| equatorial stratosphere, 20 to 0.01 hPa, 20 S to 20 N | Guerlet et al. 2018, Fig. 3, the February 2010 map | temperature rows on isobars, from the contours | 13 Feb 2010 (6.3) | vector contours | from the text | Step 0 |
| northern stratosphere at 10, 1, 0.1, 0.01 hPa, 25 N to 80 N | Sylvestre et al. 2015, Fig. 7 | temperature rows | 23 Sep 2010 (13.8) | raster, traced | Table 2, text | Step 0 |
| CB2 cloud wind, 15 N to 70 N | Sayanagi et al. 2013: his own table (§11d), the profile of Fig. 15a | wind at a level | 7 Sep 2010 (13.3) | vector | per row from the width of his Fig. 14b signal, with 3.8 m/s navigation (§11d) | planetocentric |

**No observation twice.**
- Sinclair et al. (2013) Fig. 3 is the same 2.1 mbar data as Sinclair et al. (2014) Fig. 8. The later
  paper is used.
- Guerlet et al. (2011) Fig. 1 is the same limb data as Guerlet et al. (2018) Fig. 3, which the later
  paper calls slightly updated. The later reduction is used.
- Fletcher's supplementary GIFs are the time regression, not the retrievals. Cross-check only.

**The `Ls` of Sylvestre's sets.** The paper gives 7 and 12; this project's orbit gives 6.3 and 13.8
for the dates read. No computed value depends on it: the window holds both either way, and each lies
on the same side of `Ls` 8.8 under both. Step 0 reads the dates the paper gives for each set and
records the reason in a comment.

## 3. Reading the figures

**General tools, in `tools/figures/`** (proposed name; Step 0 confirms), named for what they do and
used by every source's ingest:
1. **Axis calibration from the tick marks,** linear or logarithmic, with the residual of every tick
   reported.
2. **Vector reading:** curves and markers selected by stroke color, dash pattern or marker shape,
   their coordinates taken exactly after calibration. The reading error is the stroke's half-width in
   data units.
3. **Raster tracing,** generalized from the tracing in `tools/lindal/radio_profiles.py` (SPEC_15).
   The tracing error is carried as observation error. That file then calls the general tool, and its
   output is shown unchanged.
4. **Contours on isobars:** where each contour line crosses a chosen isobar, a row at that latitude
   with the contour's value. Between contours nothing is read; the raster fill under them is not read.
5. **A color key:** a marker is assigned to a key entry if its color matches exactly one entry within
   a stated tolerance; otherwise it is dropped, and the count of dropped markers is reported.

**Reading rules, stated once, coded once:**
1. **A curve is read at the source's own resolution,** its bin spacing where it states one, or at its
   drawn points where the curve passes through points. Never finer: a smooth curve read densely
   counts one measurement many times.
2. **Contour rows are no closer in `ln p` than the source's vertical resolution,** for the same
   reason (the radio's layer averaging, SPEC_21 step 1, is the precedent). Step 0 proposes how the
   isobars are placed.
3. **Limb rows are written only where the source says its data govern.** Outside that range the
   retrieval returns toward its a priori, which for these sets is Lindal et al. (1985), a profile the
   project already holds. Where there are no data there are no rows (SPEC_23 §1 item 1).
4. **Errors are the source's own:** drawn bars at their levels; a value stated per dataset applied
   to every row; a stated range taken at its upper end, with a comment (generous on purpose, as
   `u_rms` was, SPEC_23 note 3).
5. **Latitude is converted to planetocentric** by `lib.latitude` on the ellipsoid the source states,
   or on the 1 bar ellipsoid (60268 by 54364 km) where it states none, with a comment.
6. **Every row keeps its date.** A file of rows from several dates carries the date per row.
7. **Any decision made by hand is coded in the source's ingest,** as SPEC_15 required.

**Each source's ingest** lives in a directory named for it (proposed: `tools/schinder2011/`,
`tools/sinclair2014/`, `tools/fletcher2016/`, `tools/guerlet2018/`, `tools/sylvestre2015/`,
`tools/sayanagi2013/`; Step 0 may group them). Each holds only what is that figure's: which curves,
which colors, which ticks, which hand decisions.

## 4. The radio profiles

**Ingest, as Lindal's and Kliore's.** The traced `T(p)` is turned back into refractivity against
radius by undoing the team's assumptions, and the model rebuilds temperature and pressure under its
own (brief §4 item 1). Their stated assumptions (Schinder et al. 2011 §2):
- **Composition:** H2 and He only, He/H2 = 0.11 by number; molecular refractivities 5.0558e-18 and
  1.3e-18 cm3 (Mohammed and Steffes 2003). The undo uses their refractivities, not
  `species_master.toml`'s; the redo uses the model's. Step 0 says how Lindal's undo obtains its
  refractivities and whether the shared function takes them from the source's scalars.
- **Gravity and rotation:** GM = 3.79312077e7 km3 s-2 (printed "kg3 s-2", a misprint, with a
  comment), Ω = 1.6378499e-4 rad/s, a = 60330 km, J2 = 1.6291419485e-2, J4 = -9.30059692e-4,
  J6 = 9.2794848e-5, from the Cassini navigation team's constants (Flasar et al. 2014 name them
  Jacobson et al. 2006). Transcribed as `data_static/harmonics/schinder2011.toml`. Not run with:
  the forward model's field is `null1981.toml`, as for every earlier run (§11b item 3).
  Ω is System III.
- **Wind and shape:** Sanchez-Lavega et al. (2000) at one level at the cloud tops, constant on
  cylinders, the northern profile used for both hemispheres. Not removable at this level and carried
  as error (brief §4 item 1). The reduction's kind W approximates it with the tools that exist; Step 0
  sizes the difference at these latitudes.
- **Geodesy:** no radii are published. Lindal's fitted 100 mbar and 1 bar surfaces are transcribed
  into the profile's scalars, as for the Voyager 1 profiles (SPEC_20). Step 0 sizes what a 20 km
  error in the anchor radius does to the reduced temperature; at these latitudes it should be a
  comment.
- **Latitude:** planetocentric at the 1 bar level, Table 1.

**The radio error rule, general.** Half a drawn bar is the 1 sigma at the pressure where it is drawn
(SPEC_15 ruling 3). Between bars the error is interpolated linearly in `ln p` in sigma, as the
existing code does (§11a item L); beyond the outermost bars the nearest bar holds. Written into
kind T at ingest (SPEC_21 §1 item 5). These bars are thermal noise only; the composition and wind
errors the paper names shift all profiles together, and the fit's floor and representativeness carry
the rest.

**The upper boundary rule, general.** These inversions start from an assumed temperature,
T = 150 K at 0.1 mbar, and every profile carries that assumption, not data, for about a scale height
below it. An error in the starting temperature decays downward as the pressure ratio. For any profile
whose source states such a boundary:
- `sigma_b(p) = sigma_boundary × (p_b / p)` for `p >= p_b`, added in quadrature to the profile's
  error in kind T at ingest;
- `p_b` and `T_b` are the source's, in its scalars file with the quotation;
- **`sigma_boundary = 15 K`,** the cap the error budget already gives stratospheric temperature
  anomalies (SPEC_21 §2), not a value from these data.

At 0.1 mbar the profile then carries 15 K, at 1 mbar 1.5 K, at 10 mbar 0.15 K. The error is in fact
fully correlated down the profile, and the fit's radio correlation (Matérn 3/2 over half a scale
height) treats it as partly independent. Step 0 sizes the difference against a rank-one term; if it
is material, a rank-one term is specified then. Lindal's and Kliore's profiles state no boundary and
are unchanged.

**Data placement:** `occul_data/schinder2011/`, files prefixed by the sounding (proposed
`rev123e`, `rev125i`, `rev125e`). Each profile has its own raw bundle, kinds C, T, D, G, R and W,
manifest and kind N, as the Voyager 1 profiles have.

## 5. The temperature rows and the cloud winds

**Temperature rows: one entry per dataset.** The fit's single `[gradient]` table becomes an array of
entries, as `[[wind]]` is. A single table is read as an array of one, so `voyager_fit_4.toml` is read
unchanged and its wind file's hash of that control file still holds. Each entry names its table, its
property file, its levels and its window (`sample_deg`, `gap_deg`, `levels_Pa` and `[systematic]`
keep their meanings, per entry).

**The vertical width of a row becomes a property of its data.** Today the operator's thickness, half
a scale height for IRIS (Conrath and Pirraglia 1983), is fixed in `gradient.py`. CIRS nadir
retrievals are broader, and limb retrievals differ again. The width goes into each dataset's property
file, required. `iris_properties.toml` gains it with IRIS's value and source. Step 0 confirms no
recorded hash covers that file; acceptance shows `voyager_fit_4` unchanged in every value.

**The limb sets' level registration** is an uncertain level by the rule already built (SPEC_21
§1 item 6): each source's stated altitude error divided by the local scale height gives each level's
range in `ln p`, computed by the ingest and written into the property file with its basis.

**Representativeness of limb rows: open (§11 item 5).** The rule today applies
`sigma_rep(p)` to every observation made at one place and none to zonal means. The limb rows are made
at one place. Applied as it stands, `sigma_rep` reaches its 15 K cap above about 1 mbar, where the
limb rows are the only data; but it was sized on the layering of full-resolution radio profiles, and
a retrieval smoothed over a scale height or more averages most of that layering out. Guerlet et al.
(2018) measure longitudinal waves of 2.5 K peak to peak at 0.5 hPa, an independent size for
comparison and not a tuning. Step 0 sizes both readings; the author rules before Step 3.

**CIRS composition.** The teams assumed He/H2 = 0.135. As rows of gradients along isobars, a bias
common to all latitudes largely cancels (brief §4 item 2); a bias that varies with latitude, most
plausibly through the ortho-para ratio, is carried by each dataset's systematic part. Comment.

**Fletcher's months.** The window's months are those wholly inside it, September 2009 to November
2010, chosen from the figure's own color key. Each month's retrieval at a latitude is a row: under the
simultaneity ruling they are repeated observations of one state, with independent random errors and
a shared systematic part. The consistency check will show if drift makes them disagree.

**Cloud winds.** Sayanagi's curve, read at his stated bin spacing (Step 0), as a plain table with a
property file, by SPEC_23's type unchanged.
- **The level's range is the source's.** Sayanagi calls CB2 the top of the cloud deck; where he gives
  no pressure, Garcia-Melendo et al. (2011) give 350 to 500 mbar for the same camera and filter. Step 0
  reads both. The Voyager cloud winds sit at 0.5 to 1 bar (SPEC_23 ruling 1). Within one epoch the
  difference is only a level. Between epochs the same tracers would sit at different assigned levels,
  so **any Voyager to Cassini wind comparison is made at a common pressure, never "at cloud level".**
- **The error,** the text's 2 to 4 m/s at one latitude, taken at its upper end for every row (§3
  rule 4; §11 item 4).
- System III, planetocentric, so nothing is converted.

**Data placement (proposed; Step 0 confirms against SPEC_00 §2):** temperature rows and their
property files in `data_static/temperatures/`, the wind beside the Voyager table in
`data_static/winds/`. The IRIS rows stay where they are (SPEC_R2: no data moves).

**What moves out of Lindal's ingest** (SPEC_R2, recorded): `read_csv` from
`tools/lindal/radio_profiles.py` and `hydrostatic_height` from `tools/lindal/build_profile_raw.py`,
to general modules, once Step 0 shows the Cassini ingest uses them.

## 6. The fit

`fits/cassini_fit_1/`, fitted as `voyager_fit_4` was: radio profiles, temperature
rows, wind rows, the reference wind in the state, the level offset, stability rows at every delivered
latitude, the tabulation rule, the spline from the first pass. Every amplitude, length, form and
threshold as in `voyager_fit_4.toml`, with its basis, unless named here.

1. **The reference anchor is equatorial.** All three profiles are. The reference is chosen by a stated
   rule, not by its fit (§11 item 2): the profile with the smallest drawn errors over
   the pressures the fit uses, ties to the deeper profile. The other two are targets. **Step 0 checks
   that nothing in the reduction, the transfer or the fit assumes the anchor away from the equator:**
   a division by `sin φ` at the anchor, a geostrophic reading at it, a tilt or kernel term that
   degenerates there.
2. **The forward composition** of every input is one composition (SPEC_19 §1 item 6): `voyager_fit_4`'s,
   so the two epochs differ only by their data (§11 item 3).
3. **The base run** gives the grid, the reference level and the start. It is anchored on the Cassini
   reference with the model's gravity and rotation. **The prior carries no observation** (SPEC_19
   v0.5): zero mean shear, zero mean reference wind, the temperature at which the prior is linearized
   the Cassini anchor's own. Nothing of the Voyager epoch enters the prior or the data.
4. **The start does not matter, and is shown not to.** The fit is run from two starts, the prior mean
   and `voyager_fit_4`'s wind, and the answers compared (Step 3 acceptance 6). That is the proof that
   no Voyager information leaks in through the base run.
5. **The epoch.** The window as a range, 2009-08-11 to 2010-12-05. Step 0 lists every place the code
   requires one date or one `Ls`, and what it computes with it. Where it computes nothing, the range is
   written as an ISO 8601 interval in place of a date; where it computes something, Step 0 says what
   and proposes.
6. **The reference wind's prior** keeps SPEC_23's two scales. SPEC_23 said to revisit it when another
   epoch's winds can supply a climatological mean. Voyager's could now, but that would put one epoch's
   data into another's prior; it waits for the time coupling. Comment.

## 7. Keys and variables

The whole list. A key beyond it needs a ruling first; Step 0 proposes names and says if any is not
needed.

| Where | Key | Why code needs it |
|---|---|---|
| fit control file | `[[gradient]]` as an array, one entry per dataset | the table, property file, levels and window of each. No new key: the existing ones per entry |
| each temperature-row property file | the vertical width of a row, in `ln p` | the operator's thickness, today fixed in code |
| each temperature-row property file | whether the rows are zonal means or made at one place | whether `sigma_rep` applies (§11 item 5; not needed if the ruling is that it never applies to rows) |
| each temperature-row property file | each level's range, where uncertain | already a key (`level_range_Pa`); now per dataset |
| radio scalars file | `p_b`, `T_b` of a stated upper boundary | the boundary error (§4). Read by the ingest only |
| radio scalars file | the source's molecular refractivities | the undo (§4), if the shared function does not already take them |
| radio ingest | `sigma_boundary` | the boundary error's amplitude. A constant with its basis, in the shared function, not a key, unless Step 0 shows a reason |
| build sections | `prefix`, now optional | ruled 4 December |

No new variable in any kind. The fitted wind and level files are as SPEC_23 left them.

## 8. Step 0: `reports/REPORT_24_preexecution.md`. No code changes

1. **The sources, read:** for each dataset of §2, the dates (per row where it varies), latitude
   convention and ellipsoid, stated errors, vertical resolution, the range where limb data govern,
   altitude registration error, and for Sayanagi the bin spacing and level. Each with its page.
2. **The window:** every dataset's dates against §1 item 1, and any set the rule would drop. If one
   would be, the author rules.
3. **The figures:** for each, vector or raster confirmed, the curves or markers to read and how they
   are told apart (Schinder's six overlaid profiles, three of them in the window; Fletcher's colors
   for the window's months), and any figure that cannot be read as planned.
4. **The layout:** the general tools and the source directories of §3, the data placement of §5,
   confirmed or replaced against SPEC_R2 and SPEC_00 §2.
5. **The radio undo:** how Lindal's undo gets its refractivities and composition; whether the shared
   function takes Schinder's from his scalars; their wind against what kind W can express, sized at
   1.5 S to 2.1 N; the effect of a 20 km anchor radius error.
6. **The boundary rule:** the boundary error as specified against a rank-one term, sized as the change
   in the posterior temperature above 1 mbar at the equator from the radio rows alone.
7. **The equatorial anchor:** item 1 of §6, every function checked.
8. **The fit's generalization:** what changes in the reader and operator for an array of
   temperature-row datasets; that `voyager_fit_4.toml` reads unchanged; that no recorded hash covers
   `iris_properties.toml`.
9. **Representativeness of limb rows** (§5): both readings sized; the delivered stratosphere's sd
   under each.
10. **The epoch** (§6 item 5): every place one date or `Ls` is required, and what is computed with it.
11. **The within-window check** (§11 item 1): which rows the proposed check removes, and what it
    can and cannot test.
12. **Cost:** the passes at `n = 2`, the target runs, the stability rows, against `voyager_fit_4`'s
    2.8 hours.
13. **The keys** of §7: names, any not needed, any further.
14. **Anything that blocks.**

## 9. Steps 1 to 3, each after the one before is ruled

### Step 1. The figures read

**Deliverables.** The general tools and each source's ingest of §3; the data tables and property
files of §2 and §5, committed; the overlays.

**Acceptance (`tests/step24_1/`, under `reports/step24_1/`).**
1. **Calibration:** every axis's tick residuals, in figure units and data units.
2. **What the source states, reproduced:** Schinder's three profiles reach 150 K at 0.1 mbar;
   Sinclair's Fig. 9 equatorial 2.1 mbar values against his Table 2; Sayanagi's stated values in the
   text; Sylvestre's Table 2. Each difference against the reading error.
3. **The reviewer's spot check.** For each dataset the reviewing agent reads 10 points of its own
   choosing from the same PDF, without the tool's output, and compares. Pass: within the reading
   error (vector: the stroke's half-width; raster: the stated tracing error). The readings are made
   in the reviewer's workspace, are not committed and are tabulated in the review.
4. **Counts:** rows per dataset, per date and per level; markers dropped by the color rule; contour
   crossings per isobar.
5. **The SPEC_15 tracing unchanged:** Lindal's traced files made again through the general raster
   tool equal to the committed ones.
6. **For the author:** every figure with every reading drawn over it.

### Step 2. The radio profiles reduced, and the runs

**Deliverables.** `data_static/harmonics/schinder2011.toml`; the three profiles' raw bundles, kinds
and kind N; `prefix` optional; the base run on the chosen reference; the two target runs; a closure
run at each profile's own latitude, as SPEC_18 did for Kliore.

**Acceptance (`tests/step24_2/`, under `reports/step24_2/`).**
1. **Lindal's and Kliore's answers unchanged:** no registered file changes; any shared tool that
   changed rebuilds their files equal in value (SPEC_18 acceptance 1).
2. **The round trip:** each kind N reduced again under Schinder's own composition, gravity and wind
   returns the traced profile, within the reading error. This proves the undo.
3. **The change from their assumptions to the model's,** per profile against pressure: composition,
   gravity, and the two together. Expected near -3.5 percent from composition (§0b).
4. **Closure** at each profile's latitude, with SPEC_03's measures and bins, against the traced
   profile's errors.
5. **The base and target runs** complete, with their pressure identity; nothing singular at the
   equatorial anchor.

### Step 3. `cassini_fit_1` and its product

**Deliverables.** The fit's array of temperature-row datasets and the row width from the property
file; `iris_properties.toml` with its width; gradient errors from a stated-error column (§11a
item E); the derivative of the wind term with respect to the whole state in the radio and stability
rows, with a finite-difference check against forward runs (§11a item G); `fits/cassini_fit_1/` and its product as SPEC_22 defines
it.

**Acceptance (`tests/step24_3/`, under `reports/step24_3/`).**
1. **`voyager_fit_4` under the new code** (§11a item G): one linearization at its final state and
   its solve; the change in its rows and in the solve's step reported against the code before.
   `voyager_fit_4` stays the delivered Voyager answer unless the change exceeds materiality, when the
   author decides on a refit. Every part of the linearization other than the new wind-term
   derivative is equal in every value.
2. **Synthetic, before real data:** a known state sampled as these data are, with their errors.
   Recovered within the statistical reading of SPEC_23 §4a: RMS of (recovered minus truth) over
   posterior sd no more than 1, and no more than 5 percent beyond two sd, overall and in each gap
   named in §0a.
3. **Convergence** under the existing stopping rule, `n` by the tabulation rule.
4. **Stability:** no layer of the wind grid over the normal adiabat in the product's section or
   runs, read with the spline, and the least stable within 0.002 of it.
5. **Closure** at the two targets within the tabulation tolerance, 0.2 K, on layer means (§11n item 4).
6. **Two starts:** from the prior mean and from `voyager_fit_4`'s wind, the delivered temperature and
   wind agree within 0.2 posterior sd everywhere.
7. **The reference swap:** each of the other two profiles as reference; the delivered change against
   about 1 K (SPEC_22).
8. **Reported, not bounded:**
   - each group's misfit over expected;
   - the within-window check of §11 item 1, against the posterior sd;
   - Sinclair's equatorial 2.1 mbar, 2009 against 2010: the drift inside the window measured directly;
   - the posterior sd of the wind at 1 bar, 100 mbar and 10 mbar against latitude;
   - the limb rows' residuals near 0.5 hPa beside Guerlet's 2.5 K waves;
   - the margin between delivered levels;
   - the composition correction of §11c, sized on every temperature-row dataset;
   - the infrared datasets' absolute temperatures against the delivered field (§11h).
9. **For the author, absolute first.**
   - The three profiles with both hydrogen adiabats, then delivered minus observed.
   - The section, zonal wind shaded under temperature contours, and its posterior sd.
   - **Cassini minus Voyager** (`cassini_fit_1` against `voyager_fit_4`) in temperature and wind, with
     the two posterior sds combined. Stated as an upper bound on interannual variance, since it also
     holds what is left of the bias between missions (brief §4 item 4). Winds compared at common
     pressures (§5).
   - The equatorial 2.1 mbar difference against Sinclair's Table 2 (2009 minus 1980, 7.1 ± 1.2 K;
     2010 minus 1980, 5.9 ± 0.7 K).
   - Whether the Voyager 3.0 S inversion near 10 to 20 mbar has a counterpart.

   Latitudes planetographic, planetocentric in parentheses.

## 10. Documents

At this specification's closure the reviewing agent brings SPEC_00 to it:
- §7.2's example namelist, which still lists `[numerics.geopotential]` and `[numerics.hydrostatic]`
  (refused by `lib/control.py`) and omits `[wind]`;
- `prefix` optional;
- the temperature-row array and its property files; the radio scalars' boundary;
- §2's layout for the new directories.

`docs/CONTROL_FILES.md`, `docs/USER_GUIDE.md` and `docs/RUNBOOK.md` follow with the keys as built.

## 11. Ruled by the author, 4 December

1. **The within-window check.** As first ruled it cannot be run: leaving out the data before `Ls` 8.8
   removes all three radio profiles (`Ls` 4.7 to 5.8), the only absolute level, and the equatorial
   limb map (6.3). **Ruled:** keep the radio, remove every other row dated before 27 April 2010,
   refit, and compare against the posterior sd; and report Sinclair's 2009 against 2010 at the
   equator at 2.1 mbar, which measures the drift directly. Stated with it: the equatorial stratosphere
   above 2 mbar cannot be tested this way, since every datum there is early.
2. **The reference anchor:** the profile with the smallest drawn errors over the fit's range, ties to
   the deeper one, with the swap to the other two as Step 3 acceptance 7. Until evidence dictates
   otherwise.
3. **The forward composition:** `voyager_fit_4`'s, so the two epochs differ only by their data. The
   Monte Carlo varies it later.
4. **Sayanagi's error:** the text's 4 m/s for every row. The author asks Sayanagi for his table
   directly; when it arrives it replaces the traced curve and this error.
5. **Representativeness of limb rows:** held until Step 0 sizes it (§5); ruled before Step 3.
6. **The reviewer's spot check** by a script in the reviewer's workspace, not committed, meets the
   rule that the reviewing agent writes no repository code (author; an exception is allowed if not).
7. **The fit's name:** `cassini_fit_1`.

## 11a. Ruled by the author on the Step 0 report, 4 December

REVIEW_24_step0's recommendations, approved in full. They govern any older wording above.

- **A. Fletcher's dates.** Rows from the key's cells wholly inside the window, each dated by its
  cell's span of `Ls` (the key is linear in `Ls`, 100 cells of 1.25 deg, not months).
- **B. The February 2010 equatorial limb data.** Sylvestre et al. (2015) Fig. 7, the red squares
  (`Ls` 7), at their nine observed latitudes with their drawn errors, are the rows. Guerlet et al.
  (2018) Fig. 3's contours are a check only. No observation twice.
- **C. Radio errors.** Rev 123E's drawn bars serve all three profiles, factor 1, the reason in each
  scalars file. Rev 123E is the reference by the rule of §11 item 2.
- **D. Rev 125I** ends at 160 mbar: a target above 160 mbar only, and its reference swap reported
  above 160 mbar only.
- **E. Gradient errors.** Where a row table carries a `temperature_uncertainty_K` column, the
  gradient's error is the stated errors carried through the same local fit; where it carries none,
  the scatter, as now. A Step 3 deliverable.
- **F. The two papers** (now in `docs/Cassini Epoch/`):
  - **CB2 level:** 350 to 500 mbar, Garcia-Melendo et al. (2011, Icarus 215, 62), abstract, for the
    CB filters of the same camera; System III. The range is the cloud winds' property.
  - **Row width:** the width in `ln p` at half maximum of the source's functional derivatives, read
    from its own figure at the wavenumbers that set each level (Fletcher et al. 2007, Fig. 1 and
    Table 2, for Fletcher's far-infrared levels; Sinclair et al. 2014, Fig. 5, for his). Fletcher et
    al. (2007) Table 2 gives 114 to 885 mbar for the whole 10 to 500 cm-1 band, 2.05 in `ln p`: an
    upper bound, not the width of one level. Where a paper states a range (the limb sets, 1 to 2
    scale heights), the middle of it in `ln p`, the range in a comment.
- **G. The equatorial linearization.** The derivative of the wind term with respect to the whole
  state (shear and reference wind) is written into the radio and stability rows. Step 3 acceptance
  1 is restated accordingly. The limits of short equatorial paths (Step 0 report §7 risks 2 and 3)
  are §0a item 1's and are comments.
- **H. Dates in the run files.** The base, target and product runs carry the reference sounding's
  own date and `Ls`, with a comment; the fit's wind and level files carry the window as an ISO 8601
  interval. §1 item 2's "no nominal `Ls`" applies to the fitted files.
- **I. The two limb sets** are one table, each row keeping its own date.
- **J. No row above the fit's top;** `top_Pa` unchanged. Limb rows at 10 and 1 hPa only. For a radio
  profile whose source states an assumed boundary, no rows at pressures below `e × p_b` (0.27 mbar
  here); the `sigma_b` rule of §4 stands below that.
- **K. Overlapping bins.** Rows only from bins whose centers fall on multiples of the bin width
  counted from the equator. Fletcher's duplicates at two spectral resolutions are kept as separate
  rows unless the paper says one is derived from the other; Step 1 reports their number.
- **L. Radio error interpolation:** as coded, linear in `ln p` in sigma.
- **Representativeness of limb rows** (§11 item 5): none applied to rows from retrievals smoothed
  over a scale height or more; the `zonal_mean` key is not needed. Basis: Guerlet et al. (2018)
  measure 2.5 K peak to peak (0.9 K rms) at 0.5 hPa, within 0.2 K of none (Step 0 report §9).
- **Sayanagi's rows:** every 0.5 deg at 4 m/s each until his table arrives; none inside a stretch the
  curve bridges with a straight segment. His stated error for this date is 3.8 m/s at 32.6 N.
- **Lopsided errors** (Sinclair's widened bars, Sylvestre's Table 2): the larger half. Sinclair's
  errors are the capped segments, not the fixed stroke through every marker.
- **Group labels:** the data file's stem; acceptance compares numbers, not labels.
- **Moves:** `hydrostatic_height` and the general stage two to `tools/profile_inputs.py`; `read_csv`
  to `lib/io.py`; the local fit and its derivative from `tools/iris/` to `tools/estimation/`.
- **Schinder's molecular refractivities** enter as a set `schinder2011` in `species_master.toml`;
  the scalars-file key of §7 is not needed. His tops read 148.4 to 150.0 K at 0.1 mbar, so Step 1
  acceptance 2 allows 2 K there.
- **Rev 123E's latitude:** Table 1's 1.5 N planetocentric governs; the legend's 1.5 S is noted and
  asked of the authors.
- **For later, not this specification:** above 1 mbar the radio's own `sigma_rep` sits at its 15 K
  cap, so the absolute stratosphere is uncertain by 9 to 17 K whatever the limb rows do. That is
  `voyager_fit_4`'s value and belongs to the Monte Carlo specification.

## 11b. Ruled by the author on the Step 2 stop, 4 December

REVIEW_24_step2_stop's recommendations, approved. Checks 1, 2 and 4 of Step 2 are accepted.

1. **The model's composition is the model's,** independent of any source's (author). Where an
   observable allows, a source's composition is removed and the model's used in its place: radio
   profiles through refractivity, as built. Where it does not (CIRS retrievals), the mismatch is
   carried as error: rows as gradients, a systematic part per dataset, and for the Monte Carlo a
   sensitivity of retrieved temperature to composition.
   - **Mechanics.** One model composition file, built once from Lindal's bundle with his ammonia
     and fill rule, on a pressure grid from 0.01 mbar to 2 bar: `voyager_fit_4`'s composition as a
     file any run can name. In transfer mode `transfer.place` reads it onto the anchor's labels by
     decision L's rule, as it already does at the target. Closure keeps its bit-for-bit check.
   - **Acceptance added to Step 2:** every existing transfer run made again under the changed
     `transfer.place`, equal in every value.
2. **The nominal composition** for SPEC_24 is `voyager_fit_4`'s (§11 item 3), so the epochs differ
   only by their data. The nominal helium fraction and its spread are for the specification that
   brings the Monte Carlo, applied to every epoch at once, `voyager_fit_4` included. Recorded:
   undoing He/H2 = 0.11 and redoing at Lindal's 6 percent lowers every Cassini temperature by about
   3.5 percent, so the nominal sets the product's absolute temperature at the several-kelvin level.
3. **Gravity:** `null1981.toml` for every Cassini run, as for every earlier run. Iess et al. (2019)
   against it moves delivered temperature by 0.015 K; a move is for both epochs together, later.
4. **The base run:** the Sanchez-Lavega cloud wind with no shear, on Rev 123E, dated as its
   sounding (§11a item H). The two transfers under it show a stability margin of -0.039 beside the
   equatorial reference: the start, not a product, and the first thing watched in Step 3.

## 11c. The composition correction for retrieved temperatures (author, 4 December)

A thermal retrieval is not kind T: it enters the fit as rows compared with the model's temperature,
and its composition cannot be undone through an observable as the radio's is (§11b item 1). The
author ruled that the correction belongs in the model, in that comparison, not only in the Monte
Carlo: even at the nominal composition the model's (Lindal's 6 percent helium) and a retrieval's
(He/H2 = 0.135 for the CIRS teams) differ.

**The first-order correction.** The far-infrared continuum is collision-induced, so its opacity goes
as density squared weighted by the pair strengths; a nadir radiance is set near unit optical depth,
where `tau` scales as `p^2 f(x) / (mu g T)`. For a fixed radiance, a change of composition moves the
pressure assigned to a temperature by `delta ln p = -(1/2) delta ln (f / mu)`, so the retrieval's
temperature at a given pressure shifts by about `-(dT / d ln p) delta ln p`: the local lapse rate
times a level shift. Rows are gradients, so what survives is the latitude variation of that product.
Estimated, not measured: a level shift of about 0.04 to 0.05 in `ln p`, up to about 1 K at 330 mbar,
a few tenths of a kelvin on a gradient.

**In SPEC_24: sized, not built.** Step 3 reports, for every temperature-row dataset at the nominal
composition, the correction on its gradient rows, computed from the delivered profile's own lapse
rate and each dataset's stated retrieval composition (taken from its paper, in the report, not a key
yet), with the pair strengths stated and sourced. The author then decides whether it is built here
or in the specification that brings the Monte Carlo. Either way it is to be checked against the
helium sensitivities quantified in Fletcher et al. (2007), and the author notes it may be worth
building as the more accurate comparison even where small, since its size depends on the data and
the composition in use.

## 11d. Sayanagi's own table (author, 4 December)

K. M. Sayanagi replied (4 December; his note and file in `docs/Cassini Epoch/Kunio Response/`). His
file `u_maxcorr_prof-vs-lat_1662cb2cl2.dat.pac` is the 7 September 2010 CB2 profile: two columns,
planetocentric latitude and eastward wind, every 0.1 deg from 81.7 S to 86.9 N, 1237 rows. Over
15 to 70 N it equals the traced curve to a median of 0.02 m/s (largest 0.38 m/s); its 91 gaps are
where the drawn curve bridged. From his note: no smoothing, but the lat-lon maps are oversampled, so
neighboring rows are not independent and the effective resolution is not known; System III
(Omega = 1.638e-4 s-1, Seidelmann et al. 2007), planetocentric; no pressure of his own for CB2;
the equator was not measured (the tracking was not tuned for winds above 400 m/s) and the southern
hemisphere was poorly viewed in 2010. Replaces §11 item 4 and the Sayanagi lines of §11a.

1. **The table replaces the traced curve.** His values, read every 0.5 deg as before (the
   oversampling he describes is the reason), with no row where his file has a gap. No observation
   twice: the tracing is kept only as Step 1's record.
2. **Latitudes 15 to 70 N,** the range he published (Fig. 15a). The rest of the file is not used:
   the equatorial and southern values are not measurements by his account, and north of 70 N he
   confirmed in a second note (4 December, same folder) that the data are not usable, and he points
   to Antuñano et al. (2015) for that region, outside this window.
3. **The error per row: the width of the correlation signal in his Fig. 14b** (7 September 2010), as
   he suggests. The figure is drawn as vector gray cells. At each row's latitude: the correlation
   against shift speed, the row's median taken as background; one sigma is the full width at half
   depth of the trough through the table's speed, divided by 2.355; his stated navigation error,
   3.8 m/s for this date (Fig. 14 caption, which also says the correlation spread is the larger), is
   added in quadrature. Where no half-depth width can be found inside the panel, no row. The rule is
   in the source's ingest with its basis; the widths are reported by latitude.
   - His own estimate of a point's error, 20 to 30 m/s near 40 N, is the check on the widths read
     there.
   - The 4 m/s of §11 item 4 is withdrawn on the source's word: the caption's 3.8 m/s is the
     navigation error only.
4. **Level and frame unchanged:** 350 to 500 mbar (Garcia-Melendo et al. 2011); System III,
   planetocentric.
5. **When:** a Step 1 addendum, made before Step 3 and reported with it. It does not hold Step 2.
   Acceptance: the table's rows against the source file, equal in value; the widths drawn over
   Fig. 14b for the author; the count of rows, of rows dropped for no width, and the error's
   median and range.

## 11e. Ruled by the author on the resumed Step 2, 4 December

On REPORT_24_step2b and REVIEW_24_step2. Checks 1, 2, 4, 6 and 7 accepted as reported.

1. **Check 3 restated,** as the coding agent declared: the change from the paper's composition to
   the model's is compared **at the same level** (the same refractivity), not at the same pressure.
   Pass: at 100 mbar and deeper, within 0.05 of the molar-mass arithmetic, -3.511 percent. §0b's
   statement is at the same level; at the same pressure the 6.5 percent shift of the levels mixes in
   the profile's own lapse rate. Replaces the wording of Step 2 check 3.
2. **The upper boundary keeps the source's assumption.** The source assumed a temperature, T_b at
   p_b (§4). Under the model's composition the redo holds **T_b at the top level,** and the pressure
   there follows from the model's density. Holding the source's pressure instead would replace the
   source's 150 K by about 155 K, which no one assumed, a bias near 1.8 K at 0.27 mbar. A new value
   of `p_b_rule` for this, used only where the scalars file states a temperature boundary;
   profiles that state none (Lindal's, Kliore's) keep their rule and stay equal. Checks 1, 3, 5 and
   6 are made again. §4's boundary error is unchanged.
3. **`[composition]` is optional in a run's build file;** absent, the run reads the shared model
   composition file. Documented in `docs/CONTROL_FILES.md` at the spec's close, with
   `added_levels_Pa` and `layer_thickness_ln_p`.
4. **The model composition file stays in `data_static/composition/`** with its build file, and one
   line in the folder's README saying it is built, not transcribed, and how.
5. **Report only, before Step 2 is committed:**
   - the pressure identity (6.3e-3 K under the model's composition against 1e-8 K under the paper's):
     one run with ammonia held constant, or the composition read at the run's own pressures, to show
     whether reading at the anchor's tabulated pressures is the cause. No code change unless it is
     not;
   - the stability margin near 1 bar (-0.038, Rev 123E's own): which heat capacity defines `kappa`,
     and Rev 123E's traced points and bars from 0.9 to 1.38 bar against the normal hydrogen adiabat.
6. **Noted:** under the model's composition the base runs end at 1290 mbar, not 1380; between
   Lindal's deepest level and 2 bar the composition is read across one interval (a comment unless a
   deeper anchor arrives); `cassini_base` is also Rev 125I's target run, two runs in all.

## 11f. Ruled by the author on Step 2c, 4 December

On REPORT_24_step2c and REVIEW_24_step2c. **Step 2 accepted, 8 of 8.**

1. **The temperature held at the top is the traced top level's** (146.45, 150.13 and 149.13 K at
   0.10233 mbar), not the literal 150 K, so the redo changes the composition and nothing else. The
   tops agree with Step 1's reading at 0.1 mbar once the boundary's own transient is followed.
   Check 3 keeps the added condition that the top's change is within 0.001 percent.
2. **Kind T carries `boundary_temperature_K` and `boundary_pressure_Pa`** as attributes where the
   scalars file states a temperature boundary: the source's stated boundary, with the temperature
   the gate for `source_boundary_temperature`. Not variables; §7's "no new variable in any kind"
   stands. For `docs/CONTROL_FILES.md` at the close.
3. **Sayanagi's widths: one rule for every row and every source of the same kind** (author: no
   special treatment for particular data). It is a general function, the width at half depth of a
   trough in a one-dimensional signal, in a general module that the source's ingest calls. It names
   no row or latitude. On each side of the minimum of the trough through the table's speed it stops
   at half depth or at the first local maximum, whichever comes first; if one side stops before half
   depth, twice the other side's half-width; if both do, no row. Then as §11d item 3. The figure's
   gray scale is taken as linear in the signal, stated in the property file. This replaces the
   wording of §11d item 3 where they differ. It is part of the Step 1 addendum, reported with
   Step 3.
4. **Recorded, not a change:** under the model's composition the three Cassini profiles lie 0 to
   3 K warmer than Voyager 1 egress (3.0 S) from 150 mbar to 1 bar, inside Lindal's bars, and
   undoing the composition brings them closer to Voyager (+4.6 K to +2.8 K at 1 bar). The
   stratospheric differences, up to 22 K and of opposite sign at 10 and 2 mbar, are the equatorial
   oscillation (Schinder et al. 2011). The absolute level of both epochs rests on the nominal
   helium (§11b item 2).

## 11g. Sayanagi's widths read from the drawing (author, 5 December)

On REPORT_24_widths, REVIEW_24_widths_stop, REPORT_24_widths_b and REVIEW_24_widths.

1. **A vector map is read from its fills, never from a rendered page.** The general rule of §11f
   item 3, applied to the rendered page, read a tick of the frame as a trough at 69.5 N (error
   3.9 m/s, the navigation error alone). The values along a row are now the fills of the map's
   painted cells, read by the general tool `tools/figures/vectormap.py`; strokes (frame, ticks) are
   never read. The gray is the fill's own black, so the linear scale of §11f item 3 is the drawing's
   number. A general rule of §3 for any source drawn the same way.
2. **A row is read on its own line,** the exact reading of the drawing; no average across lines.
3. **No row where the row's line is not painted across the panel** (15.0 and 70.0 N). The
   tolerance, one page unit, is a constant in code with its basis, not a key.
4. **Result:** 89 rows; error median 14.2 m/s, 8.0 to 39.4; both sides at half depth on 83 rows, one
   side on 6. Near 40 N the errors stay at 34 to 39 m/s, above Sayanagi's 20 to 30, where the
   drawing shows one wide trough; kept as the rule gives them.

## 11h. The infrared's absolute temperatures, measured at Step 3 (author, 5 December)

The fit uses every thermal infrared dataset as gradients along isobars (§5), so a dataset's absolute
level never enters. The author is weighing whether the absolute values should enter, as rows or as
profiles in the manner of the radio, with an offset per dataset and the composition corrected to
first order. A specification after SPEC_24 decides. **Step 3 measures what it would build on.
Report only: the fit, its rows and its acceptance are unchanged.**

1. **Delivered minus retrieved,** for every temperature-row dataset (Sinclair, Fletcher, Sylvestre),
   at each row's latitude and level, the delivered temperature smoothed by the dataset's row width
   as the gradient operator smooths it. Guerlet's contours as a check, in the same form.
2. **By spectral region,** since the composition enters differently:
   - levels set by the collision-induced continuum (Sinclair's 145.1 mbar, Fletcher's 110 and
     330 mbar): with the first-order correction of §11c applied, and without it;
   - levels set by methane emission (Sinclair's 2.1 mbar, Sylvestre's 10 and 1 hPa): without
     correction, so labeled. To first order a methane abundance error shifts the level by
     `delta ln p = -delta ln q_CH4` (one power, not one half), at fixed gravity and molar mass; each
     dataset's assumed methane abundance and profile reported from its paper, not applied.
3. **Reported per dataset and region:** the mean offset and its standard error; the RMS about the
   offset, against the rows' stated errors; the offset against latitude and against pressure; and
   separately within 5 deg of the equator, where the radio sets the level, and poleward of 5 deg,
   where only the gradients carry it.
4. **The vertical correlation of the residuals,** for each dataset with more than one level at a
   latitude: the lag in `ln p` at which it falls to 1/e, against the dataset's row width. This tells
   whether absolute values would need a vertical error correlation, as a profile does, or can stand
   as independent rows.
5. **Radio against infrared where they meet:** each Cassini radio profile under the model's
   composition against the infrared rows nearest it in latitude (within 3 deg), by level, with the
   same corrections. This is the comparison that bears on helium (§11b item 2); reported, not
   interpreted as a helium value here.

## 11i. Ruled by the author on the Step 3a stop, 7 December

On REPORT_24_step3a and REVIEW_24_step3a_stop. Acceptance 1 (every part of `voyager_fit_4`'s
linearization equal without the new derivative) and the algebra check of the wind term's change are
accepted.

1. **Data stay independent of the model's assumptions; the fit applies them at run time** (author).
   The fit had taken the reference's own reduction as the model's world: right for Lindal, but for
   Rev 123E every pass would have run under Schinder's composition and gravity and compared with
   profiles 3.5 percent too warm, against §6 item 2 and §11b.
   - Ingest and general tools produce data that do not depend on the model's choices: for radio the
     refractivity (kind N) with the source's error and its stated upper boundary, which are
     properties of the data; for the infrared the published temperatures with the retrieval's
     assumed composition beside them.
   - The fit reduces each profile's refractivity under the run's own composition and gravity when it
     starts (the shared reduction; the source's sigma at the same level; the upper boundary held as
     §11f item 1), and builds from that its reference and the radio rows' observed values. Every run
     of the fit names the model composition file. Nothing upstream is rebuilt when the model's
     assumptions change. No new key.
   - The infrared is corrected in the fit in one step, from the retrieval's composition to the
     model's (the author's suggestion of a nominal normalization at ingest, simplified so a
     first-order correction is applied once). For the observation-forms specification; SPEC_24's
     gradient rows are unchanged.
   - Acceptance: `voyager_fit_4` unchanged in every value; each Cassini profile reduced inside the
     fit equal to Step 2's model-composition run at every level.
2. **The wind term's change is off by default.** Its finite-difference check failed for a move of the
   reference wind: right in pattern (correlation 0.89) and about four times too large (slope 0.26),
   pointing at a missing companion part, most likely the balance weight's own change with the wind.
   The forward model keeps the wind term in full in every run; only the fit's slopes leave out its
   change, as `voyager_fit_4`'s did. The effect is 0.015 K for 16 m/s of reference wind, under the
   0.3 K floor by a factor of 20. The companion part is diagnosed as a report only, not holding the
   fit. §11a item G and Step 3's deliverable of the derivative are amended to this.
3. **Rows no denser than the data:** per entry, `sample_deg` the larger of 4 deg and the dataset's
   median latitude spacing, `gap_deg` half of it, the rule in a comment; rows against distinct
   latitudes reported per dataset and level. Fletcher's stated errors (a gradient error twice the
   scatter's) stand by §11a item E, a comment.
4. **Housekeeping:** the acceptance scripts of Steps 21 to 23 restated to the per-dataset size, their
   values unchanged, run at Step 3's commit; the wind file's attributes named for IRIS renamed in the
   observation-forms specification.

## 11j. Ruled by the author on Step 3b, 7 December

On REPORT_24_step3b and REVIEW_24_step3b. Both acceptances of §11i item 1 are accepted:
`voyager_fit_4` equal in every value; each Cassini profile reduced inside the fit equal to Step 2's
model-composition run at every level.

1. **Where a target's data are: `manifest` in `[[radio.target]]`.** An entry naming `thermo` is used
   as that kind T states it; an entry naming `manifest` and no `thermo` is reduced in the fit from the
   kind N its manifest names. The targets are input data to every fit, the production fit included;
   the key stays in the control file a user edits to add a radio profile. An existing key in one more
   table, with the meaning it has for the reference. For later: once a model choice differs from
   Lindal's, his and Kliore's profiles go through `manifest` too, so one path serves every profile.
2. **Wind and effective gravity consistent in the end result** (author). The reduction forms pressure
   from refractivity with the effective gravity under the wind at the profile's latitude (about 1.5
   percent of gravity at the equator for 400 m/s). The profiles are reduced again at every pass under
   the current state's wind, before that pass's linearization, so at convergence they are reduced
   under the fitted wind. The derivative of the observed values with the wind is left out, as the
   wind term's change is (§11i item 2); it affects the path, not the end point. The change of the
   reduced profiles from the first pass to the last is reported, with its effect on the delivered
   field. The product run is consistent by construction.
3. **Built without being named, accepted:** §11a item J in the code (no radio row above `e p_b`; for a
   reduced profile `p_b` is the run's own, since the boundary holds the temperature); `[prior]
   temperature_profile` optional, the prior then linearized at the reference as the fit holds it.
4. **`sample_deg` is the median spacing as computed,** not rounded (Sylvestre 4.8 deg, `gap_deg`
   2.4).
5. **Action list for Step 3's commit:** the acceptance scripts of Steps 21 to 23 and `tests/step19_1`
   restated to the per-dataset sizes and thickness, values unchanged, and run.

## 11k. The reference wind's prior: a stand-in until the time coupling (author, 7 December)

On REPORT_24_step3c and REVIEW_24_step3c_stop. The `read_levels` change (rows at the grid latitude
nearest each multiple of `sample_deg`) is accepted.

The synthetic test failed between the equator and 12 N: with no cloud wind there the reference wind
is the prior's, and SPEC_23's prior (mean zero, 200 m/s over 30 deg, 60 m/s over 2 deg) pulled a
jet of Saturn's strength to zero with a posterior sd too small by about 2.5. The temperatures give
the shear, not the reference wind, so they cannot help there.

1. **The end state (author):** the prior mean at any season is Saturn's climatology for that season
   from all the information held, and the spread is the range Saturn shows, derived from the data the
   same way for every epoch by the time coupling. It replaces item 2 when built, and makes it moot.
2. **Until then, one rule for every fit, set a priori:**
   - the reference wind's prior mean is the cloud-level profile the base runs already use
     (Sanchez-Lavega et al. 2000), placed at the reference level as the base run places it; the
     prior mean is not the start, which is unchanged;
   - its broad part is 77 m/s over 30 deg: the largest equatorial change between epochs at a common
     level in the literature held (467 m/s at Voyager against 390 m/s below 500 mbar for Cassini 2004
     to 2009, Garcia-Melendo et al. 2010; up to 75 m/s, Flix-Bellmunt et al. 2026); the narrow part
     unchanged;
   - where cloud winds exist the prior carries a few percent of the data's weight, so using that
     profile as the mean is not material double counting; `voyager_fit_4` is not refit for it.
   - §6 item 6 is amended accordingly.
3. **The test stays a real test.** The stand-in is not chosen to pass. The synthetic truth departs from
   the prior mean as Saturn departs between epochs: the prior mean plus one draw of the prior's
   deviation (seed recorded), and a stress case with the equatorial jet two spreads weaker. Step 3
   acceptance 2's pass conditions are unchanged.
4. **Before the fits:** one linearization of the Cassini problem under a profiler (2305 s against
   1040 s for `voyager_fit_4`), report only.

## 11l. Acceptance 2 restated (author, 7 December)

On REPORT_24_step3d and REVIEW_24_step3d_stop. The prior of §11k is built as ruled: its mean the base
run's reference wind on the basis, for every fit, with no new key; the broad part 77 m/s over 30 deg.
Where rows reach, and now in the equatorial band, the synthetic test passes. The remaining failures
lie in bands no row reaches, where the error is one truth's departure from the prior mean, shared
across a correlation length and across all noise draws: one truth cannot give a coverage statistic
there. Step 3 acceptance 2 is replaced by:

1. **(a) Coverage over many truths.** Truths drawn from the prior (mean plus deviation, shear and
   reference wind), each with its own draw of the rows' errors, solved about one linearization with
   the rows linear in the state; several hundred truths, seed recorded. Pass: RMS of (recovered minus
   truth) over posterior sd no more than 1, and no more than 5 percent beyond two sd, pooled over
   truths, overall and in each gap of §0a, with the sampling tolerance of the share stated. A failure
   here is in the machinery or the prior's statistics, and stops Step 3.
2. **(b) Real winds through the full model, reported:** `voyager_fit_4`'s wind (the Step 3c truth),
   the prior draw and the stress case, each through its own linearization, against the linear solves
   of (a) where both exist. Part (a)'s pass conditions apply where rows reach (15 to 70 N); in the
   gaps the error and sd are reported beside the truth's departure from the prior mean.
3. **The stress case shows:** where rows reach, recovery within the pass conditions; where none reach,
   an error close to its departure from the prior mean and the prior's sd, with no artifact from the
   edges. Reported, not pass or fail in the gaps.
4. **Order:** part (a) first; if it passes, `cassini_fit_1` and the plan's variants.
5. **`voyager_fit_4.toml` keeps 200 m/s,** the record of how the delivered product was made. At
   Step 3's commit acceptance 1 is checked with the prior mean set to zero, equal in every value, and
   the mean's effect on `voyager_fit_4` reported from one solve.
6. **Report only:** in 15 to 70 N the mean error against the scatter by latitude, and whether a bias
   (+20 m/s near 40 N, 3.6 sd at 55 N) comes from truth structure finer than the basis or the rows, or
   from nonlinearity; why the Cassini hemisphere runs take 11 to 16 outer passes against 5 or 6 (the
   last passes near 1e-8 in `d ln p`, just above the stop). No change to the stopping rule unless
   ruled.

## 11m. Ruled by the author on the Step 3e stop, 7 December

On REPORT_24_step3e and REVIEW_24_step3e_stop. Acceptance 2 as restated passes (400 truths: RMS 0.98 to
1.00, 4.2 to 4.6 percent beyond two sd, in every band); `cassini_fit_1` converges. The bias near 40 to
55 N is the estimator's smoothing of the truth's structure, a comment.

1. **The tolerance of acceptance 2 part (a):** two standard errors from the truth-to-truth spread on
   both bounds; truths drawn from the solve's own prior have an expected RMS of exactly 1.
2. **The product, diagnosed before any change, in this order:**
   - first, why the product at its reference's latitude does not return its reference (0.2 to 1.9 K,
     smooth, of one sign, where `voyager_fit_4`'s returns it within 0.06 K): whether every stage of the
     product uses the reference reduced under the fitted wind, as §11j item 2 requires of the end
     result;
   - then the product's tabulation: the tabulation rule applied to the reference the product uses, not
     only the fit's anchors (1.39 K truncation at 2 points per layer); and whether the level offset's
     step of 3 K between adjacent layers near 5 mbar is structure the radio carries or a weakly
     constrained offset alternating;
   - closure (acceptance 5) measured again after both.
3. **Acceptance 4's second clause** reads as a bound on violation: no layer more than 0.002 over the
   adiabat. Where in pressure the level pairs between delivered levels stand over it (0.019 to 0.022)
   is reported, with §4.2 if they lie where the tabulation is coarse.
4. **§11c's pair strength** from the HITRAN collision-induced absorption files for H2-H2 and H2-He,
   which the author places in `docs/`; computed at each dataset's wavenumbers. It holds nothing else.
5. **The variant fits run on;** rerun only if the diagnosis shows the fit's own rows were reduced
   inconsistently. Their sections wait for the product's fix.

## 11n. Ruled by the author on Step 3f, 8 December

On REPORT_24_step3f and REVIEW_24_step3f. The diagnosis is accepted: the derived reference's heights
and the fit's anchors were built with the wind at the reference level for the whole column, which
puts 0.2 to 1.9 K into the model side of the fit's own radio rows. The product's tabulation needs 8
points per layer by the rule. The level offset's step near 5 mbar is structure the radio carries.

1. **The wind is the caller's.** `hydrostatic_height` takes a wind at each pressure, and every
   caller passes the wind it means, by name: a reduction undone for a source passes the wind the
   source assumed; the model's derived reference and the fit's anchors pass the fitted wind at each
   pressure at the anchor's latitude. Nothing inside the tool chooses. The tilt of the local vertical
   in `refrac/reduce.py` takes the wind at each level in the same change, its size reported at
   1.5 N and 40 N. Checks: Lindal's and Kliore's files rebuilt equal in every value; the product at
   its reference's latitude returns its reference within the tabulation tolerance.
2. **Refit.** The variant fits stop now. After the fix `cassini_fit_1` is fitted again and every
   acceptance of Step 3 is measured on the refit; acceptance 1 gives `voyager_fit_4`'s change, a
   refit only past materiality. The variants then restart.
3. **Tabulation:** the rule applies to every profile that is tabulated, each with the n it finds.
   The n is a result, not a key.
4. **Acceptance 5 restated:** closure at the two targets within the tabulation tolerance, 0.2 K, on
   layer means. A closure cannot be held tighter than the discretization it rests on. What remains
   below it is the smoothing of the reference and is not examined further.
5. **One treatment over the derived reference:** the part layer below the reference's last node is
   smoothed with the rest, so no pair of delivered levels stands over the adiabat where two
   treatments meet. The margin between delivered levels reported again.

## 11o. Ruled by the author on Step 3g, 8 December

On REPORT_24_step3g and REVIEW_24_step3g. The fix of §11n and the refit of `cassini_fit_1` are
accepted; acceptances 2 to 5 pass. The agent's reading for Voyager (only the heights under the fitted
wind; the anchor's radius, latitude and tilt the source's) is accepted.

1. **`voyager_fit_4` fitted again as a new fit, `voyager_fit_5`,** under the code now; it becomes the
   delivered Voyager answer and the Step 22 and 23 products are made from it. `voyager_fit_4` stays
   as the record. Its change is reported against `voyager_fit_4` in temperature and wind beside the
   posterior sd.
2. **The composition check accepts the declared partner** where the share's partner is declared and
   fits; it refuses only when the declared partner does not fit, or none is declared and more than
   one fits. The registered files rebuilt equal in every value; then `cassini_ref_125i`.
3. **The part layer above the first node** is smoothed with the rest, as the one below (§11n item 5).
   The product is remade; no refit.
4. **A key keeps one meaning in every file.** `points_per_layer` in a level file is the product's
   reference's n; every registered level file is made again under that meaning, and the meaning is
   written into SPEC_00 at this specification's closure.

5. **Held for a diagnosis** (REVIEW_24_step3g_results_stop): the product's stratosphere off the
   equator disagrees with the infrared rows by 3 to 17 K while the fit reports them fitted.
   `voyager_fit_5` and the variant fits wait; the composition check's fix and the upper part layer go
   ahead. Reported, changing nothing else: closure off the equator at every temperature row; which of
   the review's three cases holds, with each stratospheric row's weight against the prior's;
   `voyager_fit_4`'s equatorial 2.1 mbar against the 1980 value of Sinclair's Table 2; the same
   measure for `voyager_fit_4`'s IRIS rows. The equatorial comparison is read against Sinclair's
   measured 7.1 K, not against an assumed phase lock of the oscillation.

## 12. Revision history

- v0.1, 4 December 2026: first draft.
- v0.2, 4 December 2026: accepted with the author's seven rulings (§11); the within-window check
  restated so that it keeps the radio.
- v0.3, 4 December 2026: Step 0 accepted (REVIEW_24_step0) and ruled (§11a); the two papers of
  finding F read; Step 1 has the go.
- v0.4, 4 December 2026: Step 1 accepted (REVIEW_24_step1); Step 2 stopped on the model's
  composition and ruled (§11b): one model composition file read by interpolation in transfer mode;
  `voyager_fit_4`'s nominal kept; `null1981.toml` the model's gravity, §4 corrected.
- v0.5, 4 December 2026: §11c, the composition correction for retrieved temperatures, belonging in
  the model's comparison; sized at Step 3 before it is built.
- v0.6, 4 December 2026: §11d, Sayanagi's own table in place of the traced curve, 15 to 70 N, with
  the error read from the width of his Fig. 14b correlation signal; the 4 m/s withdrawn.
- v0.7, 4 December 2026: resumed Step 2 reviewed and ruled (§11e): check 3 at the same level; the
  upper boundary holds the source's temperature; `[composition]` optional; the composition file's
  place. §0a item 2 and §2's Sayanagi row brought to §11d; Sayanagi's second note (nothing north of
  70 N) cited.
- v0.8, 4 December 2026: Step 2 accepted and ruled (§11f): the traced top temperature held; the
  boundary attributes on kind T; Sayanagi's widths by one general rule for every row; the
  Cassini against Voyager comparison recorded.
- v0.9, 5 December 2026: §11g, Sayanagi's widths read from the figure's vector fills after a frame
  tick was read as a trough; one line per row; rows only where the line is painted across.
- v0.10, 5 December 2026: §11h, the infrared's absolute temperatures measured against the delivered
  field at Step 3, report only, by dataset and spectral region, with their vertical correlation and
  the radio against the infrared where they meet.
- v0.11, 7 December 2026: §11i, the Step 3a stop ruled: data independent of the model's assumptions,
  which the fit applies at run time; the wind term's change off by default and diagnosed apart; rows
  no denser than the data.
- v0.12, 7 December 2026: §11j, Step 3b ruled: `manifest` for a target's data; the profiles reduced
  again at every pass so wind and effective gravity are consistent at convergence; `sample_deg` as
  computed; the action list for Step 3's commit.
- v0.13, 7 December 2026: §11k, the reference wind's prior: a seasonal climatology derived by the time
  coupling as the end state; until then one a priori rule for every fit (the Sanchez-Lavega profile as
  mean, 77 m/s broad spread); the synthetic truth departs from the prior mean.
- v0.14, 7 December 2026: §11l, Step 3 acceptance 2 restated: coverage over many truths drawn from the
  prior, about one linearization; real winds through the full model reported; the fit after part (a)
  passes.
- v0.15, 7 December 2026: §11m, the Step 3e stop ruled: acceptance 2's tolerance; the product's
  mismatch with its reference diagnosed first, then its tabulation; acceptance 4's second clause as a
  bound on violation; the pair strength from HITRAN; the variant fits run on.
- v0.16, 8 December 2026: §11n, Step 3f ruled: the wind in a profile's heights passed by each
  caller, the source's for a source, the fitted wind at each pressure for the model; the tilt the
  same; `cassini_fit_1` fitted again and the variants restarted after the fix; the tabulation rule on
  every tabulated profile; acceptance 5 within the tabulation tolerance; one treatment over the
  derived reference.
- v0.17, 8 December 2026: §11o, Step 3g ruled: `voyager_fit_4` fitted again as `voyager_fit_5`, the
  old fit kept as the record; the composition check accepts a declared partner that fits; the part
  layer above the first node smoothed; one meaning of `points_per_layer` in every level file. The
  fits held for a diagnosis of the stratosphere off the equator (REVIEW_24_step3g_results_stop).
