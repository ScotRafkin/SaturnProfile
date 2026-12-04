# REPORT 24, Step 0: pre-execution report for the first Cassini epoch

Coding agent, 4 December 2026. SPEC_24 v0.2, §8. **No code under `src/` changed.** New on disk:
this report, two sizing scripts in `tests/step24_0/`, their output in `reports/step24_0/`.
`main` is at `2d6426b` (SPEC_24 and its STATE section, committed and pushed as asked).

**How this was made.** The papers were read from `docs/Cassini Epoch/` by text extraction and by
Ghostscript renders. Vector figures were read from the PDF drawing commands (the page rewritten
uncompressed by Ghostscript, its path operators parsed) with throwaway scripts outside the
repository. Those readings are for this report only; Step 1's tools make them again. The code was
read function by function, with small probes of library functions that write nothing. No fit, no
forward run and no section was run.

Latitudes are planetographic with planetocentric in parentheses. Schinder's three soundings are
1.84 N (1.5 N), 1.84 S (1.5 S) and 2.58 N (2.1 N), and are called by their Rev below.

## 0. What needs a ruling before Step 1

Each is set out in the item named. Items A and B are the two the go-ahead said to stop for.

| | Finding | Item |
|---|---|---|
| A | **Fletcher's Fig. 4 cannot date a point to a calendar month from its own key.** The key is 100 color cells linear in `Ls` with year ticks only; a cell is about 1.2 months wide here | 3 |
| B | **Guerlet's 2010 map is interpolated between nine latitudes 5 deg apart, with 10 K contours.** A contour crossing an isobar between those latitudes is not a datum. Sylvestre's Fig. 7 carries the same set at its nine latitudes and four levels with error bars, in the earlier reduction | 3 |
| C | **Error bars are drawn on one of the three window profiles only** (Rev 123E). The reference rule of §6 item 1 cannot compare the three | 3, 5 |
| D | **Rev 125I ends at 160 mbar** in the figure. It has no troposphere | 3 |
| E | **The fit's temperature rows are gradients, and their errors come from the scatter of many points.** The sources' stated errors are not used by the present operator, and binned data with one point per latitude give it no scatter to use | 8 |
| F | **Two papers the specification calls for are not in the folder:** Garcia-Melendo et al. (2011) for the CB2 level, Fletcher et al. (2007) for the far-infrared vertical width. Sayanagi gives no pressure; Sinclair and Fletcher state no width | 1 |
| G | **The fit's linearization near an equatorial reference leaves out a term that is the larger one there,** and targets within 2 deg of the reference carry almost no information on the shear | 7 |
| H | **The run namelist requires one ISO date and one `Ls`.** An interval is refused | 10 |
| I | **Read as two datasets, the two limb sets do not pass the absolute level across 20 N to 25 N** | 9 |
| J | **The limb rows at 0.1 and 0.01 hPa are above the fit's top** (`top_Pa = 20`, 0.2 mbar) and at or above the radio's assumed boundary | 9, 13 |
| K | The binned nadir sets overlap: Sinclair's bins are 10 deg wide every 5, Fletcher's 4 deg every 2. Adjacent points share half their spectra | 1, 3 |
| L | The radio error rule as written (linear in `ln p` in `ln sigma`) is not what `on_curve` does (linear in `ln p` in `sigma`) | 5 |

## 1. The sources, read

Page numbers are journal pages unless marked.

### Schinder et al. (2011), GRL 38, L08205
- **Table 1 (p. 2).** Six soundings; the three of the window: Rev 123E, 26 Dec 2009, 1.5 N; Rev 125I,
  27 Jan 2010, 1.5 S; Rev 125E, 27 Jan 2010, 2.1 N. Note b: planetocentric. Para. 5 (p. 1): the
  latitude and longitude are at the 1 bar level.
- **Assumptions (paras. 8, 13; pp. 2, 3),** as the specification lists them. Two misprints, not
  one: GM is printed in "kg3 s-2", and both refractivities in "cm-3". He/H2 = 0.11 is stated as a
  number ratio. T = 150 K at 0.1 mbar, stated as a temperature, citing Lipa and Tyler (1979).
- **Errors (paras. 15, 16; pp. 3, 4).** The bars are the effect of thermal noise from Monte Carlo
  runs. The text does not say they are 1 sigma, nor which profiles they belong to. A wrong He/H2 or
  wind shifts all profiles together; no size is given.
- **Vertical resolution (para. 14):** the Fresnel scale, 6 to 7 km.
- **No radii, altitudes or refractivity** are published. No profile is tabulated.
- Oddities: the Fig. 1 legend labels the 2 August 2005 profile 2.2 S and Table 1 says 2.1 S;
  Revs 12E and 125E share a longitude, Revs 123E and 125E a range.

### Sinclair et al. (2014), Icarus 233, 281
- **Dates.** The paper says only "November 2009" and "October 2010" (p. 283). Sinclair et al.
  (2013) Table 2 (p. 259) gives 4 November 2009 (`Ls` 3, 52 S to 85 N) and 18 October 2010
  (`Ls` 15, 85 S to 7 N). That these are the two maps of the 2014 paper is my inference from month,
  `Ls` and coverage; the 2014 paper names no observation.
- **Latitude:** planetographic (Fig. 8 caption and axis). Bins 10 deg wide every 5 deg (p. 282,
  p. 283).
- **Errors:** drawn, 1 sigma retrieval errors, widened one-sidedly where two calibrations differ by
  more than 1 sigma (Fig. 8 caption). Read from the drawing commands: about 0.5 K at 145.1 mbar and
  0.7 K at 2.1 mbar.
- **Vertical resolution: not stated as a width.** Peak sensitivities only (p. 285: 100 to 200 mbar;
  2.1 mbar), with the functional derivatives in Fig. 5.
- **He/H2: not stated** in this paper.
- **Poleward of 58 S and 70 N** the figure is shaded gray: little confidence in the results
  (caption).
- **The 7.1 K.** Table 2 (p. 290) gives 2009 minus 1980 = 7.1 ± 1.2 K and 2010 minus 1980 =
  5.9 ± 0.7 K. The text on p. 288 gives 7.1 ± 1.2 K to 2010. I take the table. SPEC_24 §0b and
  Step 3 acceptance 9 quote it without a year.
- **Fig. 3 of the 2013 paper is not the same product:** 2 deg bins, another calibration. The same
  two observations, so still one of the two, as ruled.

### Fletcher et al. (2016), Icarus 264, 137
- **What Fig. 4 holds (p. 141):** single retrievals of zonal-mean spectra, one per latitude and
  month, at 110 and 330 mbar. Not the regression.
- **A month:** "month-long bins at monthly intervals" (p. 139), the detail left to Fletcher et al.
  (2015). Whether these are calendar months is not stated.
- **Latitude:** planetographic, bins 4 deg wide every 2 deg (p. 139).
- **Errors:** 0.5 to 1.0 K, the formal retrieval error (Fig. 4 caption). None drawn. The 0.4 to
  0.8 K is the regression's and does not apply.
- **Vertical resolution: not stated as a width.** The functional derivatives "span 100 to 800 mbar"
  (p. 140), with Fletcher et al. (2007) cited for them.
- **Helium:** a mole fraction of 0.135 (p. 141), not He/H2.
- **Spectra at two resolutions (2.5 and 15 cm-1) are both plotted,** so one latitude and month can
  appear twice, and the figure does not tell them apart.
- The supplementary movies are the reconstruction from the regression (pp. 141, 142). Confirmed.

### Guerlet et al. (2018), JGR Planets, and Guerlet et al. (2011), GRL 38, L09201
- **Date and `Ls`: neither paper gives them.** Both say "February 2010". 13 February 2010, `Ls` 7,
  is from Sylvestre's Table 1.
- **Latitudes:** nine, every 5 deg from 20 S to 20 N (2011, p. 2). **The convention is not stated
  for the maps.** Sylvestre's Fig. 7, which plots the same set, is labeled planetographic.
- **Vertical resolution:** 1 to 2 scale heights for the 2010 set (2011, pp. 1, 2).
- **Where the data govern:** 20 to 0.01 hPa. Above 0.01 hPa the retrieval relaxes to the prior
  (2018, p. 250); at 10 hPa the profiles begin to relax to it as well (2011, p. 3).
- **A priori: not named** in either paper. Only Sylvestre names Lindal et al. (1985).
- **Errors:** 1 to 1.5 K from 20 to 0.01 hPa (2011, p. 2); about 1 K, with 2 to 3 K from the choice
  of prior at 0.1 to 0.01 hPa (2018, p. 250).
- **Altitude:** a shift is retrieved with the temperature (2011, p. 2). No remaining error in km is
  stated; Sylvestre, with the same algorithm, gives ±7 km.
- **Composition:** H2 0.86 and He 0.1355 (2011, p. 2).
- **Table 4 (2018, p. 254):** 0.43 and 0.40 scale heights per year near 0.2 and 0.6 hPa, 0.25 and
  0.19 near 2.7 and 4.9 hPa.
- **Waves (2018, pp. 256 to 258):** wavenumber 3, 2.5 K peak to peak at 0.5 hPa at 15 N and 15 S,
  4 November 2009; other rows of Table 2 in the window give 1.5 to 3 K.

### Sylvestre et al. (2015), Icarus 258, 224
- **Table 1 (p. 226):** 23 September 2010, `Ls` 12, 25 N to 80 N. The paper's `Ls` 7 and 12 stand
  beside the dates this project's orbit puts at 6.3 and 13.8. The paper does not say how its `Ls`
  was computed, so the reason for the difference is not found. No computed value depends on it.
- **Latitudes in Fig. 7:** 25, 30, 35, 40, 45, 50, 60, 70, 79 N. Planetographic by the axis label
  only.
- **Errors, Table 2 (p. 229),** quadratic sums: +1.0/-2.0 K at 10 hPa, +1.1/-0.9 at 1, +1.5/-2.0
  at 0.1, +1.6/-1.5 at 0.01. The random part (noise and smoothing) is 0.4 to 0.8 K; the rest is
  systematic. Error bars are also drawn on every point.
- **Vertical resolution:** 1 to 2 scale heights (p. 225), and the profiles are smoothed over 1 to 4
  (p. 228).
- **Where the data govern:** 20 to 0.003 hPa (pp. 226, 227; Fig. 6's dashed lines, the lower drawn
  near 31 hPa).
- **A priori:** Lindal et al. (1985), and two profiles equal to it below 1 hPa (p. 228).
- **Altitude:** ±7 km on the retrieved tangent altitudes (p. 229). With a 55 km scale height that
  is ±0.13 in `ln p`, the range the level rule takes.
- **Composition:** He/H2 = 0.1355 (p. 227).

### Sayanagi et al. (2013), Icarus 223, 460
- **Date:** 7 September 2010. No time, image numbers or pair separation.
- **Latitude and frame (p. 461):** planetocentric, System III, on a 60268 by 54364 km ellipsoid.
- **Method (pp. 461, 472):** one-dimensional correlation on maps of 0.1 deg per pixel. **No bin
  spacing is stated for the profile.** The drawn curve has a vertex every 0.104 deg.
- **Error (Fig. 14 caption, p. 472; text p. 473):** ±3.8 m/s for 7 September 2010, the spread of
  the correlation, one value for the date, stated at 32.6 N. The ruled 4 m/s covers it.
- **Level (p. 472):** CB2 "senses the top of tropospheric cloud deck". **No pressure is given,**
  and Garcia-Melendo et al. (2011) is not cited for the level. That paper is not in the folder, so
  the 350 to 500 mbar of SPEC_24 §5 is not read.
- **A check that does not close:** the text gives -12 ± 3.8 m/s at 32.6 N for September 2010 and
  -15 ± 2.1 for May 2008. The drawn curves give -15.0 (dotted) and -11.9 (solid). Text and figure
  appear exchanged; the difference is inside the error.

## 2. The window

Every dataset's dates lie inside 11 August 2009 to 5 December 2010. None is dropped by §1 item 1.

| Dataset | Date | In the window |
|---|---|---|
| Rev 123E; Revs 125I and 125E | 26 Dec 2009; 27 Jan 2010 | yes |
| Sinclair, 2009 and 2010 | 4 Nov 2009; 18 Oct 2010 (from the 2013 paper) | yes |
| Fletcher, monthly | **not datable by month** (item 3) | open, ruling A |
| Guerlet, the 2010 map | 13 Feb 2010 (from Sylvestre's Table 1) | yes |
| Sylvestre | 23 Sep 2010 | yes |
| Sayanagi | 7 Sep 2010 | yes |

## 3. The figures

| Figure | Form | How the wanted data are told apart | Reads as planned |
|---|---|---|---|
| Schinder Fig. 1 | vector, all black | each profile is one stroked path with its own width and dash pattern | yes, with C and D |
| Sinclair 2014 Fig. 8 | vector | marker shape and color: crosses 2009, triangles 2010, circles 1980 | yes |
| Fletcher 2016 Fig. 4 | vector, 3009 circles a panel | fill color, one of 100 cells | **no, ruling A** |
| Guerlet 2018 Fig. 3 | vector contours over a raster fill, no color bar | labels sit in gaps of their lines | **in part, ruling B** |
| Sylvestre 2015 Fig. 7 | raster, about 280 dpi | red diamonds; no other red symbol north of 20 N | yes, traced |
| Sylvestre 2015 Fig. 6 | vector | | yes |
| Sayanagi 2013 Fig. 15a | vector | dash pattern; the four Cassini curves share color and width | yes |

**Schinder Fig. 1.**
- Axes: temperature linear, 85 to 170 K; pressure logarithmic, 0.1 to about 1400 mbar. No offsets.
- The three window profiles separate exactly by dash pattern, also where they overlap. A raster
  reading could not separate them below about 10 mbar.
- **The profiles reach 148.4 to 150.0 K at 0.1 mbar,** not 150 K exactly. Step 1 acceptance 2
  should allow for it.
- **Ruling C. Bars on two profiles only.** Seven thick bars sit on Rev 10I (2005) and six thin ones
  on Rev 123E, told by line width and marker and by where they are centered; the paper does not
  say so. On Rev 123E: 0.02 K at 1000 mbar, 0.08 at 100, 2.0 at 10, 3.0 at 3, 6.0 at 1, 8.0 at
  0.3 mbar (half widths, to be read again in Step 1). Revs 125I and 125E have none.
  - By the letter of §6 item 1, Rev 123E is the reference because it alone has drawn errors.
  - Proposed: Rev 123E's bars serve all three, with a factor of 1 and the reason in each scalars
    file (the same instrument, band and Monte Carlo; the paper draws one set for the group), as
    the Voyager 1 profiles take the Voyager 2 egress curve. The tie then goes to the deeper
    profile, which is again Rev 123E (to the frame's bottom, about 1400 mbar; Rev 125E to
    1207 mbar).
- **Ruling D. Rev 125I stops at 159.5 mbar, 90.2 K.** The paper does not say why. It holds the
  100 mbar anchor isobar, so it reduces; as a target it gives rows above 160 mbar only, and as a
  reference in the swap of Step 3 acceptance 7 it delivers nothing below 160 mbar.
- The stored polylines are plot output, 0.0009 to 0.013 dex per vertex. Read at the wind grid's
  layers they are far finer than needed; I propose `BIN_DEX = 0.01` as for Lindal's traces.

**Sinclair Fig. 8.** 29 points for 2009 (55 S to 85 N) and 20 for 2010 (85 S to 10 N) at each
level. Every point also carries a fixed vertical stroke (±1.12 K at 2.1 mbar, ±0.70 K at
145.1 mbar) that is not an error bar; the capped segments are. A check made for this report: the
equatorial 2.1 mbar points read 140.15 and 138.68 K against Table 2's 140.1 ± 0.6 and 138.8 ± 0.7.
Proposed: rows in the shaded bands (poleward of 58 S and 70 N) are not written, by reading rule 3.

**Ruling A. Fletcher Fig. 4.**
- The key is linear in heliocentric longitude with year ticks. One cell is 1.25 deg of `Ls`, about
  1.2 months in 2009 to 2010. How a month was given its cell is not stated.
- Exact fill colors do separate neighboring cells (5 to 12 counts of RGB), which pixels would not.
- Cells wholly inside the window (about 23 August 2009 to 7 October 2010) hold 269 points a panel,
  in 14 groups by draw order. If a month's cell is that of its first day, the 14 groups are
  September 2009 to October 2010 exactly; the same guess fails by one cell in mid 2009. So it is
  plausible and not established.
- Coverage is thin: 2 to 52 of 91 latitudes per group, 72 S to 68 N, each latitude in 1 to 9
  groups. No November 2010 points appear.
- Choices: (1) rows from the cells wholly inside the window, each dated by its cell's span of
  `Ls`, which meets §1 item 1 without naming a month; (2) wait for Fletcher's table; (3) leave the
  set out. (1) also makes the within-window check coarser by one cell at 27 April 2010.

**Ruling B. Guerlet Fig. 3.**
- Contours every 10 K, labeled 90 to 150; two closed contours are unlabeled (160 and 140 by the
  text's values on p. 252). The frame spans 0.004 to 80 hPa and ±23 deg; the fill ±20 deg.
- An isobar crosses at most two or three contours between 20 S and 20 N, at latitudes that fall
  between the nine observed. The map's interpolation is not described ("By combining these
  temperature profiles", p. 250).
- Sylvestre's Fig. 7 plots the same nine soundings (red squares, `Ls` 7) at 10, 1, 0.1 and
  0.01 hPa at their own latitudes with error bars. Those are the 2011 temperatures, which the 2018
  paper calls slightly updated.
- Choices: (1) contour crossings as specified, few and interpolated; (2) the squares of Sylvestre's
  Fig. 7, data at observed latitudes with errors, the earlier reduction, traced from a raster;
  (3) both, one as rows and the other as a check. No observation twice forbids both as rows.
- **Isobars for contour rows (asked by §3 rule 2):** one per scale height, placed at the limb
  sets' own levels 10, 1, 0.1 hPa and the half decades between, inside where the data govern.

**Sylvestre Fig. 7.** Raster. Marker centers read to about 0.3 K and 0.5 deg (an estimate, to be
measured in Step 1). At 0.01 hPa blue symbols partly cover the diamonds at 25, 30, 40 and 45 N.

**Sayanagi Fig. 15a.** Axes 15 to 70 deg planetocentric, -100 to 300 m/s. The dotted curve has 404
vertices, 15.0 to 70.0 N.
- **It bridges five stretches with straight segments** (38.1 to 39.4, 42.3 to 44.8, 53.2 to 54.5,
  57.5 to 58.7, 62.2 to 63.4 N), where Fig. 14b's correlation is weak. Proposed: no row inside a
  bridge, the rule being a vertex spacing above a stated multiple of the curve's own.
- **Bin spacing (asked by §5).** None is stated. Proposed: rows at the vertices, 0.1 deg, the
  source's own resolution, each with 4 m/s. That is about 350 rows against Voyager's 260; if the
  author's request to Sayanagi returns a table, it replaces this.
- Ruling K applies to Sinclair and Fletcher in the same way: proposed, every second point, so that
  no spectrum enters two rows.

## 4. The layout

Confirmed against SPEC_R2 and SPEC_00 §2, with two additions.

- **General tools, `tools/figures/`:** `calibrate` (axes from ticks, residuals), `vector` (paths
  and markers by stroke, dash, fill and shape), `raster` (the tracer generalized from
  `tools/lindal/radio_profiles.py`), `contours` (crossings of an isobar), `colorkey`.
- **No new dependency.** Vector paths are read with Ghostscript, which the SPEC_15 tracing already
  requires, by rewriting the page uncompressed and parsing its path operators. PyMuPDF, which the
  figure inventory used, is not installed here and is not needed.
- **Source directories** as proposed, one per paper: `schinder2011`, `sinclair2014`,
  `fletcher2016`, `guerlet2018` (or `sylvestre2015` alone, by ruling B), `sylvestre2015`,
  `sayanagi2013`. Not grouped: each holds one figure's decisions.
- **Data:** `occul_data/schinder2011/` with `rev123e`, `rev125i`, `rev125e`;
  `data_static/temperatures/` (new) for the row tables and property files;
  `data_static/winds/` for Sayanagi's. `data_static/winds/` already holds tables written by
  committed scripts, so this follows what is there.
- **Addition 1. The traced-profile ingest is mostly general already.** In
  `tools/lindal/build_profile_raw.py`, stage two (`build_inputs`), `read_trace`, `insert_level`,
  `hydrostatic_height` and `profile_uncertainty` serve any traced `T(p)`. Only `lindal_ammonia`
  and the title are Lindal's. The Cassini ingest uses `hydrostatic_height` (no altitudes are
  published) and `read_csv`, so both move, as recorded: proposed, `hydrostatic_height` and the
  general stage two to `tools/profile_inputs.py`, `read_csv` to `lib/io.py`.
- **Addition 2.** `tools/estimation/gradient.py` imports the IRIS ingest (`iris_temperatures.fit`,
  `iris_wind.derivative_of_value`). The local fit and its derivative are general and belong with
  the fit; the digitizing stays in `tools/iris/`. A third import of ingest by the fit, not in
  SPEC_R2's record.

## 5. The radio undo

- **How Lindal's undo gets its refractivities.** From `data_static/species_master.toml`, the set
  named by `species_set` in the profile's build file (`lindal1985`: H2 136.0, He 35.0, NH3 0, as
  refractivity at STP times 1e6). `casspian-composition` converts to per molecule by the Loschmidt
  constant and writes them into the profile's kind C, which `refrac` reads. Nothing comes from the
  scalars file.
- **How it gets its composition.** `h2_fraction_of_remainder` in the build file, refused if it
  differs from the scalars' `h2_fraction`; ammonia from the raw bundle where there is a column.
- **Schinder's.** The shared tool takes them as a new set, `schinder2011`, in
  `species_master.toml`: 5.0558e-18 and 1.3e-18 cm3 per molecule in N units are 135.84 and 34.93
  at STP times 1e6, entered with enough digits to return the printed values, source and misprint
  in comments. **So the scalars-file key of §7 is not needed.** His composition is
  `h2_fraction = 1 / 1.11`, with no ammonia column, which the tool already allows.
- **Their wind against kind W.** Kind W holds a wind on latitude and pressure. `casspian-wind-from-curve`
  builds Sanchez-Lavega's curve altitude independent with the north reflected into the gap, which
  is their mirrored northern profile. What it cannot express is constancy on cylinders. At 1.5 to
  2.1 deg a cylinder through the top of the profile, 400 km above 1 bar, passes outside the 1 bar
  equatorial radius, so their wind aloft is the curve's value at or near the equator. The curve is
  flat to a few m/s there. **Estimate, not run:** 10 m/s in the wind changes effective gravity by
  4e-4 of itself, about 0.05 K. A comment. It can be measured only once the profiles are ingested
  (Step 2 acceptance 2 does).
- **A 20 km error in the anchor radius.** Gravity changes by 2 × 20 / 60300 = 6.6e-4, and the
  reduced temperature with it: about 0.07 K at 100 K. **An estimate, not run,** and a comment, as
  expected.
- **Ruling L. The error rule.** `on_curve` interpolates sigma linearly in `ln p`. §4 says linear
  in `ln p` in `ln sigma`, "as `lindal_temperature_uncertainty.csv` does", which it does not.
  Changing `on_curve` would change the Voyager profiles' kind T. Proposed: the rule stays as
  coded, and §4 is reworded; between Schinder's bars at 100 and 10 mbar the two differ by up to a
  factor of 2.5.
- **The anchor isobar** is fixed at 100 mbar in the shared stage two. All three profiles hold it.

## 6. The boundary rule, sized

`tests/step24_0/size_boundary.py`, output `reports/step24_0/boundary.txt`. A reduced calculation,
not the fit: the zonal mean at the equator under a flat prior, three profiles on the wind grid's
layers, each with `voyager_fit_4.toml`'s radio errors and Rev 123E's bars.

Posterior sd of the temperature (K):

| Layer (mbar) | `sigma_b` | no boundary term | as specified | rank one, each profile its own | rank one, common to the three |
|---|---|---|---|---|---|
| 1.06 | 1.4 | 9.28 | 9.32 | 9.32 | 9.39 |
| 0.67 | 2.2 | 9.46 | 9.55 | 9.55 | 9.73 |
| 0.42 | 3.6 | 9.65 | 9.87 | 9.87 | 10.29 |
| 0.27 | 5.6 | 9.82 | 10.34 | 10.34 | 11.32 |
| 0.17 | 8.9 | 9.82 | 11.09 | 11.09 | 13.27 |
| 0.11 | 14.2 | 9.82 | 12.78 | 12.78 | 17.23 |

- **As specified against a rank-one term, each profile its own: no difference** in the sd, and
  0.2 K at most in the mean (a 15 K error in one profile of three with unequal bars).
- **The posterior mean does not change at all** when the three profiles have one error curve: the
  estimate is then their mean under any covariance.
- **What does matter is that the error is common.** All three start from the same 150 K at the
  same pressure within 3.6 deg of each other, so the error does not average down over three
  profiles. Treated as independent, the sd is understated by 0.4 K at 0.4 mbar, 1 K at 0.27 mbar
  and 4.5 K at 0.11 mbar. Below 0.5 mbar it is under 0.2 K.
- **Not material below about 0.3 mbar; material above it.** The fit's top is 0.2 mbar. Proposed: a
  rank-one term common to the profiles that state one boundary is specified only if rows above
  0.3 mbar are kept (ruling J); otherwise the rule stands as written, with this as a comment.
- **Above 1 mbar the radio's absolute level is uncertain by 9 to 10 K whatever is done,** because
  `sigma_rep` is at its 15 K cap for each of three profiles. This sets item 9.

## 7. The equatorial anchor

Every function of `refrac/`, `forward/`, `lib/`, `tools/section/`, `tools/profile_inputs.py`,
`hydrostatic_height` and `tools/estimation/` was read for this. The function-by-function list is
long and is kept in `reports/step24_0/equatorial_audit.md`.

**The reduction, the transfer and the section: nothing assumes the anchor away from the equator.**
- No division by `sin φ`, `tan φ` or the Coriolis parameter at the anchor or on a path. The shear
  kernel multiplies by `sin φ`; `omega_abs` divides by `cos φ`, a matter for the poles.
- No geostrophic reading at the anchor: it reads `u(φ_c)` by interpolation.
- No hemisphere or ordering assumption. Paths run either way and across the equator.
- The latitude fixed point converges: 9 to 10 iterations at 1.84 and 2.58 deg against 6 at
  36.3 deg, inside the limit of 20 (probe).
- The anchor partials' central differences do not straddle the equator at 1.5 deg, and agree with
  the analytic form when forced to (probe).
- `lib.geoid.radius_at`, which refuses an interval straddling the equator, has no caller in `src/`.

**Risks, in the fit and in the mesh.** None was run in a fit; 1 to 3 rest on the code as read and
on library probes.

1. **The linearization leaves out the term that dominates near the equator.** The balance is
   `(d ln T / dφ)_p = w s + a`, and the radio and stability rows are `∫ w Δs dφ` only
   (`radio.py` 232, `driver.py` 615 to 617): the change of `a` with the state is not written.
   `w` goes as `sin φ` and `a` does not vanish. A probe with the real `balance_weight` and
   `wind_term`, for a shear odd in latitude, on the path Rev 123E to Rev 125I:

   | Level | kept by the row | left out |
   |---|---|---|
   | 10 mbar | -0.031 K | -0.24 K |
   | 30 mbar | -0.031 K | -0.17 K |
   | 300 mbar | -0.032 K | -0.019 K |

   On the Voyager path from 30.8 N to 26.1 S the left-out part is 1 percent. The forward runs are
   exact; only the fit's rows are short. The passes would still relinearize, but with a Jacobian
   that misses most of the response, and the posterior is formed from the same rows.
   `voyager_fit_4` had its 3.0 S target on a long path where the kept term is large; here every
   radio path is short and equatorial.
2. **Targets within 2 deg of the reference carry almost no information on the shear.** For a shear
   even in latitude the path integral from 1.5 N to 1.5 S is zero by symmetry; 10 m/s per scale
   height moves the delivered temperature by 0.0002 K there and 0.02 K toward 2.1 N. The radio
   then fixes the level and little else, and the level offset takes what the three share. This is
   the limit of §0a item 1 seen in the rows.
3. **The stability rows next to an equatorial reference have little authority,** for the same
   reason. If the product's reference is within the tolerance of the adiabat in a layer, the
   delivered latitudes beside it inherit that, and the outcome test may not be reachable.
4. **"The reference's own latitude has no row" is a comment, not a rule** (`driver.py` 397 to
   399). It held because 30.8056 is not on the grid. With the present 2.5 deg grid neither 1.5 nor
   2.1 is on it either; on a 0.5 deg grid 1.5 would be.
5. **Mesh nodes that coincide to rounding are not merged** (`lib/mesh.py` 159 to 172). Not
   triggered by the present grid or by latitudes that come from a reduction.
6. **The base wind within 5 deg of the equator is a bridge** (`tools/iris/iris_wind.py`,
   `EQUATORIAL_BAND_DEG`). Nothing fails; the start carries no balance there. The two-starts check
   covers it.

Proposed: Step 2 acceptance 5 ("nothing singular at the equatorial anchor") stands as written.
Risk 1 is for a ruling before Step 3: either the rows gain the wind term's derivative, which is a
change to the fit beyond this specification's "machinery as it stands", or the fit is run as it is
and the synthetic test of Step 3 acceptance 2 is left to show whether it recovers.

## 8. The fit's generalization

**That `voyager_fit_4.toml` reads unchanged:** yes, with a reader that takes a table as an array of
one. `driver.py` 366 reads `c["gradient"]` as a table; its keys need no change. The wind file
records that control file's sha256 and nothing else, so the hash holds.

**That no recorded hash covers `iris_properties.toml`:** confirmed. Its name appears only in four
fits' control files and one report's; its sha256 and md5 appear in no file, binary files included.
A fit's wind file records its control file only; its level file records the control file, the
reference's kind T and its uncertainty file. So the row tables and property files are tied to a
fit only by the paths in its control file. A comment.

**What changes in the reader.**
- `[gradient]` or `[[gradient]]`, each entry with its `data`, `properties`, `levels_Pa`,
  `sample_deg`, `gap_deg`, `[systematic]`.
- `levels_Pa` keys are read with `int(k)`. 145.1 and 2.1 mbar need `float(k)` with quoted keys;
  `110` reads the same.
- The systematic's length and form are read once for all groups (`driver.py` 404); per entry now.
- The group label is fixed as `"IRIS {level} mbar"` (`gradient.py` 75). Winds at a level take the
  data file's stem. Taking the stem here renames Voyager's groups to `iris_temperatures 110 mbar`,
  which changes label strings and the wind file's `iris_systematic_per_rad` text, not a number.
  Six test scripts select on the `IRIS` prefix. **A ruling:** the label stays as it is for a table
  of that name by no rule I can state without naming the source, so I propose the stem, and that
  acceptance 1 compares numbers.
- The attribute names `iris_systematic_per_rad` and `iris_systematic_latitude_correlation` name a
  source in a general tool.

**What changes in the operator.**
- `LAYER_THICKNESS` from each property file. The five-point quadrature is fixed for half a scale
  height; a width of 1 to 2 scale heights needs more points for a spline with knots every half
  scale height. Proposed: the count follows the width.
- **Ruling E. The rows are gradients, and the present formation does not fit binned data.**
  - Each level's points are fitted in latitude by a local line in a 4 deg window, widened where
    there are fewer than 3 effective points; the row is the fitted slope every `sample_deg`, and
    its error is the scatter of the residuals about the fit (`iris_temperatures.fit`).
  - IRIS has many retrievals per window. Sinclair has one point per 5 deg, the limb sets one per
    5 to 10 deg. The window widens to reach three points and the error comes from one or two
    degrees of freedom. A contour's points have no scatter at all.
  - The source's stated error is never read, against §3 rule 4.
  - Proposed: where a table carries a `temperature_uncertainty_K` column, the gradient's error is
    the stated errors carried through the same linear fit, with `sigma_rep` added there if ruled;
    where it carries none, the scatter, as now. The column is the standard form, so no key and no
    source is named. `voyager_fit_4` is unchanged because its table has no such column.
  - Fletcher's repeated months at one latitude then enter as repeated points of one fit with
    independent errors, the shared part in `[systematic]`, as §5 intends.
  - This is more than "the reader and operator for an array", and belongs in Step 3's deliverables
    by name.
- **Rows at different levels of one limb sounding share its errors.** The operator's blocks are
  independent by level. Left as it is, a sounding's altitude error counts as independent at each
  of four levels. The uncertain-level term covers it within a level only. A comment unless ruled.

## 9. Representativeness of limb rows, sized

`tests/step24_0/size_representativeness.py`, output `reports/step24_0/representativeness.txt`. A
reduced calculation on one isobar: the prior's contrast (15 K, 5 deg), the radio's level at the
equator from item 6, and the two limb sets with their stated errors. Each dataset has a free
offset, since rows are gradients. No vertical coupling and no fitting window: indicative sizes.

Posterior sd of the temperature (K). A: `sigma_rep(p)` on every limb row. B: none.

| Level | Reading | at the equator | 10 N, 20 N | 30 N to 79 N, two datasets | 30 N to 79 N, one dataset |
|---|---|---|---|---|---|
| 10 hPa | A (5 K) | 3.1 | 7.6 | 11.7 | 7.5 |
| 10 hPa | B | 3.1 | 4.2 | 9.9 | 4.2 |
| 1 hPa | A (15 K) | 9.4 | 16.8 | 18.7 | 16.8 |
| 1 hPa | B | 9.4 | 9.6 | 13.1 | 9.6 |
| 0.3 hPa | A (15 K) | 11.0 | 17.7 | 19.6 | 17.7 |
| 0.3 hPa | B | 11.0 | 11.4 | 14.5 | 11.4 |
| 0.11 hPa | A (15 K) | 16.8 | 21.8 | 23.4 | 21.8 |
| 0.11 hPa | B | 16.8 | 17.0 | 19.3 | 17.0 |

With 0.9 K in place of `sigma_rep`, the rms of Guerlet's 2.5 K waves, the numbers are B's within
0.2 K.

- **Under A the limb rows add almost nothing above 1 mbar.** `sigma_rep` equals the prior's 15 K,
  so the delivered sd away from the equator is the prior's.
- **Under B the limb rows hold the contrasts to about 2 K,** and the delivered sd is the radio's
  own level error everywhere the rows reach.
- **Either way the stratosphere above 1 mbar is uncertain by 9 to 17 K in absolute temperature,**
  because the radio's level is (item 6). The reading changes the gradients, and so the wind, far
  more than the absolute temperature. Whether `sigma_rep` on the radio profiles themselves is
  right at these levels is the larger question, and it is `voyager_fit_4`'s value.
- **Ruling I.** As two datasets, the February set ends at 20 N and the September set begins at
  25 N, and no gradient row spans the gap. The level is passed across it by the prior alone, and
  the north loses 4 to 6 K of sd. Read as one dataset (both are in Sylvestre's Fig. 7, by one
  algorithm) the gap closes, at the cost of a gradient formed from soundings seven months apart.
  At 2.1 mbar Sinclair's rows span it in any case.
- **Ruling J.** At 0.1 hPa the radio profile is at its assumed boundary and at 0.01 hPa there is
  none, so rows there have no level to hang from; both are above the fit's `top_Pa`.

## 10. The epoch

Where one date or `Ls` is required, and what is done with it. **No date and no `Ls` enters any
computed number in `src/`.**

| Where | Required | What is done |
|---|---|---|
| run namelist `[run] solar_longitude_deg` (`lib/control.py` 560, 827) | yes, a number in [0, 360) | copied to products; compared with each input's, a warning on a mismatch |
| run namelist `[run] date` (836) | no; if given, **parsed as one ISO date** | copied |
| raw bundles' `[source]`: `observation_date`, `solar_longitude_deg`, `subsolar_latitude_deg`, `solar_longitude_source` (`SEASON_KEYS`) | yes, all four | copied into kinds T, D, N |
| kind N's `solar_longitude_deg` (`forward/transfer.py` 899, `production.py` 582) | yes | copied; `season_matches_run` recorded; the season term is zero |
| composition, gravity, rotation `epoch` | a text | copied |
| wind tool `[epoch] value`, `solar_longitude_deg` | yes | copied |
| fit `[fit] epoch` (`driver.py` 339) | yes, any text | copied to the wind and level files |

- **The fit's epoch can be the interval now:** `epoch = "2009-08-11/2010-12-05"` computes nothing
  and is accepted as it stands.
- **Each radio profile keeps its own date and `Ls`,** which the raw bundle requires and which are
  single dates.
- **Ruling H. The runs.** A run's namelist refuses an interval and requires one `Ls`. Proposed:
  the base run, the target runs and the product's runs carry the reference sounding's own date and
  `Ls`, as Lindal's runs carry his, with a comment that the fit's epoch is the window. The
  mismatch against a target's `Ls` is a warning and a recorded flag, as it was for Voyager 1
  against Voyager 2. The product then records a nominal `Ls` in its run files, against §1
  item 2's "no nominal `Ls`"; the alternative is a change to the model's reader, which I would
  not make without a ruling.

## 11. The within-window check

Rows removed (dated before 27 April 2010), the radio kept:
- Sinclair 2009 (4 November 2009), both levels, all latitudes;
- Fletcher's rows before the cell that holds 27 April 2010, if ruling A keeps the set;
- the equatorial limb set (13 February 2010), all levels.

Rows kept: Sinclair 2010 (85 S to 10 N), Fletcher's later cells, Sylvestre, Sayanagi.

- **What it can test:** drift at 110 and 330 mbar where Fletcher has rows in both halves, and the
  consistency of the reference level with the later data.
- **What it cannot:**
  - the equatorial stratosphere above 2 mbar, as the specification says;
  - 145 and 2.1 mbar north of 10 N, where the removed 2009 rows are the only data: a change there
    is lost coverage, not drift;
  - the wind, which has one date.
- Sinclair's 2009 against 2010 at the equator at 2.1 mbar is 140.1 ± 0.6 against 138.8 ± 0.7 K in
  his Table 2: 1.3 K in 11.5 months, the drift measured directly.
- **A key the check needs:** which rows to leave out. Proposed: none in the fit; the check's
  control file names tables the ingest writes without the early rows, under the check's own
  directory in `reports/`, so no key and no date arithmetic enters the fit.

## 12. Cost

Not timed: no run exists yet. From `voyager_fit_4` (2.8 h, about 16 minutes a linearization and
solve at `n = 2`):

| Part | Against `voyager_fit_4` |
|---|---|
| target runs per pass | 2 short paths against 3 long ones: less |
| product's section, two marches | the same 175 deg in all |
| stability rows | the same grid |
| balance weights and wind terms | each temperature-row level costs 5 pressures, 15 with a range. Voyager has 5 placements, 25 pressures. Four nadir levels, four limb levels with ranges and up to five contour isobars with ranges give up to 31 placements, 155 pressures, more if the quadrature grows with the width |
| the solve | 350 wind rows against 260; temperature rows a few hundred more |

- **The weights are the part that grows,** by a factor near 6. What share of the 16 minutes they
  are now I do not know; the first Cassini linearization will be timed by part and reported before
  the fit is run.
- **Fits in Step 3:** the fit, a second start, two reference swaps and the within-window check,
  five fits beside the synthetic test. At `voyager_fit_4`'s 2.8 h each that is about 14 hours of
  machine time, run one at a time in the background.

## 13. The keys

| Key of §7 | Proposed | Needed |
|---|---|---|
| `[[gradient]]` as an array | as it is, per entry; `levels_Pa` keys read as numbers | yes |
| the vertical width of a row | `layer_thickness_ln_p`, required, in each property file | yes |
| zonal means or made at one place | `zonal_mean = true` or `false`, required | only if the ruling on item 9 lets `sigma_rep` apply to some rows |
| each level's range | `level_range_Pa`, as now | yes |
| `p_b`, `T_b` | `[boundary] pressure_Pa`, `temperature_K` in the scalars file, with the quotation | yes; ingest only |
| the source's molecular refractivities | none: a set `schinder2011` in `species_master.toml` under the existing `species_set` | not needed |
| `sigma_boundary` | a constant with its basis in the shared function | no key |
| `prefix` optional | `casspian-composition` requires it today (`REQUIRED`), as does stage two; both change | yes |

Further, each for a ruling:
- A `temperature_uncertainty_K` column and a `date` column in the row tables. Columns, not keys.
- The fit's top (ruling J): `top_Pa` is an existing key; a different value is a change from
  `voyager_fit_4.toml` that §6 does not name.
- If ruling I joins the limb sets, no key: one table.
- The gradient entries' group label (item 8): no key if the file's stem is the label.

## 14. What blocks

Nothing blocks Step 1 for Schinder, Sinclair, Sylvestre and Sayanagi once C, D and K are ruled.
Fletcher waits on A and the equatorial limb set on B. F is for the author: the two papers, or a
ruling on the CB2 level's range and on the widths. E, G, H, I, J and L bear on Steps 2 and 3 and
can be ruled with this review or before those steps.

## 15. Timings

- The two sizing scripts: under 2 s each.
- Reading the six papers and the code: about 25 minutes of wall time, most of it in the figures.
- No regression: no computed value can have changed, since nothing under `src/` or any data file
  was touched.
