# REPORT 24, Step 1: the figures read

Coding agent, 4 December 2026. SPEC_24 v0.3, §9 Step 1, under the rulings of §11a. Acceptance:
`tests/step24_1/accept_step24_1.py`, log and full readings under `reports/step24_1/`, overlays in
`reports/figures/step24_1_*.png`. **6 of 6 pass; acceptance 3 is the reviewer's.** Nothing is
committed. Eleven points need a ruling or a look (§6).

## 1. What was built

**General tools, `src/casspian/tools/figures/`** (no source named in any of them):

| Module | Does |
|---|---|
| `pdf.py` | Ghostscript only: renders a page; lists a page's painted paths with color, width, dash and drawing order from the content stream; returns an embedded image in its own pixels |
| `calibrate.py` | an axis from its ticks, linear or log, with every tick's residual |
| `vector.py` | selects paths by their properties; ticks on a frame line; crossings; bridged stretches; width at a fraction of the maximum |
| `raster.py` | the SPEC_15 tracing functions made general, and markers by color |
| `colorkey.py`, `contours.py`, `table.py`, `overlay.py` | a color key's cells; contours on an isobar; the standard table; a figure with readings over it |

**Ingest, one module per source:** `tools/schinder2011/`, `tools/sinclair2014/`,
`tools/fletcher2016/` (with `functional_derivatives.py` for Fletcher et al. 2007 Fig. 1),
`tools/sayanagi2013/`, `tools/sylvestre2015/`. About 2600 lines in all with the acceptance script.

**Moved or changed.** `read_csv` is in `lib/io.py`; `tools/lindal/radio_profiles.py` imports it and
calls the general raster functions (114 lines shorter). `lib/latitude.py` gains
`planetographic_from_ellipsoid`, the inverse of the function already there, for Sayanagi's
planetocentric curve.

**Tables and property files written:**

| File | Rows | Columns beyond the standard |
|---|---|---|
| `occul_data/schinder2011/rev123e.csv` | 414 levels, 0.102 to 1380 mbar | |
| `occul_data/schinder2011/rev125e.csv` | 408, to 1202 mbar | |
| `occul_data/schinder2011/rev125i.csv` | 320, to 158.5 mbar | |
| `data_static/temperatures/sinclair2014_fig8.csv`, `.toml` | 40 | `date` |
| `data_static/temperatures/fletcher2016_fig4.csv`, `.toml` | 274 | `solar_longitude_start_deg`, `solar_longitude_end_deg`, `date` (an interval) |
| `data_static/temperatures/sylvestre2015_fig7.csv`, `.toml` | 36 | `date` |
| `data_static/winds/sayanagi2013_fig15a.csv`, `.toml` | 81 | |

## 2. Acceptance

**1. Calibration (pass).** 28 axes, every tick in `reports/step24_1/calibration.txt`.
- Vector figures: largest residual 0.017 page units (Schinder's temperature axis, 0.011 K); every
  other axis under 0.009 page units. In data units: 0.011 K, 0.00003 dex (Schinder); 0.004 deg,
  0.0005 K (Sinclair Fig. 8); 0.006 deg, 0.0005 K (Fletcher Fig. 4); 0.003 deg of `Ls` (Fletcher's
  key); 0.018 m/s, 0.003 deg (Sayanagi).
- Raster figures: Sylvestre 0.82 px (0.15 deg) in latitude and 0.65 px (0.064 K) in temperature;
  Fletcher 2007 0.53 px (0.001 dex).

**2. What the sources state (pass).**

| Source states | Read | Difference | Against |
|---|---|---|---|
| Schinder: 150 K at 0.1 mbar | Rev 123E 148.44 K, Rev 125E 149.71 K, Rev 125I 149.99 K at the curves' tops | -1.56, -0.29, -0.01 K | 2 K allowed (§11a); reading error 0.10 K |
| Sinclair Table 2: 140.1 ± 0.6 K (2009) | Fig. 9 solid curve at 2.1 mbar 140.16 K | +0.06 K | the table's rounding, 0.05 K |
| Sinclair Table 2: 138.8 ± 0.7 K (2010) | Fig. 9 solid curve 138.83 K | +0.03 K | the same |
| Sayanagi: -12 ± 3.8 m/s at 32.6 N, 7 Sep 2010 | -15.0 m/s | -3.0 m/s | inside the stated spread; 8 reading errors (0.35 m/s) |
| Sylvestre Table 2: -2.0 +1.0 K at 10 hPa | drawn bars, medians -2.01 +2.01 K | larger half 1.97 to 2.09 K against 2.0 | 0.12 K (two positions, a pixel each) |
| Sylvestre Table 2: -0.9 +1.1 K at 1 hPa | medians -0.89 +1.09 K | larger half 0.99 to 1.19 K against 1.1 | 0.14 K |

- **Sinclair's rows come from Fig. 8, not Fig. 9.** Fig. 8's equatorial points at 2.1 mbar are
  140.15 K (2009) and 138.68 K (2010). The 2010 point is 0.14 K below Fig. 9 and 0.12 K below
  Table 2, 40 times the reading error. The paper's two figures differ; the reviewer's own reading
  of Fig. 8 gave the same 138.68 K (REVIEW_24_step0). Under materiality, reported.
- **Sayanagi's curve is steep at 32.6 N:** within 1.5 deg it runs from -23 to +18 m/s. The text's
  -12 m/s and the curve's -15.0 m/s differ by 0.1 deg of latitude at that slope.
- **Sylvestre's drawn bars at 10 hPa are symmetric at 2.0 K;** Table 2 gives +1.0. The larger half
  is what the rows carry, so nothing depends on it.
- **I changed two pass conditions after the first run, and say so.** As first written, Sinclair was
  compared to Fig. 8 (the specification says Fig. 9) with the larger half of a lopsided bar against
  the table's symmetric error, and Sylvestre's halves were allowed one pixel where a half length is
  the difference of two traced positions. Both first conditions were mine, not the specification's.
  No reading changed.

**3. The reviewer's spot check.** Every point read, kept as a row or not, is in
`reports/step24_1/readings_*.csv` (8 files).

**4. Counts.**
- **Schinder:** three profiles at 0.01 dex bins. Six bars on Rev 123E: 8.01 K at 0.3 mbar, 6.00 at
  1, 3.00 at 3, 2.01 at 10, 0.077 at 100, 0.025 K at 1000 mbar.
- **Sinclair:** 98 points read, 2 legend markers set aside, 18 in the gray bands, 40 rows: 13 per
  level for 4 November 2009, 7 per level for 18 October 2010.
- **Fletcher:** 6019 discs, **0 dropped by the color rule**, 100 key cells. Cells 54 to 65 lie
  wholly inside `Ls` 0 to 16.2 (25 August 2009 to 14 November 2010); cell 65 holds no disc. 538
  discs in the window, 274 rows on bins at multiples of 4 deg, 137 per level.
- **Sayanagi:** 404 vertices, 15.0 to 70.0 N planetocentric; 15 bridged stretches, 5 over a
  degree; 81 rows every 0.5 deg.
- **Sylvestre:** 36 rows, 9 per set per level; no marker of the wrong shape; 6 caps hidden under
  curves; 1 marker found only with the curves removed.
- **Contour crossings per isobar, Guerlet 2018 Fig. 3 (2010 panel):** 2 at 10 hPa, 2 at 1 hPa.

**The Guerlet check (a check only, no table).** The contour values are read by eye from the
figure's labels; the contours are stored as outlines, so each crossing is the middle of a pair.
- On the isobars: 110 K at 12.6 S and 10.6 S (squares 110.6 and 109.7 K); 140 K at 4.8 S and 7.7 N
  (squares 140.0 and 140.5 K). All four within 0.6 K.
- At the squares' own latitudes at 10 hPa, interpolating in `ln p` between the map's neighboring
  contours: square minus map from -0.5 to +1.0 K at eight latitudes. At 10 N it is -3.3 K, where
  the 110 K contour is interrupted by its label and the bracket is 100 to 120 K; that one says
  nothing. At 1 hPa the map brackets too few squares to say more.
- The squares and the later reduction agree within the squares' errors wherever the map can be
  read.

**5. SPEC_15 tracing unchanged (pass).** Lindal's Figs. 5 and 6 traced again through the general
raster functions: `voyager1_ingress.csv` and `voyager1_egress.csv` equal to the committed files,
byte for byte.

**6. Overlays, for the author.** Eight figures in `reports/figures/`:
`step24_1_schinder2011_fig1`, `sinclair2014_fig8`, `sinclair2014_fig5`, `fletcher2016_fig4`,
`fletcher2007_fig1`, `sayanagi2013_fig15a`, `sylvestre2015_fig7`, `guerlet2018_fig3` (`.png`).

## 3. Row widths and level ranges (finding F)

| Dataset | Level | Width in `ln p` | From |
|---|---|---|---|
| Sinclair | 145.1 mbar | 1.35 (59 to 229 mbar) | Fig. 5, right panel, solid curve |
| Sinclair | 2.1 mbar | 2.29 (0.59 to 5.8 mbar) | the same |
| Fletcher | 110 mbar | 1.31 (1.21 to 1.41) | Fletcher 2007 Fig. 1a, column at 346 cm-1 |
| Fletcher | 330 mbar | 1.30 (1.25 to 1.36) | the same, 279 cm-1; the peak is at 338 mbar |
| Sylvestre | 10 and 1 hPa | 1.5 | the paper's 1 to 2 scale heights, the middle |

- Both Fletcher widths are under Table 2's 2.05, the upper bound.
- Sylvestre's `level_range_Pa`: the 7 km altitude error over the scale height, half range 0.174 in
  `ln p` at 10 hPa and 0.134 at 1 hPa.
- Sayanagi's `[observation_level] range_Pa = [3.5e4, 5.0e4]` (Garcia-Melendo et al. 2011).

## 4. Regression, by risk

- The moved `read_csv` against the committed one on every table under `occul_data/`: 11 files
  equal in type and value.
- The Lindal tracing: acceptance 5.
- No other suite was run. Nothing in the model, the fit or the forward code was touched, and no
  committed data file changed.

## 5. Timings

| | s |
|---|---|
| Each vector figure read | 0.2 to 1.5 |
| Sylvestre's image, Fletcher 2007 at 600 dpi | 0.6 each |
| Lindal's two figures traced again | 2.9 |
| The eight overlays | 15.0 |
| The whole acceptance script | 23.2 |

The time is Ghostscript: one rewrite or render of a page per figure, and a 400 to 600 dpi render per
overlay.

## 6. For ruling or a look

1. **The key `layer_thickness_ln_p`.** A new section in the temperature property files, one width
   per printed level. Proposed in Step 0; the name is not yet ruled. Nothing reads it until Step 3.
2. **Level keys that are not integers.** Sinclair's levels are 145.1 and 2.1 mbar, written as
   quoted keys. The fit's gradient reader takes `int(k)` and matches `pressure_mbar` exactly, so
   it cannot read this file as it stands. A Step 3 change to a general tool; no computed value of
   `voyager_fit_4` depends on it. I ask before making it.
3. **Sinclair's gray bands.** I left out the 18 points inside the figure's gray bands, of which the
   caption says there is little confidence for low signal to noise. The ruling on overlapping bins did not cover this. They are in
   the readings file with a flag.
4. **Sinclair's widths use the solid curves.** Fig. 5 draws two curves per level; the dotted ones
   give 1.61 and 2.36. The caption gives solid as low emission angle (under 20 deg) and dotted
   as high (over 60 deg); I took the solid. Which suits Fig. 8's rows at each latitude is for
   the reviewer to confirm.
5. **Fletcher's duplicates.** Of 238 places (level, cell, latitude) holding rows, 206 hold one
   disc, 28 two and 4 three: 36 rows in 274 are a second or third reading of the same place and
   cell. Within those places the discs differ by 0.64 K in the median and 4.56 K at most. The
   figure does not say which disc is which spectral resolution. **Proposal:** average each place
   into one row at 1.0 K, since two retrievals from the same spectra at two resolutions are not
   independent; that gives 238 rows. Not done.
6. **Fletcher's window by the key's `Ls` axis.** Cells 54 to 65; the first cell starts at `Ls`
   0.34 and the last ends at 15.32, so nothing after 14 November 2010 enters. Each row carries its
   cell's span.
7. **Sayanagi.** The 15 bridges are found by a vertex step over 3 times the median step; the
   multiple is a module constant, not a ruling. The table is planetographic on his ellipsoid, with
   the planetocentric values recoverable from `lib/latitude.py`.
8. **Sylvestre's caps.** Four halves are short because a piece of a model curve was taken for a
   cap: at 10 hPa, 29.9 N (minus 0.71 K) and 70.0 N (plus 1.55 K); at 1 hPa, 10.1 N (minus 0.79 K)
   and 50.0 N (minus 0.74 K). The rows carry the larger half, which in each case is the other,
   sound half or the panel's median, so no row is affected. The six hidden caps take the panel's
   median. The level range uses M = 2.135 g/mol and g = 10.4 m/s2 as module constants; a comment
   in the property file gives them.
9. **Fletcher 2007 Fig. 1 is a one-bit scan.** The contour count outside the outermost crossing
   (`outside_top`) is read by eye and written as a module constant per level. The ranges in §3 are
   the uncertainty from the peak lying between two contours.
10. **Rev 125E and 125I carry no error column values yet.** Rev 123E's bars are in its own table.
    The ruling that they serve all three is applied in Step 2, in each profile's scalars file, as
    the ruling words it.
11. **Two of the ruled moves are not made:** `hydrostatic_height` and the general stage two to
    `tools/profile_inputs.py`, and the local fit into `tools/estimation/`. Step 1 needed only
    `read_csv`. Step 2's acceptance 1 and Step 3's acceptance test those moves, so I propose to
    make each there. If they are wanted now, say so.

**Also.** STATE.md's SPEC_24 header line still says Step 0 has the go; the spec's status line
gives Step 1 the go and I worked from that. `reports/step24_1/` is ignored by git, as the earlier
step folders are.

Stopped for the review.
