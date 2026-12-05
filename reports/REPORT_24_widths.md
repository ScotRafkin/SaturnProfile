# REPORT 24, the Step 1 addendum: Sayanagi's widths by the general rule

SPEC_24 v0.8 §11f item 3. Step 2 is committed (`83c076c`, state row `c0957af`, pushed). This note
is early, ahead of Step 3, because of one finding the ruling did not foresee (§3). **Stopped
there; nothing of this note is committed.**

Latitudes here are planetocentric, the source's, as the rows are named by them.

## 1. What was built

- **`src/casspian/tools/figures/trough.py`, `half_depth_width(x, signal, at, background)`.**
  General: it names no source, row or coordinate. From the sample nearest `at` it follows the
  signal down to the trough's minimum; on each side it walks out to half depth or the first local
  maximum, whichever comes first; one side short of half depth, twice the other side's half-width;
  both, no width. A run of equal samples is one place (the figure is filled contours), and running
  off the signal's end counts as stopping short.
- **Sayanagi's ingest calls it,** with the row's median gray as the background, then divides by
  2.355 and adds 3.8 m/s in quadrature, as before. Its own width code is gone.
- **The property file** now states the error's basis and that the gray scale is taken as linear in
  the correlation signal, the figure having no scale bar. Comments only; no key added.
- One difference from the old rule that follows from the ruling's words: the depth is taken at the
  trough's minimum, not at the table's speed. The two differ by a median of 0.5 m/s, at most 5.6.

## 2. Every row whose error changed

`tests/step24_3/sayanagi_widths.py`; log and every row in `reports/step24_3/sayanagi_widths.log`
and `.csv`; the widths over Fig. 14b in `reports/figures/step24_3_sayanagi2013_fig14b_widths.png`
(red: both sides at half depth; orange: one side, mirrored; blue cross: no width).

- Rows: 89 before, **87 after.** Wind equal at every shared row.
- Error: median 14.1 m/s before and after; range 8.4 to 46.3 before, 3.9 to 43.5 after.
- Both sides at half depth on 80 rows; one side on 7.

| latitude (deg N) | before (m/s) | after (m/s) | sides at half depth |
|---|---|---|---|
| 15.5 | 18.1 | no row | 0 |
| 24.5 | 18.0 | 17.9 | 2 |
| 36.0 | 10.9 | 10.8 | 2 |
| 40.0 | 46.3 | 43.5 | 1 |
| 45.0 | 25.9 | 25.5 | 2 |
| 51.0 | 28.6 | 15.5 | 1 |
| 57.0 | 13.7 | 14.7 | 1 |
| 60.5 | 28.7 | 19.0 | 1 |
| 61.0 | 27.7 | 14.2 | 1 |
| 63.5 | 39.3 | no row | 0 |
| 69.0 | 10.8 | 9.3 | 1 |
| 69.5 | 11.9 | 3.9 | 2 |

- The other 77 rows are unchanged.
- **Near 40 N the rule changes little:** 15.3, 43.5, 38.2, 35.0, 18.3, 22.3 m/s from 39.5 to 42 N
  (was 15.3, 46.3, 38.2, 35.0, 18.3, 22.3), against his estimate of 20 to 30. At 40.5 and 41 N both
  sides reach half depth with no local maximum between: the wide dark band there is one trough in
  the figure's gray, not two.
- 63.5 N: the gray at the table's speed is 166 to 167 against a background of 197, and both sides
  meet a local maximum before half depth.

## 3. The finding: rows inside the frame's tick marks

**The row at 69.5 N reads a tick mark, not the correlation.** The panel's long ticks reach 2.8 to
3.4 points into the frame, 0.96 to 1.16 deg of latitude. The row at 69.5 N lies 0.5 deg inside the
top frame, and the tick at -10 m/s falls 1 m/s from its speed of -9 m/s.
- Along that row the gray is 166 to 169 around the speed and 32 on the tick.
- The rule follows the signal down into the tick: width 1.6 m/s, error 3.9 m/s, which is the
  navigation error alone.
- The old rule took the floor at the table's speed and so stepped over the tick (11.9 m/s).

**Rows that can be touched the same way** are those within a long tick of either frame: 15.5, 16.0,
69.0 and 69.5 N (15.0 and 70.0 N are on the frame and already have no row).
- 15.5 N: no width now. The gray near its speed is flat at 127 to 130; I have not looked at which
  side stops where.
- 16.0 N: 18.3 m/s, one side. 69.0 N: 9.3 m/s, one side. Neither minimum is on a tick, but a tick
  may be what stops a side.

**Not done, for your ruling.** The table on disk holds the 3.9 m/s row as the rule gives it. The
choices I see:
- (a) the ingest gives no row where the row's latitude lies within the long tick's length of the
  panel's frame, measured from the figure (it already measures the ticks for the axes). Four rows
  go: 15.5, 16.0, 69.0, 69.5 N. Not a named row: any panel, by its own ticks.
- (b) the ingest hands the general function only the part of each row clear of tick marks, the
  ticks found from the vector drawing. Keeps the rows; more code, and the two rows nearest the
  frame still read gray under antialiased tick edges.
- (c) leave it, and the row stands at 3.9 m/s.

I would take (a).

## 4. Checks

- Table against his file (check 8's test, run by hand on the new table): wind equal at every row;
  87 rows; 20 grid latitudes in his gaps; 4 with no width (15.0, 15.5, 63.5, 70.0 N).
- The step's acceptance script was not run again; nothing it reads but this table changed.

## 5. Timings

The table, the comparison and the overlay: 5 s, nearly all of it rendering the page.

## 6. Files

New: `src/casspian/tools/figures/trough.py`; `tests/step24_3/sayanagi_widths.py`;
`reports/figures/step24_3_sayanagi2013_fig14b_widths.png`; this note.
Changed: `src/casspian/tools/sayanagi2013/cloud_table.py`;
`data_static/winds/sayanagi2013_cb2_20100907.csv` and `.toml`.
