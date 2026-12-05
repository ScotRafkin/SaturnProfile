# REPORT 24, the Step 1 addendum: Sayanagi's widths from the map's vector fills

REVIEW_24_widths_stop and the author's ruling (d). Follows `REPORT_24_widths.md`. The cells are
separable from the drawing, so the fallback (a) was not needed. Check 8 passes, 8 of 8 in the
script. To be reported with Step 3; nothing of the widths work is committed.

Latitudes here are planetocentric, the source's.

## 1. What was built

- **`src/casspian/tools/figures/vectormap.py`, `along(paths, at, axis)`.** General: a map drawn as
  filled vector cells, read along a line of constant page x or y. The value at a point is the fill
  of the last painted path that covers it, by each path's own fill rule. It returns the edges where
  the line crosses a cell's boundary and the fill between them. No rendering, no pixel.
- **Sayanagi's ingest** takes the filled paths inside the panel's frame as the map's cells and
  reads each row on its own line. The gray is one less the fill's black. The rendered page is used
  only for the overlay picture.
- **The width rule is unchanged** (`figures/trough.py`). Each stretch of one gray is given to it as
  its two ends, so a half-depth crossing falls exactly on a contour's edge.
- No row where the row's line is not painted from one side of the frame to the other.

**What the drawing is.** 2,389 filled paths inside the frame, in 65 levels of black from 0 to
0.988, painted in order; 198 stroked paths (frame, ticks) that are never read. The white corners
above 58 N are cells of zero black, the map's no-data level, and read as white, as they rendered.

**Check of the reading against the rendered page,** row by row from 15.5 to 69.5 N: the two agree
to a median of 5 to 8 gray levels of 255 at every row. That offset is the renderer's conversion of
black to gray, which is not exactly linear. The large differences are confined to the ticks, the
frame and slivers at the map's edge.

## 2. Two changes in what a row reads, both following from the ruling

- **One line, not a 0.1 deg average.** The rendered read averaged the gray over one pixel of the
  map in latitude. The vector read takes the row's own line.
- **The fill's black, not the rendered gray.** The linear scale is now the drawing's own number.
  The background is the row's median gray by length along the row.

These move most rows a little (§3).

## 3. Every row that changed against REPORT_24_widths

`tests/step24_3/sayanagi_widths.py`; all rows with the three errors side by side in
`reports/step24_3/sayanagi_widths.csv`, the list in `sayanagi_widths.log`; overlay redrawn,
`reports/figures/step24_3_sayanagi2013_fig14b_widths.png` (red: both sides at half depth; orange:
one side, mirrored).

| | accepted at Step 2 | REPORT_24_widths | now |
|---|---|---|---|
| rows | 89 | 87 | 89 |
| error, median (m/s) | 14.1 | 14.1 | 14.2 |
| error, range (m/s) | 8.4 to 46.3 | 3.9 to 43.5 | 8.0 to 39.4 |
| both sides at half depth; one side | not recorded | 80; 7 | 83; 6 |

- No row at 15.0 and 70.0 N only: those lines lie on the map's edge.
- Wind equal to his file at every row.
- **80 of the 89 rows changed** against REPORT_24_widths. Of the 78 with a row in both, the change
  has a median of 0.6 m/s; 21 change by more than 1 m/s; the largest is 6.9 m/s.

**The rows near the frame,** error in m/s:

| latitude (deg N) | accepted | REPORT_24_widths | now | sides |
|---|---|---|---|---|
| 15.5 | 18.1 | no row | 17.8 | 2 |
| 16.0 | 18.7 | 18.7 | 17.9 | 2 |
| 69.0 | 10.8 | 9.3 | 10.5 | 2 |
| 69.5 | 11.9 | 3.9 | 10.8 | 2 |

The tick is gone from 69.5 N, and all four now reach half depth on both sides, so a tick was
stopping a side at 16.0 and 69.0 N as suspected.

**Rows that changed by more than 2 m/s,** or gained a row:

| latitude (deg N) | REPORT_24_widths | now | sides |
|---|---|---|---|
| 15.5 | no row | 17.8 | 2 |
| 30.0 | 13.0 | 15.3 | 2 |
| 38.0 | 12.6 | 16.4 | 2 |
| 40.0 | 43.5 | 39.4 | 1 |
| 41.5 | 18.3 | 24.4 | 2 |
| 47.5 | 11.2 | 13.5 | 2 |
| 49.5 | 14.1 | 20.3 | 2 |
| 63.5 | no row | 24.3 | 1 |
| 69.5 | 3.9 | 10.8 | 2 |

The other 71 changed rows move by 2 m/s or less; every one is in the log.

**Near 40 N:** 15.4, 39.4, 37.2, 33.8, 24.4, 23.3 m/s from 39.5 to 42 N, against his estimate of
20 to 30. Still wide at 40 to 41 N, where the band is one trough in the drawing.

The trough's minimum lies within 2.9 m/s of the table's speed at every row, median 0.3 m/s (5.6
and 0.5 on the rendered page).

## 4. Check 8

`tests/step24_2/accept_step24_2.py --skip-rebuild`: **8 of 8.** Check 8: 111 grid latitudes, 91
with a row in his file, 2 dropped for no width (15.0 and 70.0 N), 89 rows written; wind equal in
value at every row; error median 14.2 m/s, 8.0 to 39.4.
- The script's check 8 still names Step 2's overlay figure, which shows the old widths. The current
  picture is the `step24_3` one. I left the script's line alone; say if it should point there.

## 5. Timings

- The table, the comparison and the overlay: 6 s. Reading the page's paths and the 111 rows of
  fills takes about 5 s of it; the rest is the overlay's page render.
- The acceptance script without the rebuild: about 4.5 min, as before.

## 6. For ruling

- **6.1 One line or the map's pixel.** The row is read on its own line. An average over the map's
  0.1 deg pixel, as before, is possible from the fills too (several lines, averaged by length). I
  did not build it; it was not asked, and the single line is the exact reading of the drawing.
- **6.2 Rows on the map's edge** (15.0 and 70.0 N) have no row because the line there is not
  painted across the panel. Unchanged in effect from before.
- **6.3 `FRAME_MATCH = 1.0`** page unit in the ingest: how close a row's painted ends must come to
  the frame to count as painted across. A constant in code, not a key.

## 7. Files, beyond those of REPORT_24_widths §6

New: `src/casspian/tools/figures/vectormap.py`; this note.
Changed again: `src/casspian/tools/sayanagi2013/cloud_table.py`;
`data_static/winds/sayanagi2013_cb2_20100907.csv` and `.toml`;
`tests/step24_3/sayanagi_widths.py`; the overlay figure.
`reports/step24_3/table_rendered_page.csv` (not tracked) is the table of REPORT_24_widths, kept
for the comparison.
