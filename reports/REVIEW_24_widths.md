# REVIEW 24, Step 1 addendum: Sayanagi's widths from the vector fills

Reviewer's note on `reports/REPORT_24_widths_b.md` (6,192 bytes), with `reports/step24_3/sayanagi_widths.log`
and `accept_check8.log`. Ruling (d) of REVIEW_24_widths_stop. 5 December 2026.

## 1. Verdict

**Accepted.** The map is now read from its painted cells, so the frame and ticks can no longer
enter a row. The four rows near the frame read real signal on both sides (15.5 N 17.8, 16.0 N 17.9,
69.0 N 10.5, 69.5 N 10.8 m/s; the 3.9 m/s is gone). Check 8 passes, and the script's other seven
checks pass unchanged. Wind equal to Sayanagi's file at every row. 89 rows, error median 14.2 m/s,
8.0 to 39.4.

The cross-check against the rendered page is the right one: the two readings differ by 5 to 8
gray levels in 255 everywhere except at ticks, frame and edge slivers. So the change is in what is
read, not in how the rule behaves. Most rows moved by under 1 m/s (median 0.6); 21 by more than 1 m/s, the largest
6.9 m/s. Changes of that size are what reading one line, rather than a 0.1 deg pixel average,
gives where a row runs near a contour's edge. It is the drawing read more exactly.

## 2. The three points for ruling

- **6.1 One line per row, not a 0.1 deg average.** **Keep one line.** The fills are filled contours,
  already the authors' smoothed picture of the correlation; an average across lines would add a
  smoothing of our own, and the row's latitude is Sayanagi's own. The rows are already 0.5 deg
  apart for the oversampling reason (§11d item 1).
- **6.2 No row at 15.0 and 70.0 N,** where the line runs on the map's edge. **Keep.** No data, no row.
- **6.3 `FRAME_MATCH = 1.0` page unit** as a constant in code. **Keep,** with its basis in a comment (how
  closely a painted cell must meet the frame for the drawing to count as reaching it). It selects nothing about the data, so it is not a key.

**Comment:** near 40 N the errors stay at 34 to 39 m/s against Sayanagi's 20 to 30. The drawing
shows one wide trough there, and the rule reads what is drawn, so this is not a reading fault.
Larger errors are conservative. Step 3's wind misfit by latitude will show whether these rows fit
inside their errors.

**Housekeeping:** point check 8's figure line at the `step24_3` overlay, since the Step 2 picture
shows widths no longer in use.

## 3. Message for the coding agent

> Sayanagi widths addendum reviewed (reports/REVIEW_24_widths.md) and accepted; SPEC_24 v0.9 §11g.
> Keep one line per row, no row at 15.0 and 70.0 N, and `FRAME_MATCH` as a code constant with its
> basis in a comment. Point check 8's figure line at the `step24_3` overlay. Commit the addendum
> (vectormap.py, trough.py, the ingest, the table and property file, the test and overlay) with its
> state row, so that Step 3 starts from a committed table. Then begin Step 3 under SPEC_24 v0.9.
