# REVIEW 24, Step 1 addendum stopped: Sayanagi's widths and the frame's ticks

Reviewer's note on `reports/REPORT_24_widths.md` (5,357 bytes). SPEC_24 v0.8 §11f item 3. 5 December 2026.

## 1. What the finding is

Fig. 14b is a shaded map: latitude up the side, shift speed along the bottom, and the gray at each
point is the strength of the correlation, darker where it is stronger. Each wind row is one
horizontal line across that map. The width rule looks along the line for the dark trough at the
row's speed and measures how wide it is.

The panel's frame carries tick marks, short black lines drawn inward from the edge. At 69.5 N the
row lies 0.5 deg inside the top frame, close enough to cross the tick at -10 m/s, 1 m/s from the
row's own speed. The tick is far darker (gray 32) than the real signal there (166 to 169), so the
rule takes it for a very deep, very narrow trough. The result is a width of 1.6 m/s and an error of
3.9 m/s, which is the navigation error alone. The row would then be the most confident wind in the
table only because it sits on a drawn line. The old rule happened to step over the tick. The new one
follows the signal down into it.

The rule itself is right. The fault is in what it is given: rendered pixels, which mix the data
with the figure's drawing. Rows within a tick's length of the frame (15.5, 16.0, 69.0, 69.5 N) can
be touched the same way.

## 2. Decision needed

The coding agent offers:
- (a) no row within the long tick's length of the frame, measured from the panel's own ticks;
- (b) give the function only the part of each row clear of the ticks, found from the vector drawing;
- (c) leave the 3.9 m/s row.

**(c) is wrong:** it keeps a value that comes from the drawing, not from the data.

**A fourth option, and my recommendation: (d) read the map's values from its vector cells, not
from rendered pixels.** §11d records that the figure is drawn as vector gray cells. The ticks are
separate stroke objects, so reading each cell's fill directly leaves out the ticks, the frame and
any antialiased edge by construction. This is §3 tool 2's rule already: a vector figure is read
from its drawing, exactly. It is general (any vector map read by any source, nothing named) and
keeps the rows near the frame wherever their data allow.
- If the cells turn out not to be separable from the drawing, **(a)** as the fallback. It is general,
  set by each panel's own ticks.
- In either case, every row is remade by the same rule and every changed row is reported, as before.

## 3. Message for the coding agent

> Widths stop reviewed (reports/REVIEW_24_widths_stop.md). Author's ruling: [ruling]. If (d): read
> Fig. 14b's correlation values from the fill of its vector gray cells, not from the rendered page,
> so that the frame, ticks and labels are never part of a row's signal. Put this in the general
> figures tools as a reading of a vector map, not in Sayanagi's ingest. If the cells cannot be
> separated from the drawing, use (a): no row where the row's latitude is within the long tick's
> length of the panel's frame, measured from the panel's own ticks. Remake every row by the general
> width rule, report every row that changed against REPORT_24_widths, and redraw the overlay.
> Then rerun the step's acceptance script's check 8. Report with Step 3, as before.
