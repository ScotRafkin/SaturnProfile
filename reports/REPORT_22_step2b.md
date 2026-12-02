# REPORT 22, Step 2b. The steps at the wind nodes, and the smallest continuous reading of the shear

Coding agent, 2 December 2026. Specification: `docs/specs/SPEC_22_Blended_Product.md` v0.8, section 3b, Step 2b.
Review acted on: `reports/REVIEW_22_step2.md` sections 4, 5 and 7. Scripts: `tests/step22_2b/locate_steps.py`,
`size_change.py`. Logs: `reports/step22_2b/steps.log`, `size_change.log` (ignored by git).

**The steps sit at the wind file's nodes and nowhere else. SPEC_07's second interpolant is not in the code, so no
run was made; the smallest change is stated in section 3 and I stop there, as item 2 directs.** No module was
changed and nothing was run but two scripts that read files. The Step 2 commit is made and pushed (section 5).

- **Item 1, confirmed:** at 3.0 S the transferred change steps by up to 2.25 K at a node and by at most 0.015 K
  between levels inside a layer; at 31.2 S, 0.62 K and 0.008 K.
- **Item 2:** decision L2 is on the branch `spec07-l2-parked`, 41 commits behind `main`, not in `main`.
- **The smallest change, sized from the files, not run:** the wind at its nodes would move by at most 0.33 m/s and
  the layer means by a predicted 0.093 K at most (3.0 S, 10 mbar), against the 0.1 K closure bound.
- **Item 3 is not reported:** it needs the run.

## 1. Item 1: where the steps are

`D` is delivered `T` minus the derived reference's `T` at the run's levels (603 levels, 8 points per layer). The
wind file has 141 pressure nodes, uniform at 0.11513 in `ln p`. The change in `D` between adjacent levels, 1 mbar
to 1.3 bar:

| Run, planetographic (planetocentric) | Pairs touching a node: largest step, K | Pairs inside a layer: largest step, K | Pairs inside a layer over 0.05 K |
|---|---|---|---|
| 3.0 S (2.4 S) | 2.246 | 0.0148 | 0 of 372 |
| 31.2 S (26.1 S) | 0.617 | 0.0081 | 0 of 372 |
| 74.2 S (71.1 S) | 0.938 | 0.0064 | 0 of 372 |
| 36.3 N (30.8 N), the reference's own latitude | 0.004 | 0.0006 | 0 of 372 |

By band at the two latitudes the specification names (largest step at a node; largest inside a layer), K:

| Band | 3.0 S | 31.2 S |
|---|---|---|
| 1 to 3 mbar | 0.972; 0.0053 | 0.521; 0.0009 |
| 3 to 30 mbar | 2.246; 0.0079 | 0.617; 0.0020 |
| 30 to 300 mbar | 0.364; 0.0027 | 0.455; 0.0018 |
| 300 mbar to 1.3 bar | 0.249; 0.0148 | 0.440; 0.0081 |

- **One thing about the counting.** The derived reference's levels sit on the wind grid's nodes (77 of the 603
  levels are within 0.001 in `ln p` of a node). A level at a node falls to one side of it or the other by its
  produced pressure, so the step lies between that level and one neighbor. Counted by produced pressure alone, 3
  pairs at 3.0 S look like steps inside a layer (largest 1.62 K at 8.98 mbar); each has a level at a node. The
  tables count a pair as touching a node when either of its levels is at one.
- The twelve largest steps at each latitude are all at nodes (`steps.log`).

## 2. Item 2: the second interpolant is not in the code

- `src/casspian/lib/windfield.py` on `main` reads by decision L only: linear in latitude and in `ln p`, its shear
  constant in each cell.
- Decision L2 (PCHIP in latitude, then in `ln p`) is at `89e3e6d` on `spec07-l2-parked`, which left `main` at
  `a238306` on 3 October; `main` is 41 commits on. It touches 7 modules of `src/` (`lib/windfield.py`, `lib/kernel.py`,
  `refrac/anchor.py`, `tools/wind/shear.py` and three figure modules). SPEC_07 closed it "not adopted" (section 9
  there).
- For the record, SPEC_07's closure already describes this effect: decision L "off by up to 4.4 K, alternating
  level to level" against its dense reference, where L2 was within 0.15 K.
- I did not bring the branch's module into the working tree to make the run. That is a change to the forward
  model's reading, and item 2 says to state the change and stop.

## 3. The smallest change that reads the shear as linear between layer midpoints

**The reading.** With `x = ln p`, the file's nodes `x_k` and spacing `h`:

- the shear at each layer's midpoint is the file's secant, `s_k = (u_(k+1) - u_k) / h`;
- between midpoints the shear is linear in `x`; in the half layers at the two ends it is constant;
- the wind is the integral of that shear from the file's reference level, where the file's value is kept.

The wind is then continuous with a continuous shear, piecewise quadratic in `ln p`. Latitude is read as now.

**Where.** `lib/windfield.py` only: `wind_at` and `wind_derivatives` (and `_cell`, which would carry the
neighboring layers). Every reader takes the wind through `WindField` (the transfer, the section, the shear tool,
one figure), and the kernel's quadrature is exact for cubics, so no other module needs a change for the value. The
anchor's wind at the reference level is unchanged, because the integral starts there. The fit follows by itself,
since its rows are made by forward runs.

**What it does not do: return the file's values at the nodes.** Over layer `k` the wind's increment is
`h s_k + h (s_(k-1) - 2 s_k + s_(k+1)) / 8`. So:

| Consequence | Size, from the files |
|---|---|
| The wind at a node departs from the file's by an eighth of the local jump in shear times `h`; it does not accumulate | largest 0.33 m/s (3.5 N planetocentric, 20 mbar); RMS 0.02 to 0.04 m/s; by band 0.15, 0.16, 0.33, 0.11 m/s (0.2 to 1, 1 to 10, 10 to 100, 100 to 1300 mbar) |
| A layer's mean of `D` departs by an eighth of the second difference of the layers' values | predicted largest: 3.0 S 0.093 K at 10 mbar; 31.2 S 0.015 K; 74.2 S 0.022 K; 36.3 N 0.000 K; no layer over 0.1 K of 63 at any latitude |
| The step between delivered levels becomes a ramp | not measured; needs the run |

- **The layer means are a prediction, not a measurement.** It is made from the staircase of the present runs and
  assumes the transferred change stays proportional to the shear at the level. The closure bound is 0.1 K and the
  prediction at 3.0 S is 0.093 K, so whether the fit stands as fitted is close at one layer and is for the run to
  say.
- **The margin between delivered levels is not predicted.** Inside a layer the slope would vary linearly between
  the neighboring layers' mean slopes, so a layer that is just inside the adiabat on its mean (the least stable is
  0.0009 inside) can still have level pairs over it by a small amount. Its size needs the run.
- **Registered products.** Any registered run under a wind with vertical shear would change in value, as under
  SPEC_07. Whether the reading is selected by the run or replaces decision L with a sweep is for the specification.
- **A reading that keeps the node values** (a quadratic or cubic through the nodes, as L2) is a larger change and
  is not sized here.

## 4. Item 3

Not reported: the largest step, the margin between delivered levels, the layer means against the present product
and the tabulation tests at 2 against 1, 4 against 2 and 8 against 4 all need the run of item 2.

## 5. Done under REVIEW_22_step2 section 5

- **Committed and pushed to `main`:** `77193a6`, SPEC_22 Steps 0 to 2: the code and tests, SPEC_22 v0.8, the
  reports, reviews and figures, `fits/voyager_fit_3/voyager_fit_3.toml` with its wind and level file,
  `voyager_fit_2`'s wind as Step 1 ran it once more (equal in value) with its level file, and the swap's wind and
  level file. `d0f044c`: `STATE.md` with the hash in the step rows.
- **Not committed:** the derived references, the work directories, every product and comparison run directory and
  section. Three files under `docs/` that I did not write show as modified and two as new; I left them.
- **Comparison runs:** none kept in git. They are still on disk under `forward/step22_2_*` and
  `sections/step22_2_fit2`; I have not deleted them.
- **The stability figure** to 0.2 mbar: not remade now; it will be when the acceptance script next runs.

## 6. For the review

1. Is the reading of section 3 the one to build and run, in `lib/windfield.py`, selected how?
2. Or is the parked L2 to be brought forward instead, which keeps the node values?
3. May the comparison run directories on disk be deleted?
