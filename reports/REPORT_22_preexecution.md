# REPORT 22, pre-execution: the blended product

SPEC_22 v0.2, Step 0, before anything is built. 12 November 2026. For the author and the reviewing agent.
`main` is at `a6ecefd`, pushed. No module of the model or the fit has changed. Every number here comes
from `voyager_fit_2` (hypothesis 4) linearized once at its final state, by two read-only scripts under
`tests/step22_0/`; their output is `reports/step22_0/sizing.log` and `sizing.json`. Figures:
`reports/figures/step22_0_reference_and_C.png` and `step22_0_subgrid.png`.

Latitudes are planetographic with planetocentric in parentheses. Bands: "to 1 mbar" is 1 mbar to 1.3 bar,
"to 0.2 mbar" is the whole of Lindal's profile.

**In short.**
- **The smoothing is small, as expected:** at most 0.20 K to 1 mbar and 0.35 K to 0.2 mbar, against the
  1 K scale (§3). Lindal's table is coarser than the wind grid above 100 mbar, so there is little to remove.
- **`C(p)` is not under 1 K everywhere.** It is within 1.0 K from 1.3 bar to 100 mbar, reaches 1.8 K
  between 100 and 10 mbar, 2.7 K between 10 and 1 mbar and 2.8 K above. Everywhere it is under half of its
  own posterior sd (§2). Reported, not chased.
- **The equivalence of SPEC_22 §1 item 1 holds only for a flat prior on `C`, and then to about 0.5 K, not
  to closure precision** (§2.2). Two separate causes, both measured:
  - a per-layer prior of physical breadth (52 K) is not broad: it moves `C` by 1.1 K and the wind by 9 m/s;
  - the fit's shared term sits on each target's own delivered pressures, which differ from the isobars'
    labels by up to 4.5e-3 in `ln p`.
- **Proposed:** the conserving smoothing; `C` kept integrated out of the solve and read off afterwards, so
  the wind is hypothesis 4 exactly; `C` delivered to a run through a derived reference file, with no change
  to the forward model (§5).
- **The hypothesis 4 runs on disk are stale,** all twelve (§1.2). Their rebuild is a Step 1 deliverable.
- **Nothing blocks.** §7 lists six points for a ruling.

## 1. The final state, and what is on disk

### 1.1 How the final state was obtained

`reports/step21_1/resume.pkl` predates the layer averaging, so the state was recovered from the committed
wind file. The stored wind is `u_ref + A c Xᵀ` (latitude functions times integrated `ln p` functions), so the
coefficients follow by least squares (`tests/step22_0/linearize_h4.py`). The reviewing agent set three
conditions.

| Condition | Measured | Bound | Result |
|---|---|---|---|
| 1. The projected state reproduces the stored wind | 1.8e-12 m/s on the base wind's levels; 2.2e-12 on the levels above 1 Pa; the basis full rank (73 of 73, 21 of 21) | round-off | met |
| 2. Delivered T matches hypothesis 4's runs | 0.12, 0.23, 0.75 K at 31.2 S, 74.2 S, 3.0 S, to 1 mbar | about 0.1 K | not testable: the runs are stale (§1.2) |
| 3. The IRIS 110 mbar systematic term is the final fit's | 0.0513809 per radian, from the wind file's record; the group's ratio 1.12 | ratio about 1.12 | met |

In place of condition 2, accepted by the reviewing agent with the author's go:
- the solve at the projected state moves layer-mean delivered T by at most 0.0075 K (tolerance 0.1 K);
- the cost's parts are the refit's final pass to four figures (prior 14.37, shared anchor 1.753, 31.2 S 13.62,
  74.2 S 13.14, 3.0 S 21.2);
- every group's ratio is the refit's (0.20, 0.19, 0.33; IRIS 1.12, 0.61, 0.28; all 0.21).

Huber's weights are used as they stand at the projected state: 1 row of 555 downweighted, at 3.0 S, weight
0.963. The stability constraint is active nowhere.

### 1.2 The stale runs under `forward/`

All twelve hypothesis 4 runs on disk were made on 10 November with the wind as it stood before the layer
averaging. Their input winds differ from the committed `voyager_fit_2_wind.nc` by up to 141 m/s.

| Runs | Wind made | Product made |
|---|---|---|
| `lindal_voyager_fit_2`, `_74s`, `_03s` | 10 November, 15:55 to 15:58 UTC | 15:56 to 15:58 |
| the nine `voyager*_to_*_h4` matrix runs | 10 November, 15:59 to 16:13 UTC | 16:00 to 16:14 |

- Their outputs and input winds are ignored by git, so the clean rebuild at `0226110` did not touch them.
- The three Lindal-referenced runs differ from runs at the committed wind by exactly the refit's own change
  (`reports/step21_1/run_refit.log`): 0.12, 0.23 and 0.75 K to 1 mbar.
- The `step21_1_*` figures under `reports/figures/` are dated 10 November, 08:08 to 14:19 local. I have not
  checked which wind they show.
- Step 1's acceptance 1 and 7 need the full-resolution single-anchor runs of hypothesis 4, so the rebuild
  comes first there.

### 1.3 The swap fit's wind

`fits/voyager_fit_2/voyager_fit_2_reference_31s_wind.nc` should not be committed as it is. It was written at
`a24b2f1` with uncommitted changes, and the control hash it records is that of the control file with CRLF line
endings; the committed file's hash differs (content equal, the pitfall of handoff §5). Acceptance 4 will
refit the swap in Step 1; commit the wind it writes then.

## 2. The common level `C(p)`

### 2.1 Its size

The fit's radio rows are `y - h = ε - W e`, with `e(p)` the reference's error in `ln T` (stated error and
representativeness) and `W` the layer means. `C = -e` is the offset that takes the reference to the zonal mean.
Its posterior mean given the final residuals is `C(q) = Σ(q, labels) Wᵀ S⁻¹ d`, with `S` and `d` the final
solve's, and its variance `Σ(q, q) - G S⁻¹ Gᵀ`. No new fit is needed. The shared term rebuilt in the script
equals the fit's own exactly (difference 0).

| Level (mbar) | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 |
|---|---|---|---|---|---|---|---|
| `C` (K) | -0.71 | -0.08 | +1.04 | +0.31 | +1.03 | -1.74 | -2.77 |
| posterior sd (K) | 1.92 | 1.73 | 2.06 | 3.54 | 5.23 | 11.97 | 13.49 |
| prior sd, the reference's error (K) | 2.80 | 2.46 | 2.73 | 3.80 | 5.77 | 15.92 | 17.30 |

By layer of the forward wind grid (75 layers of 0.115 in `ln p`; the table by layer is in `sizing.json`):

| Band | RMS of `C` (K) | Largest (K) | Posterior sd (K) |
|---|---|---|---|
| 1.3 bar to 100 mbar | 0.54 | 1.00 | 1.70 to 2.35 |
| 100 to 10 mbar | 0.82 | 1.83 | 2.10 to 4.99 |
| 10 to 1 mbar | 1.54 | 2.69 | 5.21 to 11.55 |
| 1 to 0.2 mbar | 2.19 | 2.80 | 11.74 to 13.53 |

- **Against the 1 K expectation:** 28 of 75 layers exceed 1 K, 15 of them at 1 mbar or deeper, the deepest at
  15 mbar. Below 100 mbar no layer exceeds 1.00 K.
- **Against its own error:** `|C|` is at most 0.50 of its posterior sd in any layer. The data lower the
  reference's error by about a quarter (2.80 to 1.92 K at 730 mbar; 15.9 to 12.0 K at 1 mbar).
- **Sign:** the zonal mean is cooler than Lindal's profile near 730 mbar and above 3 mbar, warmer near 110
  and 10 mbar.

### 2.2 Whether the wind moves: the equivalence, shown

The same linearization was solved with `C` in the state: one free value per layer, prior `b² I`, the
reference as one row per layer with its own layer-averaged error, the targets keeping only their own errors.

| `b` (ln T) | `b` at 130 K | Wind, largest change (m/s) | `C`, largest change from §2.1 (K) | `C(b)` minus `C(b/2)`, largest (K) |
|---|---|---|---|---|
| 0.1 | 13 K | 18.1 | 2.30 | 0.40 |
| 0.2 | 26 K | 14.7 | 1.82 | 0.61 |
| 0.4 | 52 K | 9.4 | 1.06 | 0.87 |
| 0.8 | 104 K | 6.0 | 0.55 | 0.56 |
| 1.6 | 208 K | 4.7 | 0.52 | 0.20 |
| 3.2 | 416 K | 4.4 | 0.58 | 0.056 |
| 6.4 | 832 K | 4.3 | 0.59 | 0.014 |
| 25.6 | flat | 4.28 | 0.60 | 0.0009 |

Two findings.

1. **A per-layer prior must be flat, not merely broad.** The reference's error is correlated over several
   layers, so its layer covariance has a largest eigenvalue of 0.107 in `(ln T)²` (root 0.33, about 43 K at
   130 K). An independent prior per layer is broad only where `b²` is far above that. The spec's test
   (halving or doubling changes `C` by under 0.1 K) is first met between `b` = 1.6 and 3.2, a number with no
   physical meaning. At 52 K the prior pulls `C` toward zero by up to 1.06 K and the wind moves 9.4 m/s.
2. **In the flat limit a difference remains.** It is the fit's own discretization, not the prior:
   - The shared term is built on each target's delivered pressures; a per-layer `C` is built on the isobars'
     labels. They differ by up to 4.5e-3 in `ln p` (at 3.0 S near 10 mbar; under 1e-3 elsewhere), and the two
     covariances by at most 0.6 percent.
   - With the fit's shared term replaced by the per-layer one, the solve agrees with `C` in the state to
     1.9e-3 m/s. So this accounts for the whole difference.

| Flat `C` in the state against the present solve | To 1 mbar | To 0.2 mbar | Bound |
|---|---|---|---|
| Wind, largest change (m/s) | 0.99 | 1.67 | closure precision; 5 percent at probe levels |
| `C` by layer, largest change (K) | 0.22 | 0.60 | 1 K |
| Delivered layer-mean T, shear and `C` together (K) | not split | 0.45 to 0.48 at the three targets | 0.1 K closure; 1 K materiality |

The largest wind change anywhere is 4.28 m/s, at 3.0 deg planetocentric and 0.010 mbar, above every
observation.

**Reading.** To linear order the present fit is the flat-prior limit of `C` in the state, within materiality
(0.5 K, 1.7 m/s) but not within the 0.1 K closure precision that Step 1 deliverable 1 sets for "the wind is
still hypothesis 4". Why a 0.6 percent change in one covariance term moves delivered T by 0.5 K is not
explained here; I have not looked further.

## 3. The smoothing, and each anchor's sub-grid departure

### 3.1 Lindal's sampling, and how his profile is interpolated

His kind T has 66 levels. Against the grid's 0.115 in `ln p`:

| Band | Intervals | Spacing in `ln p` |
|---|---|---|
| 1.3 bar to 100 mbar | 36 | 0.031 to 0.138, median 0.046 |
| 100 to 10 mbar | 12 | 0.138 to 0.230, median 0.184 |
| 10 to 0.2 mbar | 17 | 0.230 |

- Above 100 mbar his table is coarser than the wind grid, one row for every two layers above 10 mbar. He has no
  sub-grid content there; the smoothing only rounds the corners of the interpolation.
- **In the fit,** a profile between its rows is `ln T` linear in `ln p` (`radio.layer_mean`, applied to
  `ln T`); the stability constraint and the prior take it the same way.
- **In a forward run,** there is no interpolation between rows. The run carries refractivity on the anchor's
  own 66 levels and integrates layer masses with the density log-linear in geopotential (`hydrostatic.layer_mass`).

### 3.2 Each anchor's sub-grid departure

The profile on its own levels minus the conserving reconstruction of its layer means (§5 item 4), K: RMS, with
the largest in parentheses. `σ_rep` at the same levels is 0.5 to 1.6 K, 1.6 to 5, 5 to 15, and 15.

| Anchor | Levels | 1.3 bar to 100 mbar | 100 to 10 mbar | 10 to 1 mbar | 1 to 0.2 mbar |
|---|---|---|---|---|---|
| 36.3 N (30.8 N), Lindal | 66 | 0.02 (0.06) | 0.02 (0.12) | 0.05 (0.20) | 0.07 (0.35) |
| 31.2 S (26.1 S), Voyager 2 egress | 392 | 0.13 (0.84) | 0.10 (0.45) | 0.14 (0.90) | 0.29 (1.41) |
| 74.2 S (71.1 S), Voyager 1 ingress | 385 | 0.09 (0.53) | 0.05 (0.19) | 0.06 (0.36) | 0.09 (0.34) |
| 3.0 S (2.4 S), Voyager 1 egress | 345 | 0.06 (0.22) | 0.09 (0.34) | 0.07 (0.25) | 0.23 (0.99) |

The sub-grid part of the spread (SPEC_22 §1 item 5) is 0.3 K RMS or less in every decade for every anchor,
an order of magnitude under `σ_rep` above 100 mbar.

### 3.3 The product against the full-resolution delivered profile

To first order the transfer is additive in `ln T` on the isobars' labels, so the product differs from the
full-resolution delivery of hypothesis 4 by the smoothing's change of the reference plus `C`, both carried
to the target. The same to 0.03 K at all four latitudes, since both parts are the reference's:

| Level (mbar) | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 |
|---|---|---|---|---|---|---|---|
| smoothing (K) | -0.01 | +0.02 to +0.03 | 0.00 | +0.06 | +0.12 to +0.13 | +0.02 | -0.27 to -0.29 |
| `C` (K) | -0.68 to -0.71 | -0.08 | +0.99 to +1.02 | +0.26 to +0.28 | +1.03 to +1.13 | -1.61 to -1.74 | -2.39 to -2.48 |
| sum (K) | -0.70 to -0.72 | -0.05 | +0.99 to +1.02 | +0.32 to +0.34 | +1.15 to +1.25 | -1.59 to -1.72 | -2.66 to -2.77 |

| Largest over the delivered levels (K) | 36.3 N | 31.2 S | 74.2 S | 3.0 S |
|---|---|---|---|---|
| smoothing alone, to 1 mbar | 0.20 | 0.19 | 0.20 | 0.18 |
| smoothing alone, to 0.2 mbar | 0.35 | 0.33 | 0.34 | 0.34 |
| `C` alone, to 1 mbar | 2.71 | 2.64 | 2.69 | 2.48 |
| `C` alone, to 0.2 mbar | 2.85 | 2.74 | 2.81 | 2.69 |
| sum, to 1 mbar (RMS) | 2.85 (0.91) | 2.77 (0.88) | 2.81 (0.90) | 2.62 (0.86) |
| sum, to 0.2 mbar | 2.94 | 2.83 | 2.89 | 2.88 |

These are first-order figures from the existing solution; Step 1's runs give the exact ones. The second-order
part is in §4 item 9.

## 4. Stated

8. **No IRIS row sees `C`.** An IRIS row is `H x` plus the wind's own term, with `T` IRIS's own fitted value
   at the row (`gradient._operator`, `level.temperature_K`); the balance weight is computed with `T = 1` and
   divided by that. No reference temperature enters. From reading the code, and consistent with §2.2, where
   the IRIS rows carry no `C` column.
9. **The transfer is additive in `T`, not `ln T`, so additivity in `ln T` is approximate.** The balance moves
   `T` along an isobar by an amount that does not depend on `T`. An offset `C` in `ln T` at the reference
   arrives as `C · T_reference / T_delivered`; the departure from additive in `ln T` is `C` times the
   transfer's own change in `T`.

   | Target | Transfer's largest change in T (K) | Departure, largest to 1 mbar (K) |
   |---|---|---|
   | 31.2 S (26.1 S) | 4.1 | 0.08 |
   | 74.2 S (71.1 S) | 9.0 | 0.18 |
   | 3.0 S (2.4 S) | 11.6 | 0.22 |

   Under materiality, over the 0.1 K of acceptance 2. A forward run carries `C` exactly, so only the fit's
   linear rows are affected: `C`'s columns should carry the factor `T_reference / T_delivered` (§5 item 5).
10. **`σ_rep`'s vertical correlation as implemented** is Matérn 3/2 over 0.5 in `ln p` (half a scale height),
    the control file's `[representativeness]`, applied in `radio.layer_block` to each target on its delivered
    pressures and to the reference on the isobars' labels. Its amplitude is 0.5 K `(1 bar / p)^0.5`, capped at
    15 K; the cap is reached at 1.1 mbar and above. The radio's own error has the same form and length.
11. **Each anchor's measurement error as the fit reads it** (K), from kind T's uncertainty column for the
    Voyager profiles and from `lindal_temperature_uncertainty.csv` for Lindal (`radio.read_profile`):

    | Level (mbar) | 730 | 290 | 110 | 30 | 10 | 1 | 0.3 |
    |---|---|---|---|---|---|---|---|
    | 36.3 N (30.8 N) | 2.73 | 2.28 | 2.27 | 2.47 | 2.88 | 5.35 | 8.62 |
    | 31.2 S (26.1 S) | 2.73 | 2.29 | 2.27 | 2.46 | 2.88 | 5.35 | 8.63 |
    | 74.2 S (71.1 S) | 5.82 | 4.57 | 4.54 | 4.91 | 5.76 | 10.70 | 17.25 |
    | 3.0 S (2.4 S) | 5.46 | 4.57 | 4.54 | 4.91 | 5.76 | 10.70 | 15.02 |
    | `σ_rep` | 0.59 | 0.93 | 1.51 | 2.89 | 5.00 | 15.00 | 15.00 |

    This is the pattern SPEC_21 §1 item 5 describes: Fig. 4 for Lindal and the Voyager 2 egress, twice that for
    Voyager 1, more at depth at 74.2 S. I read the values; I did not re-derive the ingest. Each layer also
    carries the 0.3 K floor.
12. **The linear leave-one-out, with `C` in the state (flat).** Miss is data minus prediction on layer means.

    | Withheld | RMS miss to 1 mbar (K) | Largest (K) | Miss over posterior sd, RMS | With the rows' own error | Wind moves by (m/s) |
    |---|---|---|---|---|---|
    | 36.3 N (30.8 N) | 4.85 | 11.00 | 0.39 | 0.33 | 27 |
    | 31.2 S (26.1 S) | 2.06 | 5.34 | 0.20 | 0.18 | 40 |
    | 74.2 S (71.1 S) | 5.50 | 8.92 | 0.74 | 0.49 | 38 |
    | 3.0 S (2.4 S) | 7.27 | 14.95 | 0.62 | 0.42 | 121 |

    - **No ratio exceeds 1:** the posterior is not overconfident away from data, by these four numbers.
    - **What it needs.** For a target, `solver.leave_out` already serves (it differs from the figures above by
      0.2 to 0.7 K, the discretization of §2.2). Withholding the reference means dropping its rows, which
      needs `C` explicit; the present solver cannot do it. A small addition in Step 1.
    - **3.0 S withheld is within the linear range for this purpose.** The three targets were run forward at
      that state: the forward change at 3.0 S is 8.2 K, and the linear prediction is off by at most 0.82 K
      (RMS 0.27 K); at the other two targets by at most 0.27 K. About a tenth of the miss it measures.
    - **36.3 N withheld was not tested.** It moves the shear's part of delivered T by about 9 K at all three
      targets, as much as the 3.0 S case. If any refit is wanted, this is the candidate.
13. **Nothing blocks.**

## 5. Proposed

4. **The smoothing operator: conserving.** The cubic spline through the cumulative integral of `T` in `ln p`
   at the layers' edges, differentiated. The profile and its slope are continuous and every layer's mean is
   the original's by construction.

   | On the reference | Conserving | Straight lines through layer means |
   |---|---|---|
   | T by level, largest to 1 mbar (K) | 0.20 | 0.36, and 2.4 in the bottom end layer |
   | T by level, largest to 0.2 mbar (K) | 0.35 | 1.05 |
   | Layer means off by (K) | 0 (check's quadrature 3e-4) | 0.64, end layers included |
   | A node's height off by (m) | 0.06 (quadrature) | 28 |

   - The run's gauge and datum isobars, 100 mbar and 1 bar, are nodes of the wind grid, so the radius tie does
     not move.
   - **To rule:** the profile's ends. Lindal's top is a node (0.2 mbar). His bottom, 1298 mbar, is 0.03 in
     `ln p` below the last node (1259 mbar), so one part layer is left. I propose it keeps its full-resolution
     values.
   - **To rule:** the levels the smoothed reference is tabulated on. A forward run works on the anchor's own
     levels (§3.1). I propose the wind grid's nodes and layer midpoints.
5. **How `C` enters: integrated out, as now, and read off after the solve.** The present shared term is the
   flat-prior limit (§2.2), and a flat prior is what the 0.1 K test of the spec requires.
   - **Option A, proposed.** Leave the solve as it is. After the final solve, compute `C(p)` by layer with its
     posterior covariance from the same factors (§2.1's formula). The wind is hypothesis 4 exactly; no
     breadth key; no change to `R`.
   - **Option B.** Put `C` in the state as columns with a per-layer prior. The breadth must be 3.2 in `ln T`
     or more, and the reference's term moves to the isobars' labels. The wind moves by up to 1.7 m/s and
     delivered T by up to 0.48 K, so hypothesis 4 must be iterated again and is no longer the committed wind
     to closure precision.
   - Either way, `C`'s effect on a target row is `T_reference / T_delivered` times `C`, not `C` (§4 item 9).
6. **How a run receives `C`.** A forward run takes its anchor as a kind N file. So:
   - The fit writes `C(p)` by layer with its posterior sd beside the wind, in a file of its own
     (`fits/<name>/<name>_level.nc`), with the reference's name and the hashes of its inputs. The kind W
     schema is not touched.
   - A product reference is built from it: the reference smoothed (item 4) times `exp(C)`, as kind T on the
     grid's levels, then through the existing reduction to kind N. The product's runs name that file under
     `[[anchors]]`. The forward model delivers hydrostatic heights and density from it as from any anchor.
   - No change to the forward model and no new run key. One new key in the fit's control, the level file's
     name; one small tool, or a mode of `casspian-wind-fit`, to write the product reference.
   - Lindal's registered files are not touched. The section tool reads the same derived reference.
   - **Not established:** that the reduction accepts a kind T on levels other than a source's own. To be
     checked first in Step 1.
7. **The stability constraint.** It now compares each delivered layer's excess with the anchor's own in the
   same layer, the anchor at full resolution. Proposed: the comparison is with the product's source, the
   smoothed reference with `C`.
   - At the present solution no layer of the reference is superadiabatic at full resolution, smoothed, or
     smoothed with `C`. The smallest margin `κ - d ln T / d ln p` is 0.0171, 0.0168 and 0.0110, at 841 mbar.
   - `C` is free per layer, and its slope between neighboring layers reaches 0.065 (0.030 below 100 mbar),
     against the constraint's `σ` of 0.005. So `C` can take a third of the margin, and nothing holds it.
   - Under option A, `C` is not in the solve, so the constraint cannot act on it: the source with `C` is
     checked after the solve and a superadiabatic layer is reported. Under option B, the source's own layers
     enter as rows.

## 6. What Step 0 says about Step 1

SPEC_22 expects that `C` and the smoothing each move the mean by under about 1 K everywhere, and that Step 1
is then a short build.

- The smoothing meets it: 0.20 K to 1 mbar, 0.35 K to 0.2 mbar.
- `C` meets it below 100 mbar (1.00 K) and not above: 1.83 K to 10 mbar, 2.69 K to 1 mbar, 2.80 K to
  0.2 mbar, each under half its posterior sd.

Whether that changes Step 1 is the author's ruling.

## 7. For a ruling

1. `C` above 100 mbar is 1.8 to 2.8 K, under half its sd. Does Step 1 go ahead as a short build?
2. `C` integrated out and read off (option A, proposed) or in the state with a flat prior (option B)?
3. The equivalence holds to 0.5 K and 1.7 m/s, not to closure precision (§2.2). Under option A this does not
   arise. Is the 0.6 percent sensitivity to be looked into?
4. The conserving smoothing, the bottom part layer kept at full resolution, the smoothed reference on nodes
   and midpoints (§5 item 4).
5. `C` in a level file beside the wind and a derived kind N reference, with no change to the forward model
   (§5 item 6).
6. The stability comparison against the smoothed reference with `C`, checked after the solve under option A
   (§5 item 7).

Also for Step 1: the twelve stale runs rebuilt first (§1.2); the swap fit's wind committed only as Step 1
rewrites it (§1.3); a leave-out of the reference added to the solver (§4 item 12).

## 8. Files

- `tests/step22_0/linearize_h4.py`: the state from the committed wind, one linearization, the three conditions.
- `tests/step22_0/size_step22_0.py`: every table here (`--linear-range` for the forward test of §4 item 12).
- `tests/step22_0/check_equivalence.py`: the cause of the flat-limit difference in §2.2.
- `reports/step22_0/`: `linearize_h4.log`, `sizing.log`, `sizing.json`, `linearization.pkl` (ignored by git).
- `reports/figures/step22_0_reference_and_C.png`: the reference absolute with both hydrogen adiabats, smoothed,
  and with `C`; the smoothing's effect; `C(p)` with its posterior and prior sd.
- `reports/figures/step22_0_subgrid.png`: each anchor's sub-grid departure against `σ_rep`.
- The runs of the linearizations are under `fits/voyager_fit_2/work_step22_0/` (ignored by git).

Nothing is committed.
