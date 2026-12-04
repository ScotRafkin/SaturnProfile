# REVIEW 24, Step 1: the figures read

Reviewing agent, 4 December 2026. On `reports/REPORT_24_step1.md` (12602 bytes) and
`reports/step24_1/`. **Recommended for acceptance: 6 of 6, acceptance 3 included.** Four small
points need the author's word (§2); none holds Step 2.

## 1. Acceptance 3: the reviewer's spot check

Ten points per dataset, read from the PDFs in my workspace before any extraction existed (sealed
4 December, `claude/SPOTCHECK_24_reviewer_readings_SEALED.md` in the project), compared with the
coding agent's readings files. Pass: within the reading error, the two readers' errors combined
for the raster.

| Dataset | Points | Largest difference | Reading error | Result |
|---|---|---|---|---|
| Schinder Fig. 1 | 10 | 0.05 K (Rev 123E, 300 mbar) | 0.1 K | pass |
| Sinclair Fig. 8 | 10 | 0.008 K | 0.05 K | pass |
| Fletcher Fig. 4 | 10 | 0.005 K; each in the same key cell | 0.05 K | pass |
| Sylvestre Fig. 7 | 5 of 10 | 0.13 K and 0.2 deg (1 hPa, 70 N) | 0.12 K by one reader, 0.14 K combined | pass |
| Sayanagi Fig. 15a | 10 | 0.09 m/s | 0.35 m/s | pass |
| Schinder's bars | 6 | 0.01 K | 0.1 K | pass |

- **Sylvestre:** my other five points are at 0.1 and 0.01 hPa, which ruling J left out; they are not
  compared. The five at 10 and 1 hPa pass.
- **Fletcher at 330 mbar, 16 N, the cell at `Ls` 1.6:** two discs, 97.10 and 97.80 K; mine is the
  second. One of the report's duplicates (§2 item 3).
- **Guerlet, a check only:** at 1 hPa the 140 K crossings agree with mine to 0.2 deg. At 10 hPa
  one 110 K crossing agrees (12.6 S against my 12.45 S) and the other does not (10.6 S against my
  9.05 S). The contour runs nearly flat there, so a small difference in where the isobar falls
  moves the crossing by degrees. That is the reason the squares are the rows (ruling B); no table
  depends on it.
- **My withdrawn Sinclair error column** (REVIEW_24_step0) is not compared; the report reads the
  capped bars, 0.44 to 1.10 K, as ruled.

## 2. The report's §6, with recommendations

1. **`layer_thickness_ln_p`:** accept the name. One width per printed level, in the property file.
2. **Level keys that are not integers (145.1, 2.1 mbar):** accept the change in Step 3. The gradient
   reader takes the level as a number and matches it to the table's pressures within a stated
   tolerance; `voyager_fit_4` reads the same.
3. **Sinclair's gray bands:** left out, as done. The source says it has little confidence there;
   reading rule 3 in spirit, and REVIEW_24_step0 recommended it.
4. **Sinclair's widths, solid or dotted curves:** solid (low emission angle), 1.35 and 2.29 in
   `ln p`, with the dotted 1.61 and 2.36 in a comment as the range. The difference is 0.07 to 0.26
   in `ln p` on widths of 1.3 to 2.3; the row's averaging hardly moves. A comment.
5. **Fletcher's duplicates:** accept the proposal: each place averaged into one row at 1.0 K, 238
   rows. 36 of 274 rows are second or third discs of the same place and cell, median spread 0.64 K.
   Averaging counts them once whether the two resolutions share spectra or not; keeping 1.0 K, not
   1.0 K over the root of the count, keeps it honest if they do.
6. **Fletcher's window:** cells 54 to 65, `Ls` 0.34 to 15.32. As ruled. Cell 65 is empty.
7. **Sayanagi's bridges:** a vertex step over three times the median step, a constant in the
   module with its basis in a comment. Accept. 15 stretches, 81 rows. The table is planetographic
   on his ellipsoid, as the Voyager cloud table is.
8. **Sylvestre's caps:** the four short halves are model curves taken for caps; each row carries the
   other, sound half or the panel's median. No row affected. The level range uses one molar mass
   and g = 10.4 m/s2 for every latitude; at 25 to 80 N the true g varies by about 15 percent, which
   moves a half range of 0.13 to 0.17 in `ln p` by about 0.02. A comment.
9. **Fletcher 2007 Fig. 1** is a one-bit scan; the contour count read by eye is a module constant
   per level. Accept, with the range of §3 of the report as the uncertainty.
10. **Revs 125E and 125I's errors** are written in Step 2, as ruled. Accept.
11. **The two remaining moves** (`hydrostatic_height` and stage two; the local fit) in Steps 2 and
    3, where their acceptance tests them. Accept.

## 3. Comments

- **Sinclair's Fig. 8 and Fig. 9 differ by 0.14 K at the equator in 2010.** Both readings are right;
  the paper's two figures differ. The rows come from Fig. 8. Under materiality.
- **Sayanagi's -12 ± 3.8 m/s at 32.6 N** against the curve's -15.0: the curve is steep there, 0.1 deg
  of latitude apart. Inside the stated error.
- **The changed pass conditions** (report §2) were the coding agent's first wording, not the
  specification's, and were declared. No reading changed. Accepted.
- **STATE.md's SPEC_24 header** is the reviewing agent's to keep; it is brought up to date with this
  review.

## 4. What proceeds

On the author's word on §2 items 1, 2, 4 and 5, Step 1 is accepted and Step 2 has the go: the three
profiles reduced under Schinder's assumptions undone, `data_static/harmonics/schinder2011.toml`, the
`schinder2011` refractivity set, the base run on Rev 123E, the two target runs, the closure runs,
`prefix` optional, and the moves of item 11 that Step 2 needs.
