# REVIEW 24, Step 2 stopped: the model's composition for a non-Lindal anchor

Reviewing agent, 4 December 2026. On `reports/REPORT_24_step2.md` (11835 bytes) and
`reports/step24_2/`. **The stop was right.** Checks 1, 2 and 4 pass and are accepted: Lindal's and
Kliore's answers unchanged (219 variables, no difference); the round trip under Schinder's own
assumptions within 0.01 K against 0.1 K; closure inside sigma_T at every level. Checks 3 and 5 wait
on one ruling (§1). Nothing here is acted on until the author rules.

## 1. What stopped it

**The mechanics.** Every run so far rebuilt temperature and pressure with its anchor's own source
composition (Lindal's 94/6, Kliore's 90/10), so the run's composition file always sat on the
anchor's own levels with the source's split. SPEC_24 §4 asks for something new: undo Schinder's
He/H2 = 0.11 and redo with the model's composition. Two checks refuse it, each by design:
- `build_composition` refuses a split that differs from the source's without a way to say so on
  purpose;
- built on Lindal's levels instead, the forward model refuses a composition that is not on the
  anchor's levels, in closure mode by its check and in transfer mode in `transfer.place`.

**What the architecture already says.** SPEC_00 v0.21 made kind C "a field on (level, latitude) for
every use", with one interpolation rule for kinds C and W (decision L). The model's composition is
the model's, not a property of whichever anchor a run uses. The bit-for-bit level check belongs to
closure, where the run must reproduce its source; in transfer it is a leftover of every anchor
having been its own source.

## 2. Recommendation on 5.1

**Option (b), with one model composition file.**
1. **The model's composition is built once,** from Lindal's bundle with his ammonia and his fill rule
   (linear in pressure, extrapolated below the deepest level, zero above the highest), on a
   pressure grid that covers every anchor: 0.01 mbar to 2 bar. H2 and He are uniform and Lindal's ammonia is nonzero only
   below about 830 mbar, so extending the grid upward changes nothing, and downward the ammonia
   follows the fill rule as Lindal's own runs already do below his deepest level. It is
   `voyager_fit_4`'s composition (§11 item 3), now a file a run can name whatever its anchor.
2. **In transfer mode `transfer.place` reads the composition onto the anchor's labels** by decision
   L's rule, as it already does at the target. Closure keeps the bit-for-bit check.
3. **Acceptance:** every existing transfer run made again, equal in every value. Interpolation at a
   file's own levels is exact, so this should hold; it must be shown, not assumed. That replaces the
   full regression for this change.

Not (a): a key whose only purpose is to let a check be passed is the kind SPEC_R1 removes, and it
would build a "model" composition per anchor without Lindal's ammonia. Not (c): it contradicts §4
and the apples-to-apples rule of the brief.

## 3. The question under it: which composition is the model's

The mechanics are the small part. The report's arithmetic gives the size of the large one: undoing
He/H2 = 0.11 and redoing at Lindal's 6 percent helium lowers every Cassini temperature by 3.5
percent, about 5 K at 150 K and 3 K at 90 K, and pressure at a given radius by 6.6 percent. That is
the brief's intent (one composition for every epoch, so the comparison is of the atmosphere), and
ruling 3 chose `voyager_fit_4`'s so the two epochs differ only by their data.

But it makes visible that the nominal helium fraction sets the absolute temperature of the whole
product at the several-kelvin level, above materiality. Lindal's 6 percent sits at the low end of
what has been published since: He/H2 of 0.04 to 0.075 (Achterberg and Flasar 2020), 0.11 (Koskinen
and Guerlet 2018, and the radio team), 0.135 (Conrath and Gautier 2000, the CIRS teams). The Monte
Carlo will vary it, but the delivered mean sits at the nominal.

**Recommendation:** keep `voyager_fit_4`'s composition for SPEC_24, as ruled, so the first
Voyager to Cassini comparison is clean. Record the nominal helium as an open question for the
specification that brings the Monte Carlo: the nominal and its spread chosen together, applied to
every epoch at once, `voyager_fit_4` included. Changing it now for one epoch would put a composition
difference into the very comparison this specification is for.

## 4. The other points of the report's §5

- **5.2 Gravity.** SPEC_24 §4 said the model's field "stays `iess2019.toml`"; that was my error.
  Every forward run, `voyager_fit_4`'s base included, uses `null1981.toml`. Recommend `null1981.toml`
  for the Cassini runs, so the epochs share it, and §4 corrected. The choice moves delivered
  temperature by 0.015 K (0.047 K at most): a comment. A move to Iess et al. (2019) is for both
  epochs together, later.
- **5.3 The base run's form:** the Sanchez-Lavega cloud wind, no shear, dated as Rev 123E (item H).
  Accept. The start does not matter and Step 3 acceptance 6 shows it.
- **5.4:** all accepted as reported. The bars at factor 1 for Revs 125I and 125E are what ruling C
  meant; the missing `value_source` attribute predates this step; `master_table_hash` is lineage.
- **For Step 3, noted now.** The two transfers under the cloud wind with no shear show a stability
  margin of -0.039, twenty times the fit's tolerance, beside an equatorial reference. It is the
  start, not a product, and the fit's stability rows exist for it; but with ruling G's new term and
  risk 3 of the Step 0 report, the margin near the reference is the first thing to watch in Step 3.
- **The `_own` control** returns temperature exactly and pressure at the same radius within 0.009 to
  0.019 percent (4 to 8 m). A comment.

## 5. What proceeds

On the author's ruling on §2 and §3, SPEC_24 goes to v0.4 and Step 2 resumes: the model composition
file, `transfer.place` reading onto the anchor's labels with existing runs shown equal, then checks 3
and 5 as written with `null1981.toml`.
