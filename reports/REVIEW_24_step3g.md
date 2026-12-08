# REVIEW 24, Step 3g: the fix, the product's own tabulation, the refit

Reviewing agent, 8 December 2026. On `reports/REPORT_24_step3g.md` against SPEC_24 v0.16 §11n, with
`reports/step24_3/`: `acceptance.log`, `refit_change.log`, `tilt_size.log`, `fit4_change.log`,
`fit4_unchanged.log`, `product_at_reference.out`, `variants.status`. Nothing is committed.

**Verdict: §11n is done as ruled, both of its checks pass, and the refit passes every bounded
acceptance measured so far. Three rulings are needed: `voyager_fit_4` refitted, the composition
check's refusal for Rev 125I, and the part layer above the first node. One of the agent's choices is
corrected: a key must not change its meaning while old files hold the old one.**

Latitudes planetographic, planetocentric in parentheses.

## 1. The fix and §11n's checks

Accepted.
- `hydrostatic_height` takes `wind_ms` by name with no default. Source reductions pass the source's
  one wind; the derived reference and the fit's anchors pass the fitted wind at each pressure. This is
  the rule as ruled.
- Lindal's, Kliore's and the six radio profiles' files are rebuilt equal: 32 files, 703 variables, no
  difference in value.
- The product at its reference's latitude returns its reference with RMS 0.005 K and largest 0.009 K,
  against 0.2 to 1.9 K before. The log's predicted column (2 to 3 K near 0.1 mbar) is the size of the
  fault removed, and the measured column is zero to the third decimal. That is the right test passing.
- The tilt changes by 0.035 deg at 1.5 N (1.5 N) and 0.017 deg at 40 N, about 1 m in the projection's
  radius. It enters only the recorded projection. Negligible; accepted.

## 2. The agent's three choices

1. **Voyager: only the heights take the fitted wind; the anchor's `r0`, latitude and tilt stay under
   Lindal's wind.** Accepted. `voyager_fit_4` takes its reference as the source states it, and the
   anchor's radius and latitude are the source's measured geometry, so the source's wind is the right
   one there under §11n item 1. The tilt is under 1 m in any case.
2. **The part layer above the first node is left as it was.** I disagree with the reading. §11n item 5
   names the part below because that is where the defect showed, but its principle is one treatment
   over the derived reference. The part above is the same construction at the other end. It touches
   only the product's reference, not the fit's anchors or rows, so it needs no refit: the product is
   remade. Decision 3.
3. **`points_per_layer` in the level file changed its meaning.** Not accepted as it stands. The key
   now means the product's reference's n, but `voyager_fit_4`'s level file still holds the fit's
   anchor's 2 under the old meaning, and `casspian-level-reference` reads it as the new one. Any
   product made from that file would be tabulated at 2 points, which the rule has just shown is not
   enough (1.99 K at 2 against 1 for Cassini). Keeping the key's name follows the lean-key rule, but
   then no file may hold the old meaning: every registered level file is made again under the new one,
   and the key's meaning is written in SPEC_00 at the spec's closure. If `voyager_fit_4` is refitted
   (decision 1) its file is made again anyway; any other registered level file is listed and remade.

## 3. `cassini_fit_1` refitted

Accepted.
- Acceptances 2, 3, 4a, 4b and 5 pass. Closure is 0.025 to 0.029 K against 0.2 K. Not one of 23,927
  delivered level pairs is over the adiabat, so the pairs at 1262 to 1266 mbar are gone.
- **What moved.** The level offset rose by 1.0 to 1.3 K from 0.35 to 9 mbar, which is the warm bias
  of Step 3f removed. The equatorial wind moved by up to 66 m/s at 1 mbar, but by no more than 0.13
  of its posterior sd anywhere. The reference wind moved by at most 0.15 m/s.

**Comments, no action:**
- **The extra pass.** Pass 2 moved the delivered temperature by 0.42 K because the anchor's heights now
  depend on the wind and no row carries that dependence. The outer passes absorb it (the last change
  is 0.033 K). It is the same kind of omission as the wind term's change that is off by default. If
  acceptance 6 (two starts) fails, this is the first place to look.
- **The misfit figures.** The report's misfit-over-expected figures do not match `acceptance.log`
  line 55: Sinclair 1.07 and 1.24 in the report against 1.11 and 1.51 in the log, and the total 0.14
  against 0.15. Report the log's figures, or say which run the report's come from.
- **Groups that fit better than their errors.** Sylvestre at 0.01 to 0.04 and Sayanagi at 0.07 sit far
  inside their stated errors. That is known (Step 0 found that the limb rows add little above 1 mbar
  with `sigma_rep`), and it is consistent with a total of 0.15.

## 4. Acceptance 1: `voyager_fit_4`

The observed side of the radio rows is unchanged, and the model side changes by at most 0.065 K.
Delivered temperature changes by at most 0.14 K. The wind from one solve changes by up to 25.7 m/s at
1000 mbar near 6 S (6 percent, 0.82 posterior sd), RMS about 5 m/s at every level. The active
stability rows went from 870 to 871.

That is past 5 percent, and it follows from correcting a physics error, so by the materiality rule it
is a spec matter, not a comment. A single solve from the old final state is not the converged answer;
only the refit gives the real change. The two ruled changes need not be separated before deciding,
since both are ruled correct.

## 5. Rev 125I as reference: the composition check refuses

`composition_closure` finds two species that H2 holds a constant ratio with on Rev 125I's levels (it
ends at 148 mbar), He and NH3, and refuses even though the share's partner is declared. The guard
against ambiguity is right when nothing is declared. When a partner is declared and it fits, the
declaration settles the question, and refusing it is a defect in the tool. It would hit any profile
that ends above the ammonia cloud. Running acceptance 7 on Rev 125E alone would be special treatment
for one profile; the general fix is in the tool.

## 6. The variants

`cassini_start_voyager` may run on. Acceptance 6 needs only a start that differs from the prior mean,
and `voyager_fit_4`'s wind is such a start whether or not Voyager is refitted. `cassini_ref_125e` and
`cassini_window` follow as planned.

## 7. Decisions for the author

1. **`voyager_fit_4`.** Recommend: refit it under the new code, as a new name (`voyager_fit_5`), and
   make it the delivered Voyager answer, with the Step 22 and 23 products and the restated suites made
   from it. `voyager_fit_4` stays as the record. *Reason:* the wind changes past 5 percent near 4 to
   6 S from the correction of a physics error. A new name keeps the old answer reproducible for the
   manuscript and the comparison.
2. **The composition check.** Recommend: where the share's partner is declared and fits, the check
   accepts it. It refuses only when the declared partner does not fit, or when nothing is declared and
   more than one fits. After the change, the 32 registered files are rebuilt equal, and then
   `cassini_ref_125i` runs. *Reason:* one rule for every profile. The declaration exists to settle
   exactly this.
3. **The part layer above the first node.** Recommend: smoothed with the rest, as below; the product is
   remade and the fit is not. *Reason:* §11n item 5's principle is one treatment over the whole
   profile.

**Not a decision, a correction (§2 item 3):** `points_per_layer` keeps its name and its new meaning,
every registered level file is made again under it, and the meaning goes into SPEC_00 at the spec's
closure.

## 8. For the coding agent, once ruled

> REVIEW_24_step3g: §11n's fix and the refit are accepted. Correction now: `points_per_layer` in the
> level file now means the product's reference's n, so no registered level file may hold the old
> meaning. List every registered level file and make each again under the new meaning
> (`voyager_fit_4`'s holds the old 2). Comment: report the misfit-over-expected figures as
> `acceptance.log` gives them (the report's Sinclair and total differ). `cassini_start_voyager` runs
> on. After the author's rulings:
> 1. `voyager_fit_4` refitted under the new code as `voyager_fit_5`, the delivered Voyager answer, its
>    Step 22 and 23 products made from it; `voyager_fit_4` kept as the record. Report the change
>    against `voyager_fit_4` in temperature and wind against the posterior sd.
> 2. `refrac.reduce.composition_closure`: where the share's partner is declared and fits, accept it;
>    refuse only when the declared partner does not fit, or none is declared and more than one fits.
>    Rebuild the 32 registered files equal in every value, then run `cassini_ref_125i`.
> 3. The part layer above the first node smoothed with the rest, as the one below. Remake the product
>    and report closure and the margins between delivered levels again; no refit.
> 4. Still open: acceptances 6 and 7 and the within-window check from the variants; §11c's pair
>    strength when the HITRAN files are in `docs/`; acceptance 1 with the prior mean set to zero; the
>    restated suites; the commit.
