# REVIEW 24, Step 3b: the reduction inside the fit

Reviewer's note on `reports/REPORT_24_step3b.md` (10,124 bytes), with `reports/step24_3/fit4_unchanged.log`
and `reduction_in_fit.log`. SPEC_24 v0.11 §11i. 7 December 2026.

## 1. Verdict

**Both acceptances of §11i item 1 pass, and the fit may run once the key in §2.1 is ruled.**
- `voyager_fit_4` under the code by its defaults: all 22 arrays equal in every value, run twice.
- Each Cassini profile reduced inside the fit equals Step 2's model-composition run in pressure,
  temperature and sigma at every level; every run names the model composition file; the upper
  boundary holds (146.450 K at 9.910 Pa for Rev 123E).
- The fit's anchor, derived under the same run and carried back to its own latitude, returns the
  reduced profile to 0.009 K at most under the base wind, with stability margin +0.0186.

Nothing upstream is written; the reduced files are made again at every start. That is §11i as ruled.

## 2. For ruling

### 2.1 `manifest` in a target's entry (report §2): yes or no

The fit must be told where each target's kind N is. As built: an entry naming `thermo` is used as
that kind T states it; an entry naming `manifest` and no `thermo` is reduced in the fit.
`voyager_fit_4.toml` reads unchanged.

**Recommendation: yes, as built.** It is an existing key used in one more table, with the meaning
it already has in `[radio.reference]`: where the profile's data are. It points at the data, not at
any model choice, which is the principle of §11i. Option (b) would make `thermo` name a refractivity
file; option (c) would infer the path by comparing compositions, which is the kind of hidden rule the
lean rule forbids.

**Comment, for later:** Lindal's and Kliore's profiles still enter by `thermo`, because their
assumptions are the model's. Once a model choice differs from theirs (helium in the Monte Carlo),
they must go through `manifest` too, so that one path serves every profile. Not now: it would move
`voyager_fit_4` at round-off.

### 2.2 The reduction depends on the wind (report §6): decision needed

**What it is.** Turning refractivity into pressure and temperature uses the effective gravity,
which includes the centrifugal part of the wind at the profile's latitude: about 1.5 percent of
gravity at the equator for 400 m/s. The fit reduces each profile once, under the base run's wind,
and holds the observed values fixed while it moves the wind. So the observations are made under one
wind and compared with a model under another.

**Size.** By the coding agent's arithmetic, 100 m/s of equatorial wind is about 0.4 percent, about
0.5 K, common to the three profiles. A common shift is largely absorbed by the level offset. But the
equatorial wind is the least constrained part of this fit: no cloud wind there, and a reference wind
prior 200 m/s wide. A move of that size cannot be ruled out in advance.

**Options.**
- (a) **Check after the fit.** Reduce the three profiles again under the fitted wind and report the
  change. If any layer mean moves by more than the radio floor (0.3 K, the floor the rows already
  carry), refit once with the profiles reduced under the fitted wind, and report again.
- (b) **Reduce again at every pass** under the current wind (about 90 s a pass, small against a
  linearization of about 1000 s), with the derivative of the observations left out, as the wind term's
  change is. Self-consistent at convergence, but the observations then change between passes, and the
  stopping rule must allow for it.
- (c) **Leave it.** Not recommended: the effect is unsized exactly where the fit is weakest.

**Recommendation: (a).** It measures the effect before adding machinery, uses an existing floor as
its threshold, and keeps each pass's observations fixed. If the check fails once, (b) is the next
step and is cheap.

### 2.3 Two things built that §11i did not name (report §1): yes or no

- **§11a item J in code:** no radio row above `e p_b`; for a reduced profile `p_b` is the run's own
  (9.910 Pa), so rows start at 26.94 Pa, 0.32 mbar on the grid. **Accept:** ruled at Step 0 and
  missing from the code; the run's `p_b` is correct, since the boundary holds the temperature and the
  pressure follows.
- **`[prior] temperature_profile` optional;** absent, the prior is linearized at the reference as
  the fit holds it. **Accept:** the only alternatives were the paper's kind T, 3.5 percent warm, or a
  product file. An existing key made optional, not a new key.

## 3. Smaller points

- **Sylvestre's `sample_deg`:** the pooled median is 4.8 deg; the coding agent took 5. Use the median
  as computed, or state a rounding rule in the comment. A value chosen by hand is what the rule exists
  to avoid. Both give 16 rows or about that; a comment, not a refit question.
- **`tests/step19_1`** still imports the removed thickness constants. Outside the range named in
  §11i, but the rule is no accepted suite left failing: restate it as the others, values unchanged.
- **The wind term's companion part** with the fit, as the coding agent proposes. It does not hold
  the fit.
- **Rev 125I** gives rows from 0.32 to 126 mbar only, as §11a item D expects.

## 4. Message for the coding agent

> Step 3b reviewed (reports/REVIEW_24_step3b.md). Both acceptances of §11i item 1 accepted;
> `voyager_fit_4` equal in every value. Author's rulings: 2.1 [ruling]; 2.2 [ruling]; 2.3 [ruling].
>
> If as recommended:
> 1. `manifest` in `[[radio.target]]` as built: `thermo` takes a kind T as stated; `manifest` without
>    `thermo` reduces the profile in the fit.
> 2. After the fit converges, reduce the three profiles again under the fitted wind and report, by
>    profile and layer, the change in the observed values and in the delivered field. If any layer
>    mean moves by more than 0.3 K, refit once with the profiles reduced under the fitted wind and
>    report again.
> 3. §11a item J in `radio.py` and `[prior] temperature_profile` optional, both as built.
> 4. Sylvestre's `sample_deg`: the median as computed (4.8 deg), or a rounding rule stated in the
>    comment; `gap_deg` half of it. Restate `tests/step19_1` to the per-dataset thickness, values
>    unchanged, with the other suites at Step 3's commit.
> 5. The wind term's companion part with the fit, report only.
>
> Then run Step 3 (synthetic first, then `cassini_fit_1`) and report.

## 5. The author's rulings (7 December), and the message as ruled

- **2.1 yes.** Clarified with the author: the targets are input data to every fit, the production
  fit included, not tests; the key stays in the control file a user edits to add a radio profile.
  `manifest` in `[[radio.target]]` as built.
- **2.2 revised by the author: wind and effective gravity consistent in the end result, by
  adjustment, not only a check.** The product run is consistent by construction (the forward model
  forms gravity from the wind it runs with); the observed values were not. Ruled: the profiles are
  reduced again at every pass under the current wind (option b), so at convergence they are reduced
  under the fitted wind. The derivative of the observations with the wind is left out, as the wind
  term's change is; it affects the path, not the end point. The change of the reduced profiles from
  the first pass to the last is reported.
- **2.3 yes:** §11a item J in `radio.py`; `[prior] temperature_profile` optional.
- **Sylvestre's `sample_deg` 4.8 deg as computed,** no rounding; `gap_deg` 2.4.
- **`tests/step19_1`** restated, on the action list for Step 3's commit with the other suites.

Recorded in SPEC_24 v0.12 §11j.

> Step 3b reviewed (reports/REVIEW_24_step3b.md) and ruled (SPEC_24 v0.12 §11j). Both acceptances of
> §11i item 1 accepted; `voyager_fit_4` equal in every value.
>
> 1. `manifest` in `[[radio.target]]` as built: `thermo` takes a kind T as stated; `manifest` without
>    `thermo` reduces the profile in the fit.
> 2. **Reduce the profiles again at every pass, under the current state's wind,** before the pass's
>    linearization, so that at convergence the observed values are reduced under the fitted wind
>    (wind and effective gravity consistent). The derivative of the observed values with the wind is
>    left out. Report, by profile and layer, the change of the reduced profiles from the first pass
>    to the last, and its effect on the delivered field.
> 3. §11a item J in `radio.py` and `[prior] temperature_profile` optional, both as built.
> 4. Sylvestre's `sample_deg` 4.8 deg as computed, no rounding; `gap_deg` 2.4. Restate
>    `tests/step19_1` to the per-dataset thickness, values unchanged, with the other suites at
>    Step 3's commit (action list).
> 5. The wind term's companion part with the fit, report only.
>
> Then run Step 3 (synthetic first, then `cassini_fit_1`) and report.

