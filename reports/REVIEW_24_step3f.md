# REVIEW 24, Step 3f: the product's two faults diagnosed

Reviewing agent, 8 December 2026. On `reports/REPORT_24_step3f.md` and
`reports/step24_3/product_tabulation.log`, against SPEC_24 v0.15 §11m. Code read to check the
report's claims: `src/casspian/tools/profile_inputs.py` (`hydrostatic_height`) and
`src/casspian/refrac/reduce.py` (the tilt of the local vertical). No code is changed and nothing of
Step 3 is committed.

**Verdict: the diagnosis is accepted. §4.4 is a coding fault in physics, material (up to 2 K), and
it sits in the fit's own rows, so `cassini_fit_1` must be fitted again after the fix. §4.2 is
understood and its rule is clear. The rest are comments or small rulings.**

Latitudes planetographic, planetocentric in parentheses.

## 1. §4.4: one wind for the whole column

**Confirmed in the code.** `hydrostatic_height` builds gravity with
`np.full(h.shape, anchor.u_at_phi_c_ms)`, the wind at the reference latitude and level, at every
height. The forward run then integrates the same refractivity with the fitted wind at each pressure
(458 m/s at 1 bar falling to 122 m/s at 1 mbar). Less eastward wind aloft means less centrifugal
relief and a larger effective gravity, so the run returns a warmer profile. The sign is right, and
the size is right: the gravity difference between 458 and 289 m/s at the equator is about
0.058 m/s², 0.55 to 0.65 percent of g, as the report finds at 100 to 158 mbar.

**The test is good.** The departure predicted from the gravity ratio alone matches the measured
one within 0.08 K from 9 mbar down, and does not depend on the tabulation (RMS 1.178 to 1.184 K at
every n). The departure is larger than the local ratio times T (1.9 K at 8.9 mbar against about
1.2 K) because the error in pressure is an integral over the column above; the script models that,
so the agreement is meaningful.

**Why Voyager did not show it** (within 0.06 K at 36.3 N (30.8 N)) is plausible: the fitted shear
there is small. It does not clear the code; it means the fault had little to act on.

**It is in the fit's own rows.** `driver._anchor_job` uses the same routine, and the fit's final runs
at both targets carry the same 0.6 to 1.9 K. The observed side is right (§11j item 2); the model side
is not. This is the condition §11m item 5 set for rerunning the variants, read as intended: the fit's
own rows formed inconsistently, on either side.

### 1.1 Pushback on the fix as proposed

The report proposes the wind at each pressure, with the condition that every existing caller is
unchanged where there is no shear. The test is right but the framing is incomplete. **Which wind is
a property of the caller, not of the tool.**

- Where the tool undoes a source's reduction (Lindal's ingest), the wind is the one *the source
  assumed*. If the source reduced with one wind for the column, one wind is correct there, and the
  registered files must stay equal in every value (SPEC_24 §0: Lindal's and Kliore's files
  untouched).
- Where the tool builds the model's own reference, the wind is *the fitted wind at each pressure*,
  as §11j item 2 requires of the end result.

So: `hydrostatic_height` takes a wind at each pressure; every caller passes the wind it means, by
name; nothing inside the tool chooses. Lindal's and Kliore's files rebuilt equal is the check that
the source callers are untouched.

### 1.2 `refrac/reduce.py` line 337

The tilt of the local vertical (`psi_levels`) also uses one wind. This is the model's reduction under
the fitted wind (§11i), so the same rule applies: the wind at each level. At 1.5 N (1.5 N) the wind's
part of the tilt goes as the sine of latitude and should be negligible; at 40 N it may not be. It is
cheap to size and the fix is the same change. Recommend: fix it with §1 and report its size at both
latitudes, not size it first and rule again.

## 2. §4.2: the tabulation

Accepted. Each doubling divides the difference by four, second order as REPORT_22_step2c found, and
the rule (0.2 K) finds n = 8 for the product's reference. The cause is clean: the fit's anchors are
the reference on its own 456 to 497 levels, the product's is the smoothed profile on the tabulation's
points, and the rule was applied to one and used for the other.

**The general reading:** the rule applies to every profile that is tabulated, and the n it finds is a
result for that profile, not a key. That is one rule for all, not a special case.

## 3. Closure at 0.13 to 0.15 K

The remainder does not fall with n, sits at 1.4 and 8.9 mbar where the profile bends hard, and is
explained: the fit's prediction starts from the reference as it is, the product from the smoothed
reference. That is a representation difference, under 1 K and not an error in code or physics, so by
materiality it is a comment.

The 0.1 K of acceptance 5 was set a priori in v0.1, but it is tighter than the 0.2 K of the
tabulation rule the product is built on. A closure test cannot be held tighter than the
discretization it rests on. Recommend closure within the tabulation tolerance, 0.2 K, for that
reason, stated in the spec as the reason; not examined further. This is not tuning to the data: the
argument holds before any number is seen.

## 4. The level offset near 5 mbar

Accepted as structure the radio carries. Both targets step by about 5 K against the reference
between 7.1 and 8.9 mbar, same sign and size; the offset steps 3.2 K, 1.6 sd of a neighbor
difference with the posterior correlation of 0.84. A shift in the pressure of the 40 K rise between
10 and 5 mbar from 26 December to 27 January gives it. The rise is in all three profiles, so it is
in the data (consistent with the equatorial oscillation). No action.

## 5. Acceptance 4 and the join at 1259 to 1263 mbar

Acceptance 4 passes as §11m reads it (0 of 5822 layers over). The pair over the adiabat by 0.012 to
0.022 at every latitude is where two treatments meet: the smoothed reference ending at 1258.9 mbar
and the part layer below on the reference's own levels. The size is small, but it is a construction
fault, not data, and a user differencing adjacent delivered levels would see a spurious instability
at 1.26 bar at every latitude. Recommend the part layer smoothed with the rest, one treatment over
the whole profile. Low priority, after §1.

## 6. Decisions for the author

1. **The fix for §1.** Recommend: `hydrostatic_height` takes a wind at each pressure, each caller
   passes the wind it means (the source's assumed wind for a source reduction, the fitted wind for
   the model's reference); `reduce.py`'s tilt fixed the same way in the same change and sized at both
   latitudes. Check: Lindal's and Kliore's files rebuilt equal in every value; the product at its
   reference's latitude returns its reference within the tabulation tolerance. *Reason:* the wind is
   a property of the caller, and a source's assumption must not be overwritten by the model's.
2. **Refit.** Recommend: `cassini_fit_1` fitted again after the fix, every Step 3 acceptance
   measured on the refit. Stop the variant fits now and restart them after the fix. `voyager_fit_4`:
   acceptance 1 measures its change; refit only past materiality. *Reason:* the model side of the
   fit's own rows carries 0.2 to 1.9 K; the shared offset hides most of it but not the wind's part,
   and the variants carry the same fault, so their machine time now is spent on answers that will be
   replaced.
3. **Tabulation.** Recommend: the rule applied to every tabulated profile, each finding its own n
   (8 for the product's reference here). *Reason:* one rule, its result per profile.
4. **Closure.** Recommend: acceptance 5 within the tabulation tolerance, 0.2 K, with the reason
   written in the spec; the remainder recorded as the smoothing of the reference and not examined.
   *Reason:* a closure cannot be tighter than the discretization it rests on.
5. **The join.** Recommend: the part layer smoothed with the rest. *Reason:* one treatment over the
   profile; the defect is visible to users and comes from construction, not data.

## 7. For the coding agent, once ruled

> REVIEW_24_step3f: the diagnosis is accepted. Wait for the author's rulings, then:
> 1. `hydrostatic_height` takes a wind at each pressure; every caller passes the wind it means, by
>    name: a source reduction (Lindal's ingest) the wind its source assumed, the model's derived
>    reference and the fit's anchors the fitted wind at each pressure at the anchor's latitude.
>    `refrac/reduce.py`'s tilt of the local vertical takes the wind at each level in the same change;
>    report its size at 1.5 N and at 40 N. Checks: Lindal's and Kliore's files rebuilt equal in every
>    value; the product at its reference's latitude returns its reference within 0.2 K.
> 2. Stop the variant fits now. After the fix, fit `cassini_fit_1` again and measure every Step 3
>    acceptance on it; acceptance 1 gives `voyager_fit_4`'s change. Then restart the variants.
> 3. The tabulation rule applied to every tabulated profile, each with the n it finds.
> 4. Closure (acceptance 5) within the tabulation tolerance, 0.2 K.
> 5. The part layer below the reference's last node smoothed with the rest; report the margin
>    between delivered levels again.
> 6. Still open: §11c's pair strength when the HITRAN files arrive; acceptance 1 with the prior mean
>    set to zero; the restated suites and the commit.
