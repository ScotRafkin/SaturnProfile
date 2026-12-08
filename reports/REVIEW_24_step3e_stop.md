# REVIEW 24, Step 3e stopped: the fit converges; the product does not return its reference

Reviewer's note on `reports/REPORT_24_step3e.md` (15,779 bytes), with `reports/step24_3/acceptance.log`
and `infrared_absolute.log`. SPEC_24 v0.14 §11l. 7 December 2026.

## 1. Verdict

**The fit is sound; the product built from it is not yet, and the stop is right.**

- **Acceptance 2 passes as restated.** Over 400 truths the RMS of error over sd is 0.98 to 1.00 and
  the share beyond two sd 4.2 to 4.6 percent, in every band, the equator and north of 70 N included.
  The fit's stated uncertainty is the spread of its errors. With the real winds through the full
  model the linear solve agrees to 0.005; the stress case behaves as §11l item 3 asks.
- **The bias near 40 to 55 N** is the linear estimator's smoothing of the truth's structure (it
  matches `(KH - I)(truth - mean)` to 0.95 correlation), not nonlinearity. Accepted as a property of
  the resolution, a comment.
- **`cassini_fit_1` converges** (the last change 0.021 K), no layer of the wind grid over the
  adiabat, the reference wind's sd 12 m/s at the cloud rows and 82 m/s at the equator against the
  prior's 98.
- **The product fails closure** (0.32 K against 0.1 K) and, more seriously, **does not return its own
  reference at the reference's latitude, by 0.2 to 1.9 K** (report §4.4), where `voyager_fit_4`'s does
  within 0.06 K. Smooth and of one sign: by the materiality rule's exception this points to an error
  in coding or physics, not to noise.

## 2. For ruling

### 2.1 Diagnose §4.4 first, then §4.2 (decision needed)

**Recommendation: §4.4 first.** It is the larger, it is of one sign, and it is in the step that makes
the delivered answer. The coding agent notes it has the size and shape of the reduction's dependence
on the wind (last reduction minus first: +0.3 to +1.6 K from 730 to 0.3 mbar). That is where to look:
whether every stage of the product (the derived reference, the product runs' own placement and
gravity, the section) uses the reference reduced under the same wind, the fitted one, as §11j item 2
requires of the end result. If one stage reduces or places it under the base run's wind, the product
would carry exactly that difference. Report the cause before changing code.

**Then §4.2, the product's tabulation.** The tabulation rule found `n = 2` on the fit's own anchors
(0.0004 K) but never tested the reference the product uses, whose truncation at 2 points per layer is
1.39 K where the level offset steps by 3 K between layers (4.5 to 9 mbar). The rule must test what is
delivered: the same rule, applied to the product's reference. A general correction, no new key.
Closure (acceptance 5) is measured again after both.

**Also to examine with §4.2:** the level offset stepping from -3.05 to +0.11 K between adjacent layers
near 5 mbar. The offset is one value per layer, so a step of that size between neighbors is either
real structure the radio carries there (the equatorial oscillation's sharp layers sit at 2 to 10 mbar)
or a weakly constrained offset alternating. Report which.

### 2.2 Acceptance 4, the second clause (decision needed)

**Recommendation:** read "the least stable within 0.002 of the adiabat" as a bound on violation: no
layer more than 0.002 over it. Step 23's reading (a margin between 0 and 0.002) asked the fit to come
near the adiabat, which no fit should be asked to do when its own reference stands 0.018 from it. On
the layers of the wind grid the product then passes. **Between delivered levels it does not:** one
pair per latitude stands 0.019 to 0.022 over, ten times `voyager_fit_4`'s 0.004. Report where in
pressure those pairs are; if they sit in the layers where the tabulation is too coarse, they are part
of §4.2 and should go with it.

### 2.3 The pair strengths for §11c (author's action)

The repository does not hold the collision-induced absorption tables, and nothing leaves it. The
coding agent cannot source `rho` itself. **Recommendation: the author places in `docs/` the HITRAN
collision-induced absorption files for H2-H2 and H2-He** (the standard compilation, which carries the
Borysow and Orton work the papers cite), and the coding agent computes `rho` at each dataset's
wavenumbers from them. Until then the numbers at `rho` 0.5, 1 and 2 stand as reported, for the plan
only; nothing in SPEC_24 depends on them.

### 2.4 The tolerance in acceptance 2 (yes or no)

**Recommendation: yes,** two standard errors from the truth-to-truth spread. Truths drawn from the
solve's own prior have an expected RMS of exactly 1, so a bound of 1 with no tolerance fails half the
time by chance. The 1.004 at 10 mbar is inside it.

### 2.5 The variant fits (decision needed)

**Recommendation: let them run.** The two starts, the reference swaps and the within-window check are
properties of the fit, which is sound. If the diagnosis of §4.4 shows the fit's own rows were reduced
inconsistently, they are rerun; otherwise only their sections wait for the product's fix. Machine
time is cheaper than a restart decided now.

## 3. Comments, for the plan and the record

- **Low misfits** (Sylvestre 0.02, Sayanagi 0.07, Fletcher 0.16 to 0.25, radio 0.26 to 0.39): the stated
  errors are generous, as SPEC_21 found for Voyager (2.5 to 3 times in sd). The posterior sd is then
  wider than it need be, which is conservative. For the Monte Carlo specification; not chased.
- **Cassini minus Voyager at the equator, 2.1 mbar:** +15.1 K against Sinclair's 6 to 7 K. Revisit
  after §4.4, which bears on every delivered temperature.
- **The infrared's absolute temperatures (§11h), for the absolute-IR plan:**
  - the far-infrared correction works in the right direction and size: Fletcher 330 mbar goes from
    +2.36 to +0.37 K at `rho` 1;
  - the methane levels sit 5 to 7 K below the delivered field at 2.1 mbar and 1 hPa, near the radio's
    assumed upper boundary; the boundary and the methane correction are both candidates;
  - residuals correlate between a dataset's levels (0.64 to 0.93) over far more than the row widths:
    absolute rows would need a vertical error correlation, as the plan anticipated;
  - Sinclair et al. (2014) do not state their helium or methane; taken as Fletcher's, so marked.
- **The linearization's time** is in the parallel balance weights and wind terms on isobars, not the
  hemisphere runs; the outer passes converge slowly above 1 mbar. Noted; no change.

## 4. Message for the coding agent

> Step 3e stop reviewed (reports/REVIEW_24_step3e_stop.md). Acceptance 2 as restated accepted, with
> the two-standard-error tolerance; the bias near 40 to 55 N accepted as the estimator's smoothing;
> `cassini_fit_1`'s convergence accepted. Author's rulings (7 December): as recommended. SPEC_24 v0.15 §11m.
>
> 1. **Diagnose §4.4 first, report before changing code:** whether every stage of the product (the
>    derived reference, the product runs' placement and gravity, the section) uses the reference
>    reduced under the fitted wind (§11j item 2), and where the 0.2 to 1.9 K enters.
> 2. **Then §4.2:** apply the tabulation rule to the reference the product uses, not only the fit's
>    anchors; report the `n` it finds and the truncation. Report whether the level offset's step of
>    3 K between adjacent layers near 5 mbar is structure the radio carries or an alternating, weakly
>    constrained offset. Closure measured again after both.
> 3. **Acceptance 4's second clause** read as no layer more than 0.002 over the adiabat. Report where
>    in pressure the level pairs between delivered levels stand over it (0.019 to 0.022).
> 4. **§11c:** compute `rho` at each dataset's wavenumbers from the HITRAN collision-induced
>    absorption files for H2-H2 and H2-He once the author places them in `docs/`.
> 5. **The variant fits run on;** rerun only if the diagnosis shows the fit's own rows were reduced
>    inconsistently. Their sections wait for the product's fix.

## 5. The author's ruling (7 December)

All of §2 as recommended. The author is obtaining the H2-H2 and H2-He collision-induced absorption data;
it does not hold the diagnosis or the variant fits. Recorded in SPEC_24 v0.15 §11m.

