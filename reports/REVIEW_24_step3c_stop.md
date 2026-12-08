# REVIEW 24, Step 3c stopped: the synthetic test at the equator

Reviewer's note on `reports/REPORT_24_step3c.md` (7,776 bytes), with `reports/step24_3/synthetic.log`.
SPEC_24 v0.12 §9 Step 3 acceptance 2. 7 December 2026.

## 1. Verdict

**The stop is right, and the finding matters beyond this test.** §11j items 1, 2 and 4 are built;
`voyager_fit_4` is unchanged again (22 arrays). The change to `gradient.read_levels` (rows at the
grid latitude nearest each multiple of `sample_deg`) is accepted: it is what 4.8 deg on a 0.5 deg
grid requires, and it leaves every spacing the grid already holds unchanged.

**What the test shows.** With the truth's equatorial jet near 450 m/s at the reference level and no
cloud wind south of 15 N, the recovered wind from the equator to 12 N is 250 to 290 m/s too slow in
every draw. The draws differ by only 10 to 12 m/s, so the data's noise is not the cause; the
estimate falls back to the prior's zero mean. That much is §0a item 2, now with a number.

**The part that matters more:** the posterior sd there is 78 to 133 m/s against an error of 216 to
293 m/s, too small by a factor of about 2.5. The product would state a confidence it does not have,
in the band where a probe is most likely to enter. That is not a limit of the data; it is the prior.

**Why.** The temperatures carry no information on the reference wind: thermal wind balance gives the
shear, not the wind at the reference level (the wind term's tiny effect aside, §11i item 2). So
between the equator and 15 N the reference wind is the prior's alone. The prior (SPEC_23) has zero
mean, 200 m/s over 30 deg and 60 m/s over 2 deg. Saturn's equatorial cloud-level jet has been 390 to
467 m/s in every epoch measured (467 m/s is the peak of the base run's own cloud wind file) (Voyager, Sánchez‐Lavega et al. 2000; Cassini 2004 to 2009,
García‐Melendo et al. 2010). A prior whose sd puts that jet beyond two sd is wrong about Saturn,
whatever this window's data say. It did not show at Voyager because the cloud winds reached the
equator.

## 2. For ruling: the reference wind's prior amplitude (decision needed)

Of the coding agent's four readings:
- **(1) Restate the test to exclude the band:** no. It would leave an overconfident posterior sd in
  the product, which is the real error.
- **(3) A truth drawn from the prior:** no. It tests the solver's statistics, not whether Saturn's
  winds are recovered; SPEC_23 used a real wind for that reason.
- **(4) More data:** pending Agustín's reply (the 2009 VIMS dates); it does not resolve the prior.
- **(2) Change the prior:** yes, but by a rule from Saturn's known climatology, not from this test.

**Recommendation.** The broad part of the reference wind's prior takes as its amplitude the largest
equatorial cloud-level wind in the profile the base run already uses (Sánchez‐Lavega et al. 2000,
Voyager; 467 m/s in `occul_data/schinder2011/schinder2011_wind.nc`), read from that file, with its basis in a comment. Its length (30 deg) and the narrow part
(60 m/s over 2 deg) unchanged. The mean stays zero.
- **Basis:** the prior must admit, within about one sd, any wind Saturn has shown at its equator. The
  amplitude is a property of the planet from another epoch, used as a scale and not as a mean, so no
  datum of this window enters the prior (§6 item 3). Generous on purpose, as §3 rule 4.
- **The mean** waits for the time coupling, which will bring the nearest epochs' winds in by their
  closeness in season (author, 7 December). Until then the equatorial wind of `cassini_fit_1` is
  stated beside the product as unconstrained in this window, with its now honest sd.
- **Both epochs, one prior:** applied to `voyager_fit_4` too, so the epochs differ only by their data.
  Sized without a refit: one solve at `voyager_fit_4`'s stored final linearization (2 to 3 s) under
  the new prior, the change in its delivered wind and temperature reported. A refit only if that
  change exceeds materiality.
- **Elsewhere without cloud winds** (the southern hemisphere, north of 70 N) the sd grows too. That
  is honest: those reference winds are unobserved in this window.
- **Not chosen:** a latitude-varying amplitude (SPEC_19 deferred). It would fit Saturn better but
  needs a shape chosen by hand; for the specification that brings the time coupling, if wanted.

**Then:** the synthetic test again, same truth, unchanged pass conditions. If it passes, run
`cassini_fit_1`. If it fails again, stop and report.

## 3. Also for the coding agent

- **`cassini_fit_1` waits** for the ruling and the synthetic pass.
- **The linearization's cost:** 2305 s against 1040 s for `voyager_fit_4`, of which about 200 s is
  accounted for. At six fits of ten linearizations, 40 hours. Measure where the remaining 1100 s
  goes (one linearization with a profiler) before the fits; report, no change unless one is ruled.
- **The report's open question,** whether the temperatures carry weight on the equatorial wind with
  the wind term's change off: answered above. They constrain the shear, not the reference wind; the
  term's change would add 0.015 K per 16 m/s (§11i item 2), nothing that could pin the jet.

## 4. Message for the coding agent

> Step 3c stop reviewed (reports/REVIEW_24_step3c_stop.md). The `read_levels` change and §11j
> items 1, 2 and 4 accepted. The finding is accepted as the prior's, not the test's. Author's
> ruling: [ruling].
>
> If as recommended:
> 1. The broad part of the reference wind's prior takes as its amplitude the largest equatorial
>    cloud-level wind in the base run's cloud wind profile (Sánchez‐Lavega et al. 2000), read from
>    that file, basis in a comment. Length 30 deg, the narrow part and the zero mean unchanged. The
>    same prior for `voyager_fit_4`: one solve at its stored final linearization under the new prior,
>    the change in delivered wind and temperature reported; no refit unless beyond materiality.
> 2. The synthetic test again, same truth and pass conditions. Pass: run `cassini_fit_1` and the
>    plan's variants. Fail: stop and report.
> 3. Before the fits, one linearization of the Cassini problem under a profiler: where the 2305 s go.
>    Report only.

## 5. The author's ruling (7 December), and the message as ruled

Discussed with the author and replaced §2's recommendation (a wider spread around a zero mean):
- **The prior mean is not the start.** The start only begins the iterations; the prior mean acts as
  one more observation and carries the answer where data are absent, as the test showed (the base run
  starts from the Sanchez-Lavega wind, yet the equatorial wind fell to the zero mean).
- **The end state (author):** at any season the prior mean is Saturn's climatology for that season
  from all the information held, and the spread is the range Saturn shows. That is derived from the
  data, the same way for every epoch, by the time coupling (a seasonal baseline from all epochs, the
  interannual spread from their disagreement, the equatorial oscillation as a periodic correlation in
  the shear). It makes the stand-in below moot.
- **Until then, a stand-in, one rule for every fit, set a priori:** the prior mean of the reference
  wind is the cloud-level profile the base runs already use (Sanchez-Lavega et al. 2000); the broad
  spread is 77 m/s, the largest equatorial change between epochs at a common level in the papers
  held (467 m/s at Voyager against 390 m/s below 500 mbar for Cassini 2004 to 2009, Garcia-Melendo et
  al. 2010; Flix-Bellmunt et al. 2026 report up to 75 m/s), over the same 30 deg; the narrow part
  unchanged. Where cloud winds exist the prior has a few percent of the data's weight, so using
  Sanchez-Lavega's profile as the mean is not material double counting. `voyager_fit_4` is not
  refit for this.
- **The test stays a real test.** The stand-in is not chosen to pass: the synthetic truth must depart
  from the prior mean, as Saturn departs between epochs. Truth: the prior mean plus one draw of the
  prior's deviation; a stress case with the equatorial jet two spreads weaker. Pass conditions
  unchanged.

Recorded in SPEC_24 v0.13 §11k.

> Step 3c stop reviewed (reports/REVIEW_24_step3c_stop.md) and ruled (SPEC_24 v0.13 §11k). The
> `read_levels` change and §11j items 1, 2 and 4 accepted. The finding is the prior's, not the test's.
>
> 1. **The reference wind's prior, one rule for every fit, set a priori (a stand-in until the time
>    coupling):** its mean is the cloud-level profile the base runs use (Sanchez-Lavega et al. 2000,
>    `occul_data/schinder2011/schinder2011_wind.nc`), placed at the reference level as the base run
>    places it; its broad part 77 m/s over 30 deg (the largest equatorial change between epochs at a
>    common level in the literature held: 467 against 390 m/s, Garcia-Melendo et al. 2010), basis in
>    a comment; the narrow part unchanged. The start unchanged. If a prior mean needs a key, report
>    before adding it. `voyager_fit_4` is not refit.
> 2. **The synthetic test again with a new truth:** the prior mean plus one draw of the prior's
>    deviation (seed recorded), and a stress case with the equatorial jet two spreads weaker. Pass
>    conditions unchanged. Pass: run `cassini_fit_1` and the plan's variants. Fail: stop and report.
> 3. Before the fits, one linearization of the Cassini problem under a profiler: where the 2305 s go.
>    Report only.

