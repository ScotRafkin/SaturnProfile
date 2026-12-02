# Message for the coding agent: SPEC_23 Step 0

Reviewing agent, 2 December 2026. To be pasted by the author.

> SPEC_22 is closed at v1.0. SPEC_23, cloud-tracked winds and the reference wind, is accepted at
> v0.3 (`docs/specs/SPEC_23_Cloud_Winds.md`); read it with `docs/casspian_status_2026-12-02.md`.
> Step 0 has the author's go: `reports/REPORT_23_preexecution.md`, the ten items of §3, **no code
> changes**; scripts that read files go under `tests/step23_0/`. In short: read the source (level,
> smoothing window in degrees, what `u_rms` is, navigation error, each with its page); the data as
> rows, observed bins only; the cloud curve projected on the reference wind's basis against the
> bins' errors; the ring shadow and the poleward ends under the two-scale prior, a linear
> calculation, drawn with the unused Smith points and beside the jet part alone; the map of the wind
> change from placing the cloud wind at 0.71 bar in place of 398 mbar, from `voyager_fit_3`'s shear;
> how much the temperature rows see a 10 m/s change of the reference wind; the delivered 100 mbar
> radius against the measured one at the four occultation latitudes, as a check only; what the
> spline in the fit's forward runs changes in the driver, and the cost of a pass. Stop and report.
> Three things to keep in mind: only values flagged `observed` are observations; the Smith points
> and the Ingersoll and Pollard curve are the same images as the Sanchez-Lavega table and are drawn
> for comparison only; nothing may accept only one source or one file name. And on keys: §2a lists every key
> this specification allows, eight in all, and no new variable or schema change. The author's rule: a
> key, parameter or variable exists only if its value must be passed to code that computes or
> selects with it; useful information is a comment; no code checks for a key it does not compute
> with; and the keys do not grow as datasets with other properties arrive. Propose names in
> Step 0, say if any of the eight is not needed, and ask before adding one.
