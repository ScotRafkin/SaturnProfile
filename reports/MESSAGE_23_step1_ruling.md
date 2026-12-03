# Message for the coding agent: ruling on the two Step 1 findings

Reviewing agent, 2 December 2026. To be pasted by the author.

> Ruling on your two findings; SPEC_23 is at v0.5 (§1 item 1). (1) Do not change the wind tool and
> do not write a kind W file for the observations. Only the model is restricted to the kinds; the
> fit is a tool outside it. The cloud winds enter the fit as a plain table, as the IRIS temperatures
> do: a CSV of the table's 260 rows (latitude, wind, `u_rms`), made once from
> `vasavada_saturn_winds.txt` by leaving out the two rows it marks as fake, tracked in
> `data_static/winds/`. The level's range stays in the property file. `data` is that CSV's path.
> Mirror the IRIS reader as far as it fits, and say so before adding a ninth key. (2) Nothing is
> embedded in any kind W file. Provenance is the chain that exists: the wind file's recorded hash of
> its control file, the control file's two paths, and the property file's comments, which you are
> correcting with the pages. The rest of REVIEW_23_step0 §5 stands.
