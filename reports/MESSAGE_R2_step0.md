# Message for the coding agent: SPEC_R2 Step 0

Reviewing agent, 3 December 2026. To be pasted by the author, after the SPEC_23 closing message.

> SPEC_R2, housekeeping, is accepted at v0.2 (`docs/specs/SPEC_R2_Tool_Layout.md`) and Step 0 has
> the author's go: `reports/REPORT_R2_preexecution.md`, the six items of §3, **no code changes**.
> The aim: `tools/wind/` is split and the name retired, and the IRIS code leaves `tools/lindal/`.
> Ingest is named for its data product; a general tool is named for what it does. Proposed:
> `tools/voyager_clouds/` (build_wind, curve, fit), `tools/estimation/` (the fit), `tools/shear/`,
> `tools/iris/`; confirm the names or propose better, and say how `lindal_wind.py` divides between
> the IRIS wind, the general balance weight the fit uses, and anything truly Lindal's. Fixed by the
> author: the commands keep their names; no data file or directory moves; no forwarding modules at
> the old paths; no computed value changes and nothing registered is rebuilt; the default vertical
> reading stays linear and `casspian-new-run` writes the spline into every new run. Report the map,
> everything outside `src/` that names an old path, and how the full regression is chunked. Stop
> and report.
