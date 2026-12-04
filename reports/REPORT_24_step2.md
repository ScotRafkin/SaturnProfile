# REPORT 24, Step 2: the radio profiles reduced, and the runs

SPEC_24 v0.3 §9 Step 2, after REVIEW_24_step1. Acceptance: **3 of 5 pass; checks 3 and 5 are not
met as written**, both for one reason (§5.1): the model's composition cannot be built for these
anchors with the tools as they are. I stopped there and did not work around it. Everything that
does not need the model's composition is built and measured. Nothing is committed.

Latitudes are planetographic, with planetocentric in parentheses.

## 1. What was built

**Static data.** `data_static/harmonics/schinder2011.toml` (GM 3.79312077e16 m3 s-2, a = 60330 km,
J2, J4, J6 as SPEC_24 §4, with the "kg3 s-2" misprint in a comment). The set `schinder2011` in
`data_static/species_master.toml` (H2 5.0558e-18 and He 1.3e-18 cm3 per molecule; CH4 and NH3
zero, the paper names two gases). The paper's rotation rate equals System III to the digits printed,
so the existing `system_iii` entry serves and no rotation file was added.

**The three profiles** under `occul_data/schinder2011/`: scalars transcriptions and build files,
raw bundles, kinds C, T, D, the shared G, R and W, manifests and kind N.

| profile | label | levels | span (mbar) |
|---|---|---|---|
| Rev 123E | 1.9 N (1.5 N) | 414 | 0.102 to 1380 |
| Rev 125I | 1.9 S (1.5 S) | 320 | 0.102 to 158 |
| Rev 125E | 2.7 N (2.1 N) | 408 | 0.102 to 1202 |

- Kind T's sigma_T is Rev 123E's six bars (factor 1 for all three, §11a item C) with the boundary
  term `15 K × p_b / p` in quadrature, `p_b` = 0.1 mbar: 16.7 K at the top, 6.2 K at 1 mbar (the
  bar there is 6.0 K), 0.08 K at 100 mbar.
- Heights are hydrostatic from 100 mbar, as the Voyager 1 profiles'. The latitude "at 1 bar" is used
  at the 100 mbar anchor isobar (comment).
- The reduction's kind W is the Sanchez-Lavega table curve, altitude independent, with the bridge
  across the ring gap. It cannot express cylinders or the mirrored northern profile (SPEC_24 §4).

**`prefix` optional** in the composition, gravity, rotation and wind tools and in the stage two
writers; where absent, names come from the output file names. No Step 2 file states one.

**The moves Step 2 needed.** `tools/profile_inputs.py` now holds, moved verbatim from Lindal's and
Kliore's modules: the trace reader, the inserted anchor level, `tilt`, `hydrostatic_height`, the
sigma curve and the general stage two (`build_traced_inputs`), with the boundary rule new
(`SIGMA_BOUNDARY_K = 15.0`, a module constant with its basis). `tools/lindal/build_profile_raw.py`
is thinned to its own stage one and imports the rest under the old names.
`tools/schinder2011/build_raw.py` is the new source layer (stage one, and its words for stage two).

**Runs** (`tests/step24_2/build_runs.py` writes, builds and runs them; 16 runs):
- per profile: `<profile>_closure` (the paper's assumptions), `_gravity_null`, `_gravity_iess`
  (the model's gravity as each harmonic set, the paper's composition), `_own` (the paper's
  assumptions as a transfer to its own latitude, the control of transfer mode);
- from Rev 123E under the cloud wind with no shear: `rev123e_to_rev125i`, `rev123e_to_rev125e`,
  and the same with `_iess`. **These carry the paper's composition and are not yet the base and
  target runs** (§5.1), so they are not named `cassini_base`.

## 2. Acceptance

`tests/step24_2/accept_step24_2.py`, log `reports/step24_2/acceptance.log`, numbers
`reports/step24_2/summary.json`, levels `reports/step24_2/change_<profile>.csv`.

**1. Lindal's and Kliore's answers unchanged: PASS.** 31 files rebuilt in a copy by the changed
tools (raw bundles, kinds G, R, W, C, T, D and manifests of Lindal, Kliore and the three Voyager
profiles): 219 variables, 0 differences in value; git status of the registered files clean. One
written attribute differs, and it is not this step's (§5.4).

**2. The round trip: PASS.** Delivered minus traced, on each profile's levels, under the paper's own
assumptions; bound 0.10 K.

| profile | largest dT (K) | RMS (K) | largest p / p_traced - 1 |
|---|---|---|---|
| Rev 123E | 0.0093 | 0.0048 | 6.6e-5 |
| Rev 125I | 0.0098 | 0.0056 | 6.8e-5 |
| Rev 125E | 0.0089 | 0.0046 | 6.4e-5 |

**3. The change to the model's assumptions: NOT MET for composition and for the two together.**
- Gravity, from runs, at the same pressure, median over levels (range):

| profile | Null et al. (1981) | Iess et al. (2019) |
|---|---|---|
| Rev 123E | -0.010 percent (-0.028 to 0.000) | +0.004 percent (0.000 to +0.013) |
| Rev 125I | -0.010 percent (-0.025 to 0.000) | +0.005 percent (0.000 to +0.012) |
| Rev 125E | -0.010 percent (-0.025 to 0.000) | +0.004 percent (0.000 to +0.011) |

  That is about 0.015 K at 150 K, far under materiality. Pressure at the same radius changes by
  -0.011 and +0.005 percent.
- Composition: **no run.** By arithmetic from `species_master.toml` only, for uniform mixtures
  without ammonia: m_bar 2.2128 to 2.1351 g/mol gives **dT/T = -3.51 percent**, as §0b expects;
  with R_bar (STP, e6) 125.84 to 129.94, dp/p = -6.56 percent at the same radius. This is not a
  model result and is offered only as the size to expect.

**4. Closure in SPEC_03's bins: PASS.** Every level is inside its own sigma_T. Largest |dT| per bin:

| bin | Rev 123E | Rev 125I | Rev 125E | smallest sigma_T |
|---|---|---|---|---|
| above 2 mbar | 0.0093 K | 0.0098 K | 0.0089 K | 4.26 K |
| 2 to 10 mbar | 0.0073 K | 0.0074 K | 0.0071 K | 2.03 K |
| 10 to 100 mbar | 0.0016 K | 0.0013 K | 0.0009 K | 0.098 K |
| below 100 mbar | 0.0015 K | 0.0002 K | 0.0013 K | 0.025 K (0.067 K for Rev 125I) |

The largest |dT| / sigma_T anywhere is 0.059, below 100 mbar on Rev 123E. Largest |r| 6.8e-5; the
boundary is each profile's top; T and p residuals agree to 4e-16.

**5. The base and target runs: NOT BUILT as specified.** What was run instead, under the paper's
composition:
- all four transfers complete, 414 levels each, every value finite; largest pressure identity
  1.1e-8 K (to Rev 125I) and 2.5e-9 K (to Rev 125E);
- the control `_own` returns the closure's temperature at the same pressure to 0.000 percent on all
  three profiles; its pressure at the same radius differs by 0.009 to 0.019 percent (not looked into;
  about 4 to 8 m of radius);
- `stability_margin` has a minimum of -0.039 in both target runs, with a column wind of 436 m/s
  (to 1.5 S) and 458 m/s (to 2.1 N). Reported as measured; I have not looked at what it implies this
  close to the equator.
- Delivered minus the target's traced profile (reported, Step 3's matter):

| bin | to Rev 125I: RMS, largest | to Rev 125E: RMS, largest |
|---|---|---|
| above 2 mbar | 6.3 K, 19.0 K at 0.12 mbar | 2.8 K, 5.2 K |
| 2 to 10 mbar | 1.9 K, 5.7 K | 2.5 K, 7.6 K at 8.1 mbar |
| 10 to 100 mbar | 1.2 K, 3.0 K | 1.5 K, 4.3 K |
| below 100 mbar | 0.8 K, 1.7 K | 1.2 K, 2.0 K |

## 3. Figures

Absolute profiles first, then differences, in `reports/figures/`:
- `step24_2_assumptions.png`: each profile traced and reduced again, and the change with the
  harmonics;
- `step24_2_runs.png`: the two transfers from Rev 123E against the traced targets.

## 4. Timings

| piece | wall time |
|---|---|
| stage two (kinds D, T, manifest), one profile | about 1 min (hydrostatic heights) |
| `casspian-refrac`, one profile of 320 to 414 levels | 3 to 4 min |
| the three profiles' stage two and kind N, in parallel | about 5 min |
| `casspian-run-inputs`, one run | 4 to 7 s |
| `casspian-forward`, closure mode | about 55 s |
| `casspian-forward`, transfer, alone | 44 s (320 levels) |
| `casspian-forward`, transfer, four at once | 70 to 79 s each |
| acceptance script | 326 s, of which the rebuild of check 1 is 182 s |

The time in `refrac` and in the forward runs is the column integration, as profiled for Decision R;
I did not profile again.

## 5. For ruling

**5.1 The model's composition cannot be built for these anchors. This stops checks 3 and 5.**
SPEC_24 §4: "the undo uses their refractivities ... the redo uses the model's." Two refusals, each
by design:
1. `build_composition` refuses a declared split that differs from the one the anchor's raw bundle
   transcribes: "the control file declares an H2 share of 0.94 but the raw bundle transcribes the
   source's h2_fraction as 0.9009 ... they may be made to differ deliberately, but not silently."
   It has no key by which to say so deliberately.
2. Built instead from Lindal's raw bundle (as the build files of SPEC_22 Step 1b's runs point), the
   composition is on Lindal's 66 levels, and the forward model refuses it: closure mode by its own
   check ("the run's composition levels are not the anchor's levels, bit for bit"), transfer mode in
   `transfer.place`, which reads the composition on the file's levels for the anchor's own column
   ("the production needs one value per level: N (414,), ... m_bar (66,)").

Every earlier run's composition had the split its anchor's source states (Lindal's 0.94, Kliore's
0.90), so this did not arise before. Ways through that I can see, none taken:
- (a) a key in `[composition]` that declares the split differs from the source's on purpose, with
  the composition still on the anchor's levels. Smallest change; a new key, so I ask.
- (b) `transfer.place` reading the composition onto the anchor's labels, as it already does at the
  target. A change to the model; equal in value for existing runs is likely and would need showing.
- (c) the model keeps each anchor's own composition, and the -3.5 percent is carried another way.
  That contradicts §4 as written.

**5.2 The model's gravity.** §4 says the forward model's field "stays `iess2019.toml`". No existing
forward run uses it: `voyager_fit_4`'s base run and every other use `null1981.toml`. Measured here,
the choice moves the delivered temperature by a median 0.015 K (largest 0.047 K) at both targets.
Which set the Cassini base run takes is yours; the size says it is a comment.

**5.3 The base run's form.** I ran the transfers with the Sanchez-Lavega cloud wind and no shear,
the base to Rev 125I's latitude and a second to Rev 125E's, dated as the reference sounding
(26 Dec 2009, Ls 4.7; item H). If the base should start from another wind, say so with 5.1.

**5.4 Smaller items.**
- The model's composition, when built, would carry Lindal's ammonia only if built from his bundle;
  on a Schinder bundle there is none (at most 67 ppm below 830 mbar in his table, about 0.07 K).
- `lindal_wind.nc`: the rebuilt `reference_level_pressure_Pa` lacks the `value_source` attribute
  the registered file has. The tool at HEAD does the same, so it predates this step. No value
  differs.
- `master_table_hash` in kind C follows `species_master.toml`, so the new set changes it for any
  kind C rebuilt from now on. The check treats it as lineage. Registered files are untouched.
- Revs 125I and 125E take Rev 123E's bars at factor 1 (item C); ruling 6 placed their own errors in
  Step 2, and I read that as this. Say if more was meant.
- Sigma_T at 1 mbar is 6.2 K, not the 1.5 K §4's example gives for the boundary term alone: the
  drawn bar there is 6.0 K.
- The run directories `forward/rev12*` hold build files and namelists (to commit) and `inputs/`,
  `output/` (ignored).

## 6. Files

New: `data_static/harmonics/schinder2011.toml`; `src/casspian/tools/schinder2011/build_raw.py`;
`occul_data/schinder2011/` (scalars, build files, products); `tests/step24_2/` (`unchanged.py`,
`build_runs.py`, `accept_step24_2.py`); 16 run directories under `forward/`; two figures.
Changed: `data_static/species_master.toml`; `tools/profile_inputs.py`;
`tools/lindal/{build_profile_raw,build_raw,build_inputs}.py`; `tools/kliore/build_inputs.py`;
`tools/estimation/reference.py`; `tools/composition/build_composition.py`;
`tools/gravity/{build_gravity,build_rotation}.py`; `tools/voyager_clouds/build_wind.py`.
