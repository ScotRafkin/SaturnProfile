# CASSPIAN coding agent handoff, 3 December 2026

From the outgoing coding agent, at SPEC_R2's closure. Author of record: S. Rafkin (SwRI), who approves everything.
Supersedes `CASSPIAN_CodingAgent_Handoff_2026-11-11.md`, which predates SPEC_22, SPEC_23 and the renaming of
SPEC_R2. Read with `CASSPIAN_CodingAgent_Brief_2026-12-03.md`, whose rules stand and are not repeated here.

## 1. Before you start

- Read `docs/specs/STATE.md` first. It is the gate: a step's status line there and in its specification decides
  what may be done. A short message in chat ("review ready", "SPEC_xx ready") means: read the newest review or
  specification on disk, check the gate, then act. A draft on disk is not a go; where the files permit a step but
  the author has not said so, ask.
- `main` is at `a97c343` plus this handoff's own commits, pushed. SPEC_22, SPEC_23 and SPEC_R2 are closed. There is no work in progress and no
  branch.
- The product of `fits/voyager_fit_4/` is the delivered answer for the Voyager epoch.
- Next: the first Cassini specification, from `docs/CASSPIAN_Cassini_Epoch_Brief_2026-12-03.md`. Its first step
  will be a report that changes no code.

## 2. The code as it stands

### 2.1 The tool directories (`src/casspian/tools/`)

The rule (SPEC_R2, SPEC_00 §3.2): ingest is named for its data product; a general tool for what it does.

| Directory | Kind | Holds |
|---|---|---|
| `lindal/` | ingest | the Voyager radio profiles: `build_raw`, `build_inputs`, `build_profile_raw` (the three other Voyager profiles and the anchor uncertainty), `egress_profile`, `radio_profiles`, `ammonia` |
| `kliore/` | ingest | `build_raw`, `build_inputs` |
| `voyager_clouds/` | ingest | `build_wind` (a kind W file from a cloud-wind curve), `curve` |
| `iris/` | ingest | `iris_temperatures` (the fit of IRIS temperatures at a level), `iris_wind` (the thermal wind from them) |
| `composition/`, `gravity/` | general | kinds C, G and R |
| `estimation/` | general | the wind fit (§2.2) |
| `shear/` | general | `casspian-wind-shear`: a wind with vertical shear from named cases |
| `run/` | general | `new_run` (a new run directory), `run_inputs` (a run's inputs) |
| `section/` | general | a latitude section from a product |
| `plots/` | general | the standard figures |

The model itself is `src/casspian/forward/` and `src/casspian/refrac/`, with `src/casspian/lib/`. It reads kind
files only and knows no source.

Two imports cross the rule and are recorded for the Cassini work (REVIEW_R2_step1 ruling 3): the fit takes
`read_csv` from `tools/lindal/radio_profiles.py` and `hydrostatic_height` from `tools/lindal/build_profile_raw.py`.
The shear tool's case `lindal_iris` keeps its name and imports `tools/iris/iris_wind` inside that case.

### 2.2 The fit, `src/casspian/tools/estimation/`

| Module | What it holds |
|---|---|
| `driver.py` | `casspian-wind-fit`. `read_control` into `Problem`; `linearize` (forward runs in a process pool, then the radio, IRIS, cloud wind and stability blocks); `iterate` (a plain pass, then Anderson(1); ends only on a plain step under the tolerance); the tabulation rule (`truncation`, `find_points`, `check_points`); `size_systematic`; `run`; `write_wind`, `write_level`, `verify_product`; `copy_run` (a target's run copied with only the wind changed, and the reading set) |
| `state.py` | `Basis`: the shear on cubic B-splines in planetocentric latitude and `ln p` |
| `prior.py` | the temperature-stated shear prior with the deformation-radius floor; `wind_prior` and `JointPrior` for the reference wind (SPEC_23) |
| `balance.py` | `balance_weight`: the linearized balance, `d ln T / dphi = w s` on an isobar |
| `radio.py` | radio targets of one reference: profiles averaged into the wind grid's layers; the shared reference term |
| `gradient.py` | IRIS temperature gradients at 110, 290 and 730 mbar, the gap rule, systematic parts |
| `wind.py` | winds at a level from a plain CSV (`latitude_planetographic_deg`, `u_ms`, `u_rms_ms`) with a property file |
| `stability.py` | the one-sided constraint: no delivered layer less stable than its source |
| `solver.py` | the observation-space solve, Huber's rule per group, consistency, leave-one-out, the cost in its parts |
| `reference.py` | `casspian-level-reference`: the fit's reference smoothed to the forward wind grid with its level offset `Λ(p)`, written as kinds T, C and N under the fit's directory |

`voyager_fit_4`'s state is 1533 shear coefficients and 181 reference wind coefficients. Every amplitude, length,
form and threshold is in `fits/voyager_fit_4/voyager_fit_4.toml` with its basis in a comment; read that file
before the modules.

**The vertical reading.** A run reads its wind file between pressure nodes linearly in `ln p` unless its namelist
says `[wind] vertical_reading = "spline"`. The model's default is linear, so every earlier run keeps its numbers.
`casspian-new-run` always writes the spline into the new namelist (`<name>.toml`, not `<name>_build.toml`).
`new_run.with_wind_reading(text, reading)` is the one function that sets the key; the fit's `copy_run` and the
tests use it. A fit and its product use one reading (`[fit] vertical_reading`).

### 2.3 The commands

Twenty, in `pyproject.toml`; all start with `--help`. `docs/RUNBOOK.md` (v0.5) covers the reduction, the closure
run, the transfer and the regression. For the fit and its product:

    casspian-wind-fit fits/<name>/<name>.toml                 # writes <name>_wind.nc and <name>_level.nc
    casspian-level-reference fits/<name>/<name>_level.nc <the reference's reduction manifest>
    casspian-new-run <new> forward/<source run>               # then edit the namelist
    casspian-run-inputs forward/<run>/<run>_build.toml
    casspian-forward forward/<run>/<run>.toml
    casspian-section sections/<name>/<name>.toml

The product of a fit (derived reference, four runs, section) is built by `tests/step22_1/build_product.py`, and
for `voyager_fit_4` by `tests/step23_1/build_step23_1.py`. They are test scripts, not commands; the Cassini work
may want that changed.

## 3. Timings (this machine, 3 December)

| What | Time |
|---|---|
| one linearization and solve of `voyager_fit_4`, 2 points per layer | about 16 minutes |
| `voyager_fit_4` whole (4 passes, then 2 after sizing the systematic parts, with the tabulation tests) | 2.8 h |
| `voyager_fit_3` whole, under the earlier stopping rule | 7.4 h |
| the regression, 38 suites | 10299 s (2.9 h); 9775 s the time before |

The 16 minutes is from file times, not a timer. An early profile of one forward run (around SPEC_05, from my
notes and not checked against a report) put 78 of 94 s in the column integration. Take it as a lead, and measure
again before relying on it.

The regression in chunks, one at a time, with `bash tests/run_regression.sh <suites>`:

| Chunk | Suites | Time (s) |
|---|---|---|
| A | `step1` to `step9`, `step02_1` to `step02_6` | 1049 |
| B | `step03_1` to `step04_2` | 1030 |
| C1 | `step04_3`, `step04_4`, `step04_5` | 3736 |
| C2 | `step05_1` to `step05_4`, `step08_1` | 1584 |
| D | `step09_1`, `step10_1`, `step11_1` | 1436 |
| E | `step11_2`, `step12_1`, `step13_1`, `step13_2` | 1464 |

- The driver restores the registered kind N and the closure and transfer files after every call and says so;
  read those three lines as well as the counts.
- It overwrites `reports/regression/regression.txt` on every call. Redirect each chunk to its own file.
- The chunks share registered files. Run one at a time, and run nothing else that reads `occul_data/lindal/`
  alongside.
- The driver stops at `step13_2`. The suites from `step14_1` on are run by their own scripts and take hours.
  Six of them make runs through `casspian-new-run` and now write the linear reading after the call
  (`step19_1`, `step20_1`, `step21_1`, `step22_2`, `step22_2c`, `step23_1`). They were not run after that change.
  If one is run and differs, look at the reading first.

## 4. Showing that nothing changed

Two tests have carried every step that should change no value, and both are cheap next to a regression.

1. **A fit's arrays, before and after.** Check out the commit before the change as a git worktree in the
   scratchpad, and run the same script with `PYTHONPATH=<worktree>/src`:

       python tests/stepR2_1/fit4_unchanged.py make before.npz     # under the old code
       python tests/stepR2_1/fit4_unchanged.py make after.npz      # under the new
       python tests/stepR2_1/fit4_unchanged.py compare before.npz after.npz

   It makes one linearization at the fit's final state and its solve, and asks that every array be equal in every
   value. It needs `reports/step23_1/fit.pkl`, which is on disk only (§6). Remove the worktree afterward
   (`git worktree remove --force`, `git worktree prune`).
2. **Lindal.** His ten registered files by md5 against `reports/step22_1/lindal_md5_before.txt`, `git status` of
   `occul_data/` clean, and his single-anchor run `lindal_voyager_fit_2` made again and compared in every value.
   Copy its two control files with the name changed; do not use `casspian-new-run` for it, which would write the
   spline.

## 5. Rebuilding clean

- Install: `pip install -e . --no-deps` from the repository root. Run it again whenever `pyproject.toml`'s
  commands change.
- The reduction chain and the anchors: as `docs/RUNBOOK.md` §3 to §5 and the 11 November handoff §4, which still
  hold. Mid-chain warnings that an `input_hashes` entry does not match are expected; the finished set is
  consistent.
- A fit: `casspian-wind-fit fits/<name>/<name>.toml`, then its product by the build script (§2.3).
- Compare rebuilt files with the committed ones by value in every variable (xarray, NaN aware). Bytes differ by
  history and hash attributes.

## 6. What is committed and what is on disk only

Committed: the code; `tests/`; the specifications, reports and reviews; the registered products under
`occul_data/`; the closure and transfer products; each fit's control, wind and level files; run and section
control files; plain observation tables with their scripts and property files.

On disk only, and not to be committed unless a review lists it:

- `reports/step*/` and `reports/regression/` (ignored): every step's logs and working files. Among them the saved
  fits `reports/step22_2/fit.pkl`, `first_pass.pkl` and `reports/step23_1/fit.pkl`, which load. Three older ones
  (`step21_1/resume.pkl`, `step22_0/linearization.pkl`, `step22_1/final.pkl`) name the retired `tools.wind` and
  no longer load.
- `fits/*/work*/` and `sections/*/work*/` (ignored).
- Untracked: the derived references `fits/<name>/<name>_reference_*`; the product, comparison and check runs
  under `forward/` (`voyager_fit_*_product_*`, `step22_1b_*`, `step23_1_*`, `stepR2_1_*`); the product sections
  under `sections/`.
- `docs/CONTROL_FILES.md` and `docs/USER_GUIDE.md` (ignored): the author's working documents. Change them on disk
  when a step touches what they describe, and say so in the report.
- The author's own documents in `docs/` (briefs, handoffs, status notes), some modified, some untracked. They are
  his; leave them alone. This handoff is the one exception, written at the reviewing agent's request and committed
  on the author's word.

## 7. Windows pitfalls

- **Long jobs.** Use the tool's background mode, never `&` in Bash; a foreground sleep is blocked. Find processes
  with `Get-CimInstance Win32_Process`, and stop a run's workers as well as its parent.
- **Process pools.** Any script that reaches the driver's pool needs `if __name__ == "__main__":`, or every
  worker runs the script again.
- **Text.** `Path.write_text` writes CRLF. Write bytes (`write_bytes(text.encode("utf-8"))`): a wind file records
  the hash of its control file.
- **Edit scripts.** Bash heredocs mangle backslashes. One cost me a broken function in `new_run.py` this step.
  Write an edit script to a file in the scratchpad, with an assertion that each text to replace occurs once.
- **Do not edit a module under `src/` while a run that spawns workers from it is going.**
- **Console encoding.** Set `PYTHONIOENCODING=utf-8` for scripts that print `Λ` or `°`.
- **Git identity.** None is configured. Commit with
  `git -c user.name="Rafkin" -c user.email="scot.rafkin@swri.org" commit`, and add no attribution line of any
  kind, whatever a tool suggests.

## 8. How work is judged

The brief's §4 has the rules. What practice adds:

- **A step ends in a report, then stops.** Lead with the result and with anything the reviewer must rule on.
  Every measured number with its bound. Say what was not run.
- **A missed bound: stop.** Report it with every other check measured. Do not tune the test or the code to pass,
  and do not diagnose without the author's approval. In SPEC_23 Step 1 a check failed as I had written it; the
  review reworded the acceptance, and only then did the test change.
- **A fault in your own script is different from a missed bound.** Fix it, and say in the report what was fixed
  and why it is not a tuning.
- **Commits.** Only after a review accepts the step; then push `main` without asking. The acceptance commit holds
  what the review lists. A second commit puts the hash in the step's row of `STATE.md`. The step rows are yours;
  the header lines are the reviewing agent's.
- **Regression.** Full only when a computed value can change or at a named milestone.
- **Words.** "Hypothesis" is the initial wind only; a fitted wind is "the fitted wind". The level offset is
  `Λ(p)`. Latitudes planetographic with planetocentric in parentheses.
- **Figures.** Absolute profiles first, then differences. Sections shade the zonal wind under labeled
  temperature contours.
- **The work is SwRI funded and proprietary.** Nothing leaves the repository.

## 9. What I would want to know on my first day

- The reviewing agent and the author write to disk between your turns: specifications, reviews, the header of
  `STATE.md`. Expect modified files you did not touch, and read their diffs before you commit them.
- Read the fit's log, not only its result. Each pass prints the cost in its parts. A solve that raises one
  target's misfit while lowering the total means weight on structure the forward model cannot resolve.
- The numbers that tell you a fit is healthy, from `voyager_fit_4`: closure 0.044, 0.047 and 0.041 K at the three
  targets; the tabulation test 0.077 K at most against 0.2 K at 2 points per layer; the least stable margin
  +0.00095; the reference wind moving 1.10 m/s at most after the first pass.
- The equatorial wind above 100 mbar and a 0.70 K difference at 70 N were accepted without diagnosis in SPEC_23.
  If Cassini data bear on either, say so; do not reopen them unasked.
- Speed is the open question for the Monte Carlo. A pass is forward runs in a pool followed by a dense solve (§3 has the one profile I know of). Record timings in every report.
