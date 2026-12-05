"""SPEC_24 Step 2: the forward runs on the three Cassini radio profiles, written, built and run.

For each profile of `occul_data/schinder2011/` (Rev 123E, Rev 125I, Rev 125E):

* `<profile>_closure`: closure mode at its own latitude under forward inputs that match the paper's assumptions
  (its harmonics, System III, the Sanchez-Lavega cloud wind with no shear, its mixture and refractivities).
* `_gravity_null` and `_gravity_iess`: the same with the model's gravity (Null et al. 1981) and, for size, the
  harmonics of Iess et al. (2019).
* Transfers to the profile's own latitude, the form a run under the model's composition takes, since closure mode
  keeps its composition on the anchor's levels: `_own` (the paper's assumptions, the control), `_own_gravity` (the
  model's gravity), `_composition` (the model's composition) and `_model` (both).

The base and target runs, from the reference Rev 123E under the cloud wind with no shear, the model's composition
and gravity: `cassini_base` to Rev 125I's latitude, the base run of the fit as `lindal_iris_v_sl_ii_110` is
`voyager_fit_4`'s, and `cassini_base_125e` to Rev 125E's. And the transfers of the first report, under the paper's
composition: `rev123e_to_rev125i`, `rev123e_to_rev125e` and the same with `_iess`.

The model's composition is one file, `data_static/composition/model_composition.nc` (SPEC_24 section 11b item 1);
a run that uses it names it in its namelist and has no `[composition]` section in its build file.

The run files carry the reference sounding's own date and solar longitude (SPEC_24 section 11a item H).

A run under the model's composition holds the source's boundary temperature at the top level
(`p_b_rule = "source_boundary_temperature"`, REVIEW_24_step2 section 3.1); the others hold the profile's top
pressure.

Run from the repository root: `python tests/step24_2/build_runs.py [workers] [run names]`. Runs that already have
a product are left alone.
"""

import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import xarray as xr

DATA = Path("occul_data/schinder2011")
PROFILES = {"rev123e": ("2009-12-26", 4.7), "rev125i": ("2010-01-27", 5.8), "rev125e": ("2010-01-27", 5.8)}
REFERENCE = "rev123e"
#: The harmonic set of `voyager_fit_4`'s base run, and the one SPEC_24 section 4 names.
MODEL_GRAVITY = {"null": ("null1981.toml", "Null et al. (1981) harmonic set"),
                 "iess": ("iess2019.toml", "Iess et al. (2019) harmonic set")}
PAPER_GRAVITY = ("schinder2011.toml", "the Cassini navigation team's harmonic set of Schinder et al. (2011)")
GRID = """pressure_grid_Pa = [
  1, 1.25893, 1.58489, 1.99526, 2.51189, 3.16228, 3.98107, 5.01187, 6.30957, 7.94328,
  10, 12.5893, 15.8489, 19.9526, 25.1189, 31.6228, 39.8107, 50.1187, 63.0957, 79.4328,
  100, 125.893, 158.489, 199.526, 251.189, 316.228, 398.107, 501.187, 630.957, 794.328,
  1000, 1258.93, 1584.89, 1995.26, 2511.89, 3162.28, 3981.07, 5011.87, 6309.57, 7943.28,
  10000, 12589.3, 15848.9, 19952.6, 25118.9, 31622.8, 39810.7, 50118.7, 63095.7, 79432.8,
  100000, 125893, 158489, 199526, 251189, 316228, 398107, 501187, 630957, 794328,
  1e+06
]"""
H2_PAPER = 1 / 1.11
#: The model's composition, one file for every run (SPEC_24 section 11b item 1), as a run's namelist names it.
MODEL_COMPOSITION = "../../data_static/composition/model_composition.nc"


def latitude(profile) -> float:
    root = xr.open_datatree(DATA / f"{profile}_refractivity.nc").to_dataset(inherit=False)
    return float(root["latitude_planetocentric_deg"])


def top_and_bottom(profile):
    tree = xr.open_datatree(DATA / f"{profile}_refractivity.nc")
    p = tree["inputs/thermo"].to_dataset(inherit=False)["pressure_Pa"].values
    return float(p.min()), float(p.max())


def build_file(run, anchor, date, gravity, purpose, model_composition=False) -> str:
    source, gravity_title = gravity
    if model_composition:
        composition = "# No [composition]: the run names the model's composition file, data_static/composition/model_composition.nc."
    else:
        composition = f'''[composition]
# The paper's mixture and refractivities.
raw_bundle     = "../../occul_data/schinder2011/raw/{anchor}_raw.nc"
species_master = "../../data_static/species_master.toml"
species_set    = "schinder2011"
output         = "inputs/{run}_composition.nc"
title          = "Schinder et al. (2011) composition, He/H2 = 0.11 by number, as assumed by the {run} run"

h2_fraction_of_remainder = {H2_PAPER!r}
he_fraction_of_remainder = {1 - H2_PAPER!r}

vertical_coordinate = "pressure_Pa"
latitude_grid_deg   = [-90.0, 90.0, 1.0]'''
    return f'''# CASSPIAN build control file for the forward run {run} (SPEC_24 Step 2). Pointers and declared choices
# only. {purpose}
# Written by tests/step24_2/build_runs.py. No section states a prefix (SPEC_24 section 1 item 5).
# Built by: casspian-run-inputs forward/{run}/{run}_build.toml

[gravity]
source = "../../data_static/harmonics/{source}"
output = "inputs/{run}_gravity.nc"
epoch  = "{date}"
title  = "{gravity_title[0].upper() + gravity_title[1:]}, as assumed by the {run} run"

[rotation]
source = "../../data_static/rotation/system_iii.toml"
entry  = "system_iii"
output = "inputs/{run}_rotation.nc"
epoch  = "{date}"
title  = "System III rotation, as assumed by the {run} run"

[wind]
wind_source_kind   = "curve"
curve_format       = "table"
uncertainty_source = "table"
curve_source     = "../../data_static/winds/vasavada_saturn_winds.txt"
data_properties  = "../../data_static/winds/sanchezlavega2000.toml"
gravity_file     = "inputs/{run}_gravity.nc"
rotation_file    = "inputs/{run}_rotation.nc"
raw_bundle       = "../../occul_data/schinder2011/raw/{anchor}_raw.nc"
output           = "inputs/{run}_wind_source.nc"
title            = "Sanchez-Lavega et al. (2000) cloud top zonal wind, as assumed by the {run} run"

gap_rule     = "pchip_bridge"
polar_rule   = "pchip_to_zero"
ring_gap_deg = [-10.7, -2.1]

latitude_grid_step_deg = 0.5
vertical_structure     = "altitude independent"

{GRID}

[shear]
# No shear: the cloud wind at every pressure.
source = "inputs/{run}_wind_source.nc"
output = "inputs/{run}_wind.nc"
case   = "identity"

{composition}
'''


def namelist(run, anchor, date, ls, description, target=None, datum=None, model_composition=False) -> str:
    composition = MODEL_COMPOSITION if model_composition else f"inputs/{run}_composition.nc"
    head = f'''# CASSPIAN run namelist (SPEC_00 section 7.2), written by tests/step24_2/build_runs.py (SPEC_24 Step 2).
# Inputs built by: casspian-run-inputs forward/{run}/{run}_build.toml

[run]
name        = "{run}"
description = "{description}"
mode        = "{'transfer' if target is not None else 'closure'}"
solar_longitude_deg = {ls}
date        = "{date}"

[[anchors]]
slug   = "{anchor}"
path   = "../../occul_data/schinder2011/{anchor}_refractivity.nc"
weight = 1.0
measurement_uncertainty_scale = 1.0

[inputs]
composition = "{composition}"
gravity     = "inputs/{run}_gravity.nc"
rotation    = "inputs/{run}_rotation.nc"
wind        = "inputs/{run}_wind.nc"

[hydrostatic_boundary]
p_b_rule     = "{'source_boundary_temperature' if model_composition else 'anchor_profile_top'}"

[isobars]
gauge_isobar_Pa = 1.0e4
'''
    if target is None:
        body = ""
    else:
        body = f'''datum_isobar_Pa = {datum:.1e}

[wind]
vertical_reading = "spline"

[target]
latitude_planetocentric_deg = {target!r}

[grid]
geopotential_spacing_m2s2 = 5.0e4
latitude_spacing_deg      = 0.05

[numerics.reference_surface]
scheme = "rk4"

[numerics.shear_integral]
scheme = "trapezoid"

[numerics.isobar_tracing]
scheme = "rk4"

[numerics.transfer]
scheme = "trapezoid"

[numerics.altitude]
scheme = "trapezoid"

[numerics.outer_loop]
relative_tolerance_ln_p = 1.0e-8
max_iterations          = 50

[estimation]
gauge_latitude_rule                = "weighted_centroid"
kernel_uncertainty_per_rad         = 0.02
model_error_correlation_length_deg = 0.0
'''
    return head + body + f'''
[output]
directory = "output"
product   = "{run}_profile.nc"

[diagnostics]
figures = true
format  = "png"
dpi     = 150
'''


def plan() -> dict:
    """`{run: (build file text, namelist text)}` for every run of the step."""
    out = {}
    for profile, (date, ls) in PROFILES.items():
        # (gravity, the model's composition, transfer to the profile's own latitude, words)
        cases = {
            "closure": (PAPER_GRAVITY, False, False, "the paper's own assumptions"),
            "gravity_null": (MODEL_GRAVITY["null"], False, False, "the paper's composition, the model's gravity (Null et al. 1981)"),
            "gravity_iess": (MODEL_GRAVITY["iess"], False, False, "the paper's composition, the harmonics of Iess et al. (2019), for size"),
            "own": (PAPER_GRAVITY, False, True, "the paper's own assumptions, as a transfer to its own latitude"),
            "own_gravity": (MODEL_GRAVITY["null"], False, True, "the paper's composition, the model's gravity, as a transfer to its own latitude"),
            "composition": (PAPER_GRAVITY, True, True, "the model's composition, the paper's gravity, as a transfer to its own latitude"),
            "model": (MODEL_GRAVITY["null"], True, True, "the model's composition and gravity, as a transfer to its own latitude"),
        }
        _, bottom = top_and_bottom(profile)
        for case, (gravity, model, transfer, words) in cases.items():
            run = f"{profile}_{case}"
            extra = dict(target=latitude(profile), datum=1.0e5 if bottom >= 1.0e5 else 1.0e4) if transfer else {}
            out[run] = (build_file(run, profile, date, gravity, f"The {profile} anchor at its own latitude under {words}.", model),
                        namelist(run, profile, date, ls, f"The {profile} anchor at its own latitude under {words}",
                                 model_composition=model, **extra))
    date, ls = PROFILES[REFERENCE]
    _, bottom = top_and_bottom(REFERENCE)
    for target, run in (("rev125i", "cassini_base"), ("rev125e", "cassini_base_125e")):
        words = (f"The {REFERENCE} refractivity transferred to the latitude of {target} under the Sanchez-Lavega cloud "
                 f"wind with no shear, the model's composition and gravity")
        out[run] = (build_file(run, REFERENCE, date, MODEL_GRAVITY["null"],
                               words + ". The run files carry the reference sounding's own date and solar "
                               "longitude; the fit's epoch is the window (SPEC_24 section 11a item H).", True),
                    namelist(run, REFERENCE, date, ls, words, target=latitude(target),
                             datum=1.0e5 if bottom >= 1.0e5 else 1.0e4, model_composition=True))
    for key, tag in (("null", ""), ("iess", "_iess")):
        for target in ("rev125i", "rev125e"):
            run = f"{REFERENCE}_to_{target}{tag}"
            words = (f"The {REFERENCE} refractivity transferred to the latitude of {target} under the Sanchez-Lavega cloud "
                     f"wind with no shear, the paper's composition and {MODEL_GRAVITY[key][1]}")
            out[run] = (build_file(run, REFERENCE, date, MODEL_GRAVITY[key], words + "."),
                        namelist(run, REFERENCE, date, ls, words, target=latitude(target),
                                 datum=1.0e5 if bottom >= 1.0e5 else 1.0e4))
    return out


def make(item):
    run, (build_text, namelist_text) = item
    directory = Path("forward") / run
    product = directory / "output" / f"{run}_profile.nc"
    if product.exists():
        return run, "kept"
    (directory / "inputs").mkdir(parents=True, exist_ok=True)
    (directory / f"{run}_build.toml").write_bytes(build_text.encode("utf-8"))
    (directory / f"{run}.toml").write_bytes(namelist_text.encode("utf-8"))
    took = []
    for command in (["casspian-run-inputs", str(directory / f"{run}_build.toml")],
                    ["casspian-forward", str(directory / f"{run}.toml")]):
        started = time.time()
        done = subprocess.run(command, capture_output=True, text=True)
        if done.returncode:
            return run, f"FAILED at {command[0]}: {done.stderr[-1500:]}"
        took.append(f"{command[0]} {time.time() - started:.0f} s")
    return run, "ran, " + ", ".join(took)


if __name__ == "__main__":
    only = [a for a in sys.argv[1:] if not a.isdigit()]
    workers = next((int(a) for a in sys.argv[1:] if a.isdigit()), 3)
    items = [(run, texts) for run, texts in plan().items() if not only or run in only]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for run, outcome in pool.map(make, items):
            print(run, outcome, flush=True)
