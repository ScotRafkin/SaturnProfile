"""`casspian-wind-fit`: the fit's control file, the relinearization, and the kind W file. SPEC_19, SPEC_21.

One pass: the wind from the state; the targets' runs (copies of their base runs with only the wind
changed, under `work/`); the weights; the solve, robust by Huber's rule. It repeats until the delivered
temperature changes by less than the tolerance at every target. Then each IRIS group's systematic part is sized
by the consistency check and the fit is made again once from there (SPEC_21 section 1 item 7), and the wind and its
posterior standard deviation are written. With them, where the radio profiles are averaged into layers, the level
offset `Lambda(p)`: the offset in kelvin at the reference that takes it to the zonal mean, read off after the solve
with its posterior covariance and written to `<fit name>_level.nc` (SPEC_22 section 1 items 1 and 7).

**A fit that sets its own tabulation and delivers a stable field** (SPEC_22 section 3b, Step 2). With
`[tabulation]`, every anchor a run uses is tabulated at `n` points per layer of the forward wind grid, the fit's
reference as it is, not smoothed, and `n` is found: a run at `n` against one at `n / 2` bounds the error of the run
at `n`, and `n` is doubled from 2 until that is within the truncation tolerance on layer means at every target. With
the wind read linearly in `ln p` a run converges at first order in its anchor's spacing and the difference is the
error's own size; with the spline reading it converges at second order (REPORT_22_step2c section 4), so the
difference is about three times the error and the rule is the more cautious. It is tested again at the final state. With a
`tolerance` under `[stability]`, the one-sided rows also stand at every delivered latitude against the adiabat
itself (`stability.FieldStability`), formed on the product's own section, which each pass makes: the reference
smoothed, with the level offset of the solve before, carried by two marches. The solve of a pass is then settled on
the hinge (`settle`), and the passes end only when no delivered layer of the wind grid is over the adiabat and the
least stable one is within the stability tolerance of it: something binds, so the adjustment is no larger than it
must be (SPEC_22 v0.7 section 3b item 2). How far the other layers move is reported, not bounded: the adjustment is
made through a smooth wind. The tabulation is tested at every pass, so the count rises when the shear does.

Every amplitude, length, form and threshold is the control file's, each with its basis in a comment (SPEC_21
section 1 item 10); a source's own errors are in its data (item 5).
"""

from __future__ import annotations

import argparse
import math
import os
import re
from datetime import datetime, timezone
import shutil
import tomllib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.linalg import cho_solve

from casspian.forward import transfer as forward_transfer
from casspian.lib import control as ctl
from casspian.lib import heat_capacity as hc
from casspian.lib import io as cio
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.tools.estimation.balance import balance_weight
from casspian.tools.section import section as section_tool
from casspian.tools.estimation import reference as level_reference
from casspian.tools.estimation import solver
from casspian.tools.estimation import stability as one_sided
from casspian.tools.estimation.gradient import (TemperatureGradients, WindTermChange, layer_pressures, read_levels,
                                                wind_term, wind_term_parts)
from casspian.tools.estimation.prior import DensePrior, JointPrior, fine_grid, temperature_prior, wind_prior
from casspian.tools.estimation.radio import (Profile, RadioTargets, Representativeness, Target, interp_ln_p,
                                                  layer_mean)
from casspian.tools.estimation.stability import GROUP as STABILITY, Constraint, FieldStability, Stability, hinge_keys
from casspian.tools.estimation.state import Basis
from casspian.tools.estimation.wind import WindsAtLevels, read_wind
from casspian.tools.run.new_run import with_wind_reading

TOOL = "casspian-wind-fit"
#: 66 levels at about 8 s each; the marches share nothing, so they run apart.
WORKERS = max(1, min(10, (os.cpu_count() or 2) - 2))
#: Every wind file the fit writes reaches this many decades above the base wind's top (1 Pa, the forward grid's), the
#: shear held at its top value there, the state's own rule above its highest knot: a column whose top moves a little
#: past 1 Pa must not stop the forward run (REVIEW_21_step1, check 5 item 1).
TOP_EXTENSION_DECADES = 1.0
#: `value_provenance` of the levels added above the base wind's top: extrapolated.
EXTRAPOLATED = 3
#: The points per layer the search for the tabulation starts from and the most it will try before stopping.
FIRST_POINTS, MOST_POINTS = 2, 64
#: The datum of a march to the section's edge, as `casspian-section` sets it: the datum only places a run's altitude,
#: which the rows do not use, and 100 mbar is a level of every anchor.
SECTION_DATUM_Pa = 1.0e4
#: The solve of a pass is settled on the hinge when no row's slope moves by this fraction of the hinge's width; Huber's
#: weights and the settled rows are brought to agree in at most this many rounds.
SETTLED, ROUNDS = 0.01, 20
#: After the passes end, the tests at the final state may send the fit back to its passes this many times.
FINAL_TRIES = 4


def extend_top(wind: xr.Dataset, decades=TOP_EXTENSION_DECADES) -> xr.Dataset:
    """The base wind with levels added above its top at its own top spacing in `ln p`, to `decades` above it. The
    values there are the top level's, to be overwritten from the state; their provenance is extrapolated."""
    p = np.asarray(wind["pressure_Pa"].values, dtype="float64")
    if not np.all(np.diff(p) > 0):
        raise ValueError("the base wind's pressure must increase")
    step = np.log(p[1] / p[0])
    n = int(np.ceil(decades * np.log(10.0) / step - 1e-9))
    added = p[0] * np.exp(-step * np.arange(n, 0, -1))
    top = wind.isel(pressure=np.zeros(n, dtype=int))
    top = top.assign_coords(pressure_Pa=("pressure", added))
    top["value_provenance"].values[...] = EXTRAPOLATED
    out = xr.concat([top, wind], dim="pressure", data_vars="minimal", coords="minimal", compat="override",
                    combine_attrs="override")
    out.attrs["coverage_pressure_Pa"] = np.array([float(added[0]), float(p[-1])])
    return out


def _read(path, kind):
    handle = cio.read(path, kind)
    try:
        return handle.load()
    finally:
        handle.close()


def tree(path):
    handle = xr.open_datatree(path, engine="netcdf4").load()
    handle.close()
    return handle


def _weight_job(args):
    wind, composition, gravity, rotation, pressure, lat_size = args
    return balance_weight(wind, composition, gravity, rotation, pressure, np.ones((pressure.size, lat_size)))


def _term_job(args):
    return wind_term(*args)


def _parts_job(args):
    return wind_term_parts(*args)


def _run_job(namelist):
    return str(forward_transfer.run(namelist).product)


def _anchor_job(args):
    """A derived anchor written by `casspian-level-reference`'s construction: its slug, its kinds N and C, its
    levels and its own stability margins."""
    level, manifest, here, slug, fit, offset, points, smooth, under, wind, reading = args
    made = level_reference.derive(level, manifest, here, slug, fit, offset=offset, points=points, smooth=smooth,
                                  under=under, wind=wind, reading=reading)
    return {"slug": made["slug"], "refractivity": str(made["paths"]["refractivity"]),
            "composition": str(made["paths"]["composition"]), "pressure_Pa": made["pressure_Pa"],
            "margin": made["stability"]["margin"]}


def _march_job(args):
    """One march of a section, produced at each latitude (`casspian-section`'s own march): what the rows read."""
    path, latitudes = args
    result = section_tool.march(Path(path), latitudes)
    return {latitude: {key: np.asarray(profile[key], dtype="float64")
                       for key in ("label_pressure_Pa", "pressure_Pa", "temperature_K")}
            for latitude, profile in result["profiles"].items()}


def _replace_line(text, key, line):
    text, count = re.subn(rf"(?m)^{key}\s*=.*$", lambda _: line, text)
    if count != 1:
        raise ValueError(f"the base run's namelist has {count} lines setting {key!r}, not one")
    return text


def copy_run(base, name, wind, work, root, anchor=None, target_deg=None, datum_Pa=None, reading="linear") -> Path:
    """A run directory for `base`'s target under `wind`, nothing but the wind changed (as SPEC_17). With `anchor`,
    a derived anchor's slug, kind N and kind C (on its levels, as `forward.transfer.place` needs), the run starts
    from it; with `target_deg` it ends there; `datum_Pa` replaces the datum isobar. `reading`, where it is not the
    forward model's default or the base run's namelist has a `[wind]` table of its own, is written as the run's
    `[wind] vertical_reading` (SPEC_22 Step 2c; SPEC_R2: set in a table that exists as well as inserted).

    A base run whose composition is not an input of its own but a file shared between runs, the model's composition
    (SPEC_24 section 11b item 1), is copied naming the same file, and an anchor's kind C does not replace it: the
    forward run reads the shared file onto the anchor's labels (section 11i item 1)."""
    source = root / "forward" / base
    target = work / name
    if target.exists():
        shutil.rmtree(target)
    (target / "inputs").mkdir(parents=True)
    text = (source / f"{base}.toml").read_text(encoding="utf-8")
    named = re.findall(r'(?m)^composition\s*=\s*"([^"]*)"', text)
    if len(named) != 1:
        raise ValueError(f"the base run's namelist has {len(named)} lines setting 'composition', not one")
    own = named[0] == f"inputs/{base}_composition.nc"
    for kind in ("composition", "gravity", "rotation"):
        if kind != "composition" or own:
            shutil.copyfile(source / "inputs" / f"{base}_{kind}.nc", target / "inputs" / f"{name}_{kind}.nc")
    cio.write(target / "inputs" / f"{name}_wind.nc", wind, "wind", created_by=TOOL)
    text = text.replace(f'"{base}', f'"{name}').replace(f"inputs/{base}_", f"inputs/{name}_")
    occul = os.path.relpath(root / "occul_data", target).replace(os.sep, "/")
    text = text.replace('path   = "../../occul_data/', f'path   = "{occul}/')
    text = text.replace("figures = true", "figures = false")
    relative = lambda path: os.path.relpath(path, target).replace(os.sep, "/")
    if not own:
        text = _replace_line(text, "composition", f'composition = "{relative((source / named[0]).resolve())}"')
    if anchor is not None:
        text = _replace_line(text, "slug", f'slug   = "{anchor["slug"]}"')
        text = _replace_line(text, "path", f'path   = "{relative(anchor["refractivity"])}"')
        if own and "composition" in anchor:
            text = _replace_line(text, "composition", f'composition = "{relative(anchor["composition"])}"')
    if target_deg is not None:
        text = _replace_line(text, "latitude_planetocentric_deg", f"latitude_planetocentric_deg = {float(target_deg)!r}")
    if datum_Pa is None and anchor is not None and "pressure_Pa" in anchor:
        # A datum the anchor does not reach cannot be produced. The datum only places a run's altitude, which the fit
        # does not read, so such a run takes the section's.
        stated = float(re.search(r"(?m)^datum_isobar_Pa\s*=\s*([^\s#]+)", text).group(1))
        if stated > float(np.max(anchor["pressure_Pa"])):
            datum_Pa = SECTION_DATUM_Pa
    if datum_Pa is not None:
        text = _replace_line(text, "datum_isobar_Pa", f"datum_isobar_Pa = {float(datum_Pa)!r}")
    if reading != "linear" or "\n[wind]" in text:
        text = with_wind_reading(text, reading)
    namelist = target / f"{name}.toml"
    namelist.write_bytes(text.encode("utf-8"))
    return namelist


@dataclass
class Tabulation:
    """How finely every anchor a run uses is tabulated (SPEC_22 section 3b item 1): the tolerance and the
    reference's own reduction manifest from the control file; the points per layer, found. Each tabulated profile
    has the points it finds by the one rule (SPEC_24 section 11n): the fit's anchor, the reference as it is, and the
    product's reference, smoothed."""

    tolerance_K: float
    manifest: Path
    under: Path = None                            #: the reference's own run where the fit reduced it (`reduce_profiles`)
    wind: Path = None                             #: else the state's wind, written for the anchors' heights
    points: int = 0                               #: the fit's anchor's points per layer of the forward wind grid, once found
    product_points: int = 0                       #: the product's reference's, once found
    product_estimate_K: dict = field(default_factory=dict)   #: each target's estimated truncation of the product's reference
    anchors: dict = field(default_factory=dict)   #: the fit's anchor at each points per layer made so far
    estimate_K: dict = field(default_factory=dict)   #: each target's estimated truncation at the last test
    tests: list = field(default_factory=list)     #: every test made: where, the points, the estimates


@dataclass
class Problem:
    """The control file, read: everything one pass needs."""

    name: str
    directory: Path
    root: Path
    basis: Basis
    prior: DensePrior
    radio: RadioTargets
    gradients: TemperatureGradients
    wind: xr.Dataset
    composition: object
    gravity: object
    rotation: object
    tolerance_K: float
    max_passes: int
    output: Path
    control_path: Path
    huber_threshold: float
    stability: Stability = None
    tabulation: Tabulation = None
    everywhere: FieldStability = None                 #: the rows at every delivered latitude, or None
    winds: WindsAtLevels = None                       #: the winds at a level, or None
    manifests: dict = field(default_factory=dict)     #: the profiles the fit reduces itself: name and manifest
    base: str = ""                                    #: the base run
    first_reduced: dict = None                        #: those profiles as first reduced under a state's wind
    reduced_wind: np.ndarray = None                   #: the wind they were last reduced under
    lat: np.ndarray = field(init=False)
    pressure: np.ndarray = field(init=False)
    wind_out: xr.Dataset = field(init=False)          #: the base wind extended above its top: the files' grid
    pressure_out: np.ndarray = field(init=False)

    def __post_init__(self):
        self.lat = np.asarray(self.wind["latitude_planetocentric_deg"].values, dtype="float64")
        self.pressure = np.asarray(self.wind["pressure_Pa"].values, dtype="float64")
        self.wind_out = extend_top(self.wind)
        self.pressure_out = np.asarray(self.wind_out["pressure_Pa"].values, dtype="float64")


def amplitude(table, prefix):
    """`a (p_0 / p)^e`, capped, from the control file's four keys under `prefix`."""
    a, p0, e, cap = (float(table[f"{prefix}_K"]), float(table[f"{prefix}_reference_Pa"]),
                     float(table[f"{prefix}_exponent"]), float(table[f"{prefix}_cap_K"]))
    return lambda p: np.minimum(a * (p0 / np.asarray(p, dtype="float64")) ** e, cap)


def mean_molar_mass(composition, pressure_Pa, latitude_deg) -> np.ndarray:
    """The kind C mixture's mean molar mass (kg/mol) at `pressure_Pa` and one latitude."""
    root = composition.to_dataset(inherit=False)
    species = composition["species"].to_dataset(inherit=False)
    names = [str(n) for n in species["species_name"].values]
    masses = np.asarray(species["molar_mass_kg_mol"].values, dtype="float64")
    levels = np.asarray(root["pressure_Pa"].values, dtype="float64")
    lat = np.asarray(root["latitude_planetocentric_deg"].values, dtype="float64")
    rising, north = np.argsort(np.log(levels)), np.argsort(lat)
    p = np.atleast_1d(np.asarray(pressure_Pa, dtype="float64"))
    total = np.zeros(p.shape)
    for name, mass in zip(names, masses):
        x = np.asarray(root[f"x_{name}"].values, dtype="float64")[np.ix_(rising, north)]
        column = np.array([np.interp(latitude_deg, lat[north], row) for row in x])
        total = total + np.interp(np.log(p), np.log(levels[rising]), column) * mass
    return total


def gravity_wave_speed(p, T, composition, latitude_deg, x, x_length) -> np.ndarray:
    """`c = N h` on the `ln p` values `x` (SPEC_21 v0.4 section 1 item 1a): `N` from the anchor's own profile, `h` the
    prior's vertical length in height, `x_length` scale heights; `a` in `L_R` is the gravity's normalization radius, the
    equatorial radius as the geoid takes it. With `H = R_s T / g`,
    `N^2 = (g^2 / R_s T)(kappa - d ln T / d ln p)`, so `N H = sqrt(R_s T (kappa - d ln T / d ln p))` and
    `c = x_length N H`, which needs no gravity. The slope is taken across the vertical length itself, centered,
    and inside the profile where it ends; `kappa = R / c_p` with `c_p` for normal hydrogen from the composition (SPEC_20), as the
    stability constraint takes it. Zero where the profile is not stable."""
    good = np.isfinite(T) & np.isfinite(p)
    order = np.argsort(p[good])
    lp, lT = np.log(p[good][order]), np.log(T[good][order])
    half = 0.5 * float(x_length)
    low, high = np.maximum(x - half, lp[0]), np.minimum(x + half, lp[-1])
    slope = (np.interp(high, lp, lT) - np.interp(low, lp, lT)) / (high - low)
    T_x = np.exp(np.interp(x, lp, lT))
    p_x = np.exp(x)
    kappa = MOLAR_GAS_CONSTANT / hc.mixture_cp(composition, p_x, latitude_deg, T_x, "normal")
    R_s = MOLAR_GAS_CONSTANT / mean_molar_mass(composition, p_x, latitude_deg)
    return float(x_length) * np.sqrt(np.maximum(R_s * T_x * (kappa - slope), 0.0))


def build_prior(table, basis, wind, composition, gravity, rotation, profile, anchor_latitude_deg) -> DensePrior:
    """The shear prior stated in temperature (SPEC_21 section 1 item 1): `w` held at the base run's wind and the
    anchor's `T_bar(p)`, uniform in latitude (REVIEW_21_step0 ruling 3); the latitude length floored at the
    deformation radius, with `c` from the same profile (v0.4 section 1 item 1a). `profile` is that profile,
    `(pressure_Pa, temperature_K)`."""
    lat_f, x_f = fine_grid(basis)
    p_f = np.exp(x_f)
    T_bar = interp_ln_p(profile[0], profile[1], p_f)
    edge = np.isfinite(T_bar)
    T_bar = np.interp(x_f, x_f[edge], T_bar[edge])
    lat_w = np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")
    # balance_weight with T = 1 on each level, spread over the workers as a pass spreads it; w goes as 1 / T.
    chunks = np.array_split(np.arange(p_f.size), WORKERS)
    with ProcessPoolExecutor(max_workers=WORKERS) as pool:
        unit = np.vstack(list(pool.map(_weight_job, [(wind, composition, gravity, rotation, p_f[c], lat_w.size)
                                                     for c in chunks if c.size])))
    w = np.stack([np.interp(lat_f, lat_w, row) for row in unit / T_bar[:, None]])
    speed = None
    if table.get("deformation_floor", False):
        speed = gravity_wave_speed(profile[0], profile[1], composition, anchor_latitude_deg, x_f,
                                   table["ln_p_correlation"])
    return temperature_prior(basis, w, T_bar, amplitude(table, "sigma_T")(p_f), table["latitude_correlation_deg"],
                             table["latitude_form"], table["ln_p_correlation"], table["ln_p_form"], speed=speed,
                             radius_m=float(gravity["normalization_radius_m"]),
                             omega=float(rotation["angular_rate_rad_s"]))


def reduce_profiles(manifests: dict, base, wind, here, root) -> dict:
    """Radio profiles reduced under the fit's own assumptions (SPEC_24 section 11i item 1). A profile's data are its
    refractivity, kind N, with the source's error and its stated upper boundary; its temperature depends on the
    composition, gravity, rotation and wind taken, and those are the fit's, not the source's. Each profile of
    `manifests`, a name and the profile's own reduction manifest, is produced from its kind N at its own latitude by
    a forward run that is the base run with only the anchor and the target changed, under `here`. The source's
    temperature uncertainty is carried at the same level; the upper boundary is held as the base run's `p_b_rule`
    says.

    Returns, by name, `(pressure_Pa, temperature_K, uncertainty_K)` in increasing pressure, the source's kind T and
    the run's namelist. Nothing of the source's is written to, and no file made here outlives a change of the fit's
    assumptions: the next fit makes them again."""
    if not manifests:
        return {}
    reading = ctl.read_run_namelist(root / "forward" / base / f"{base}.toml").wind_vertical_reading
    sources = {name: ctl.read_reduction_manifest(path) for name, path in manifests.items()}
    lists = {}
    for name, manifest in sources.items():
        with xr.open_dataset(manifest.product) as kind_n:
            latitude = float(kind_n["latitude_planetocentric_deg"])
        lists[name] = copy_run(base, f"{manifest.slug}_reduced", wind, here, root,
                               {"slug": manifest.slug, "refractivity": manifest.product}, latitude, SECTION_DATUM_Pa,
                               reading)
    with ProcessPoolExecutor(max_workers=min(WORKERS, len(lists))) as pool:
        products = dict(zip(lists, pool.map(_run_job, [str(v) for v in lists.values()])))
    out = {}
    for name, manifest in sources.items():
        made = tree(products[name]).to_dataset(inherit=False)
        source = tree(manifest.product)
        N = np.asarray(made["refractivity"].values, dtype="float64")
        N_source = np.asarray(source.to_dataset(inherit=False)["refractivity"].values, dtype="float64")
        if N.shape != N_source.shape or not np.allclose(N, N_source, rtol=1.0e-9, atol=0.0):
            raise ValueError(f"{name}: the run at its own latitude does not return its refractivity level for level")
        s = np.asarray(source["inputs/thermo"].to_dataset(inherit=False)["temperature_uncertainty_K"].values,
                       dtype="float64")
        if not np.all(np.isfinite(s)):
            raise ValueError(f"{name}: its kind T carries no uncertainty at some levels")
        p = np.asarray(made["pressure_Pa"].values, dtype="float64")
        order = np.argsort(p)
        stated = "boundary_temperature_K" in source["inputs/thermo"].to_dataset(inherit=False).attrs
        out[name] = {"profile": (p[order], np.asarray(made["temperature_K"].values, dtype="float64")[order], s[order]),
                     "thermo": str(manifest.inputs["thermo"]), "namelist": lists[name],
                     # No row above e p_b of a stated boundary (section 11a item J), p_b the run's own.
                     "limit_Pa": math.e * float(made.attrs["boundary_pressure_Pa"]) if stated else 0.0}
    return out


def read_control(control_path) -> Problem:
    control_path = Path(control_path).resolve()
    with open(control_path, "rb") as handle:
        c = tomllib.load(handle)
    here = control_path.parent
    root = (here / c["fit"]["repository_root"]).resolve()
    base = c["base"]["run"]
    inputs = root / "forward" / base / "inputs"
    wind = _read(inputs / f"{base}_wind.nc", "wind")
    # The base run's composition as its namelist names it: its own input, or a file shared between runs.
    composition = _read(ctl.read_run_namelist(root / "forward" / base / f"{base}.toml").inputs["composition"],
                        "composition")
    gravity = _read(inputs / f"{base}_gravity.nc", "gravity")
    rotation = _read(inputs / f"{base}_rotation.nc", "rotation")
    # The reference wind (SPEC_23 section 1 items 4 and 5): held at the base run's where its table gives a zero
    # spread, else part of the state, with a prior of two parts in latitude. Its basis step is half the shorter
    # length, so that the basis holds what the prior allows.
    rw = c["reference_wind"]
    free = "spread_ms" not in rw
    if not free and float(rw["spread_ms"]) != 0.0:
        raise ValueError(f"{control_path}: a held reference wind has spread_ms = 0; a free one has the two parts of its "
                         "prior in place of spread_ms (SPEC_23)")
    s = c["state"]
    basis = Basis.build(c["fit"]["epoch"], s["latitude_step_deg"], s["ln_p_step"], s["bottom_Pa"], s["top_Pa"],
                        float(wind["reference_level_pressure_Pa"]), c["fit"].get("vertical_reading", "linear"),
                        0.5 * float(rw["jet_latitude_correlation_deg"]) if free else None)
    # The radio profiles. An entry that names its kind T (`thermo`) is taken as that file states it, under its
    # source's assumptions. One that names its reduction manifest alone is reduced here from its kind N under the
    # base run's composition, gravity, rotation and wind (SPEC_24 section 11i item 1; `reduce_profiles`).
    r, rep = c["radio"], c["representativeness"]
    path = lambda entry: str(root / entry) if entry else ""
    entries = {e["name"]: e for e in (r["reference"], *r["target"])}
    for name, e in entries.items():
        if "thermo" not in e and "manifest" not in e:
            raise ValueError(f"{control_path}: the radio profile {name!r} names neither its kind T nor its manifest")
    reduced = reduce_profiles({name: root / e["manifest"] for name, e in entries.items() if "thermo" not in e},
                              base, wind, here / "reduced", root)
    thermo = lambda e: reduced[e["name"]]["thermo"] if e["name"] in reduced else path(e["thermo"])
    reference = Profile(r["reference"]["name"], r["reference"]["latitude_planetocentric_deg"], thermo(r["reference"]),
                        path(r["reference"].get("uncertainty", "")))
    targets = [Target(t["name"], t["latitude_planetocentric_deg"], thermo(t), path(t.get("uncertainty", "")), t["run"])
               for t in r["target"]]
    representativeness = Representativeness(float(rep["sigma_K"]), float(rep["sigma_reference_Pa"]), float(rep["sigma_exponent"]),
                                            float(rep["sigma_cap_K"]), float(rep["correlation_ln_p"]), rep["correlation_form"])
    radio = RadioTargets(reference, targets, r["correlation_ln_p"], r["floor_K"], representativeness, r["correlation_form"],
                         float(r.get("floor_correlation_ln_p", 0.0)), r.get("floor_correlation_form", "exponential"),
                         bool(r.get("average_layers", False)), {name: v["profile"] for name, v in reduced.items()},
                         {name: v["limit_Pa"] for name, v in reduced.items()})
    # The temperature the prior is linearized at: the profile the control file names, or the reference as the fit
    # holds it.
    if "temperature_profile" in c["prior"]:
        with xr.open_dataset(root / c["prior"]["temperature_profile"]) as th:
            held = (np.asarray(th["pressure_Pa"].values, dtype="float64"),
                    np.asarray(th["temperature_K"].values, dtype="float64"))
    else:
        held = radio.profiles[reference.name][:2]
    prior = build_prior(c["prior"], basis, wind, composition, gravity, rotation, held,
                        float(c["radio"]["reference"]["latitude_planetocentric_deg"]))
    if free:
        # The form is the shear prior's, for both parts. The mean is the base run's reference wind on the basis
        # (SPEC_24 section 11k): what the estimate returns to where no wind is observed. The start is set apart.
        prior = JointPrior(prior, wind_prior(basis, ((rw["broad_amplitude_ms"], rw["broad_latitude_correlation_deg"]),
                                                     (rw["jet_amplitude_ms"], rw["jet_latitude_correlation_deg"])),
                                             c["prior"]["latitude_form"]),
                           basis.project_reference(np.asarray(wind["u_reference_ms"].values, dtype="float64"),
                                                   np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")))
    winds = None
    if c.get("wind"):
        winds = WindsAtLevels([read_wind(root / entry["data"], root / entry["properties"],
                                         np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64"),
                                         np.asarray(wind["latitude_planetographic_deg"].values, dtype="float64"))
                               for entry in c["wind"]])
    # Any number of temperature-row datasets (SPEC_24 section 5): `[gradient]` is one, `[[gradient]]` several. A
    # printed level is a number, in the control file and in the property file.
    lat_c = np.asarray(wind["latitude_planetocentric_deg"].values, dtype="float64")
    lat_g = np.asarray(wind["latitude_planetographic_deg"].values, dtype="float64")
    number = lambda table: {float(k): v for k, v in table.items()}
    levels = []
    for g in (c["gradient"] if isinstance(c["gradient"], list) else [c["gradient"]]):
        with open(root / g["properties"], "rb") as handle:
            properties = tomllib.load(handle)
        levels += read_levels(cio.read_csv(root / g["data"]), Path(g["data"]).stem, number(g["levels_Pa"]), lat_c, lat_g,
                              g["sample_deg"], g["gap_deg"], number(properties.get("layer_thickness_ln_p", {})),
                              (g["systematic"]["latitude_correlation_deg"], g["systematic"]["form"]),
                              number(properties.get("level_range_Pa", {})))
    gradients = TemperatureGradients(levels)
    stability = None
    if "stability" in c:
        ap, aT, _ = radio.profiles[reference.name]
        stability = Stability(float(c["stability"]["sigma"]), float(c["stability"]["width"]), composition,
                              {t.name: float(t.latitude_deg) for t in targets}, (ap, aT), float(reference.latitude_deg),
                              np.asarray(wind["pressure_Pa"].values, dtype="float64"))
    tabulation = None
    if "tabulation" in c:
        tabulation = Tabulation(float(c["tabulation"]["truncation_tolerance_K"]),
                                (root / r["reference"]["manifest"]).resolve(),
                                reduced[reference.name]["namelist"] if reference.name in reduced else None)
    everywhere = None
    if stability is not None and "tolerance" in c["stability"]:
        s = c["stability"]
        tolerance = float(s["tolerance"])
        sigma, width = hinge_keys(tolerance)
        if stability.sigma > sigma * (1 + 1e-9) or stability.width > width * (1 + 1e-9):
            raise ValueError(f"{control_path}: [stability] sigma and width must not exceed {sigma:g}, which holds a layer "
                             f"within the tolerance {tolerance:g} (stability.hinge_keys)")
        if tabulation is None or not radio.average_layers:
            raise ValueError(f"{control_path}: the stability rows at every delivered latitude are formed on the product's "
                             "reference, which needs [tabulation] and average_layers")
        limit, step = float(s["latitude_limit_deg"]), float(s["latitude_step_deg"])
        grid = np.linspace(-limit, limit, int(round(2 * limit / step)) + 1)
        # Every latitude the product delivers: its section's grid and the fit's own targets. The reference's own
        # latitude has no row: no wind changes the reference.
        latitudes = np.unique(np.concatenate([grid, [float(t.latitude_deg) for t in targets]]))
        everywhere = FieldStability(stability.sigma, stability.width, tolerance, composition, latitudes,
                                    float(reference.latitude_deg), np.asarray(wind["pressure_Pa"].values, dtype="float64"))
    return Problem(c["fit"]["name"], here, root, basis, prior, radio, gradients, wind, composition, gravity, rotation,
                   c["solve"]["tolerance_K"], c["solve"]["max_passes"], here / c["fit"]["output"], control_path,
                   float(c["robust"]["huber_threshold"]), stability, tabulation, everywhere, winds,
                   {name: root / e["manifest"] for name, e in entries.items() if "thermo" not in e}, base)


def reduce_again(problem: Problem, wind) -> None:
    """The profiles the fit reduces itself, reduced again under `wind`, the wind of a state (SPEC_24 section 11j
    item 2): a profile's temperature depends on the effective gravity under the wind at its own latitude, so at
    convergence the observed values stand under the fitted wind. Every pass's linearization begins here. The
    change of the observed values with the wind is in no row. What follows from the reference is made again: the
    stability rows' anchor and the fit's tabulated anchors. The prior stays linearized where `read_control` put it.
    Nothing is done where the wind is the one of the last reduction.

    A fit that reduces no profile still makes its tabulated anchors again: their heights are taken under the state's
    wind at each pressure (SPEC_24 section 11n), written here for them."""
    u = np.asarray(wind["u_total_ms"].values, dtype="float64")
    if problem.reduced_wind is not None and np.array_equal(u, problem.reduced_wind):
        return
    if not problem.manifests:
        if problem.tabulation is not None:
            here = problem.directory / "work_anchors"
            here.mkdir(parents=True, exist_ok=True)
            problem.tabulation.wind = cio.write(here / f"{problem.name}_state_wind.nc", wind, "wind", created_by=TOOL)
            problem.tabulation.anchors.clear()
            problem.reduced_wind = u.copy()
        return
    reduced = reduce_profiles(problem.manifests, problem.base, wind, problem.directory / "reduced", problem.root)
    radio = problem.radio
    for name, v in reduced.items():
        radio.profiles[name], radio.limit_Pa[name] = v["profile"], v["limit_Pa"]
        radio.observed[name] = {"pressure_mbar": v["profile"][0] / 100.0, "temperature_K": v["profile"][1],
                                "temperature_uncertainty_K": v["profile"][2]}
    if problem.first_reduced is None:
        problem.first_reduced = {name: v["profile"] for name, v in reduced.items()}
    problem.reduced_wind = u.copy()
    if radio.reference.name in reduced:
        p, T, _ = reduced[radio.reference.name]["profile"]
        if problem.stability is not None:
            problem.stability.anchor_p, problem.stability.anchor_lnT = p, np.log(T)
        if problem.tabulation is not None:
            problem.tabulation.under = reduced[radio.reference.name]["namelist"]
            problem.tabulation.anchors.clear()


def base_shear(problem: Problem) -> np.ndarray:
    """The base wind's shear on its own grid, `(pressure, latitude)`: its `du/dln p`."""
    x = np.log(problem.pressure)
    order = np.argsort(x)
    u = np.asarray(problem.wind["u_total_ms"].values, dtype="float64")
    out = np.empty((x.size, problem.lat.size))
    out[order] = np.gradient(u[:, order], x[order], axis=1).T
    return out


def wind_dataset(problem: Problem, state, sigma=None) -> xr.Dataset:
    out = problem.wind_out.copy(deep=True)
    u_ref = np.asarray(out["u_reference_ms"].values, dtype="float64")
    if problem.basis.n_ref:
        u_ref = problem.basis.reference_wind(state, problem.lat)
        out["u_reference_ms"].values[...] = u_ref
    u = u_ref[:, None] + problem.basis.wind_change(state, problem.lat, problem.pressure_out)
    out["u_total_ms"].values[...] = u
    out["u_shear_ms"].values[...] = u - u_ref[:, None]
    if sigma is not None:
        out["u_total_uncertainty_ms"].values[...] = sigma
        out["u_total_uncertainty_ms"].attrs.update({
            "long_name": "posterior standard deviation of the wind", "uncertainty_kind": "1sigma",
            "uncertainty_method": "the fit's posterior covariance (SPEC_19)"})
    out.attrs["vertical_structure"] = (f"the shear fitted on a B-spline basis (SPEC_19), epoch {problem.basis.epoch}; "
                                       + ("the reference wind fitted with it (SPEC_23)" if problem.basis.n_ref
                                          else "the reference wind held"))
    return out


@dataclass
class Pass:
    """One linearization."""

    state: np.ndarray
    products: dict
    blocks: solver.Blocks
    radio_block: solver.Blocks
    wind: xr.Dataset
    active: str = "none"      #: where the stability constraint is active at this linearization
    shared: np.ndarray = None  #: the radio's shared anchor term, on the first rows of `blocks`
    reference_term: object = None  #: the radio's `ReferenceTerm` at this linearization, or None
    observed: solver.Blocks = None   #: the observations' rows alone, where the one-sided rows are settled
    constraint: Constraint = None    #: the one-sided rows before the hinge, the targets' first, or None
    field_start: int = 0             #: the first of `constraint`'s rows that belongs to the delivered latitudes
    excess: np.ndarray = None        #: `d ln T / d ln p - kappa` of the product's section, `(latitude, layer)`
    rows: np.ndarray = None          #: the delivered latitudes' row of each `(latitude, layer)`, -1 for none
    offset_K: np.ndarray = None      #: the level offset the product's section was made with, by layer
    reference_margin: np.ndarray = None   #: the product's reference's own margins, by layer
    rounds: int = 0                  #: the rounds between Huber's weights and the settled rows in this pass's solve
    tested: bool = False             #: the tabulation tested at this linearization, and within its tolerance


def reference_edges(problem: Problem) -> np.ndarray:
    """The nodes of the forward wind grid that bound the layers the reference's own levels span entirely: the layers
    of the level offset and of every derived anchor."""
    nodes = np.sort(problem.pressure)
    p = problem.radio.profiles[problem.radio.reference.name][0]
    _, covered = layer_mean(np.log(p), np.log(nodes))
    k = np.flatnonzero(covered)
    if k.size == 0 or not np.array_equal(k, np.arange(k[0], k[-1] + 1)):
        raise ValueError("the reference does not span a contiguous run of the wind grid's layers")
    return nodes[k[0]:k[-1] + 2]


def ensure_anchors(problem: Problem, pool, counts) -> None:
    """The fit's anchor at each of `counts` points per layer, made where it is not yet: the reference as it is, not
    smoothed, its own rows kept, linear in `ln T` against `ln p` between them (SPEC_22 section 3b item 1), derived
    under the fit's directory."""
    tab = problem.tabulation
    missing = [n for n in counts if n not in tab.anchors]
    level = {"edges_Pa": reference_edges(problem)}
    jobs = [pool.submit(_anchor_job, (level, str(tab.manifest), str(problem.directory / "work_anchors"),
                                      f"{problem.name}_anchor_p{n}", problem.name, False, n, False,
                                      tab.under and str(tab.under), tab.wind and str(tab.wind), problem.basis.reading))
            for n in missing]
    for n, job in zip(missing, jobs):
        tab.anchors[n] = job.result()
        print(f"the fit's anchor at {n} point(s) per layer: {tab.anchors[n]['pressure_Pa'].size} levels", flush=True)


def submit_runs(problem: Problem, wind, work: Path, pool, points=None, tag="") -> list:
    """The targets' runs under `wind`, started: from each target's base run, or, with a tabulation, from the fit's
    anchor at `points` per layer (the fit's own unless given)."""
    anchor = None
    if problem.tabulation is not None:
        anchor = problem.tabulation.anchors[problem.tabulation.points if points is None else points]
    lists = [copy_run(t.run, f"{problem.name}{tag}_{i}", wind, work, problem.root, anchor, reading=problem.basis.reading)
             for i, t in enumerate(problem.radio.targets)]
    return [pool.submit(_run_job, namelist) for namelist in lists]


def layer_means(problem: Problem, products) -> dict:
    """Each target's delivered temperature as layer means in `ln p` on the wind grid's layers its rows use, those
    both the delivered and the observed profile span; NaN elsewhere."""
    edges = np.log(np.sort(problem.pressure))
    out = {}
    for target in problem.radio.targets:
        root = products[target.name].to_dataset(inherit=False)
        p = np.asarray(root["pressure_Pa"].values, dtype="float64")
        T = np.asarray(root["temperature_K"].values, dtype="float64")
        order = np.argsort(p)
        W, covered = layer_mean(np.log(p[order]), edges)
        _, observed = layer_mean(np.log(problem.radio.profiles[target.name][0]), edges)
        values = W @ T[order]
        values[~(covered & observed)] = np.nan
        out[target.name] = values
    return out


def truncation(fine: dict, coarse: dict) -> dict:
    """Each target's largest difference in layer mean temperature between two tabulations."""
    return {name: float(np.nanmax(np.abs(fine[name] - coarse[name]))) for name in fine}


def find_points(problem: Problem, state, pool) -> None:
    """The points per layer at `state` (SPEC_22 section 3b item 1): doubled from `FIRST_POINTS` until the targets' runs
    at `n` and at `n / 2` agree within the truncation tolerance on layer means."""
    tab = problem.tabulation
    wind = wind_dataset(problem, state)
    reduce_again(problem, wind)
    work = problem.directory / "work_tabulation"

    def means(n):
        jobs = submit_runs(problem, wind, work, pool, n, f"_p{n}")
        return lambda: layer_means(problem, {t.name: tree(job.result()) for t, job in zip(problem.radio.targets, jobs)})

    n = FIRST_POINTS
    ensure_anchors(problem, pool, (n // 2, n))
    started = {m: means(m) for m in (n // 2, n)}
    found = {m: get() for m, get in started.items()}
    while True:
        estimate = truncation(found[n], found[n // 2])
        tab.tests.append({"where": "the first pass", "points": n, "estimate_K": estimate})
        print(f"tabulation, the first pass: {n} against {n // 2} point(s) per layer, largest difference in layer mean T "
              + ", ".join(f"{k} {v:.3f} K" for k, v in estimate.items()) + f"; tolerance {tab.tolerance_K} K", flush=True)
        if max(estimate.values()) <= tab.tolerance_K:
            break
        n *= 2
        if n > MOST_POINTS:
            raise RuntimeError(f"the truncation tolerance {tab.tolerance_K} K is not met by {MOST_POINTS} points per layer")
        ensure_anchors(problem, pool, (n,))
        found[n] = means(n)()
    tab.points, tab.estimate_K = n, estimate
    shutil.rmtree(work, ignore_errors=True)


def check_points(problem: Problem, current, pool, where="the final state") -> bool:
    """The same test at one linearization: its runs against runs at half its points per layer."""
    tab = problem.tabulation
    ensure_anchors(problem, pool, (tab.points // 2,))
    work = problem.directory / "work_tabulation"
    jobs = submit_runs(problem, current.wind, work, pool, tab.points // 2, f"_p{tab.points // 2}")
    coarse = layer_means(problem, {t.name: tree(job.result()) for t, job in zip(problem.radio.targets, jobs)})
    estimate = truncation(layer_means(problem, current.products), coarse)
    tab.tests.append({"where": where, "points": tab.points, "estimate_K": estimate})
    tab.estimate_K = estimate
    current.tested = max(estimate.values()) <= tab.tolerance_K
    print(f"tabulation, {where}: {tab.points} against {tab.points // 2} point(s) per layer, largest difference in "
          "layer mean T " + ", ".join(f"{k} {v:.3f} K" for k, v in estimate.items()) + f"; tolerance {tab.tolerance_K} K",
          flush=True)
    shutil.rmtree(work, ignore_errors=True)
    return max(estimate.values()) <= tab.tolerance_K


def submit_product(problem: Problem, work: Path, pool, offset_K=None, points=None):
    """The product's reference for one pass, started: the fit's reference smoothed to the wind grid's layers with the
    level offset `offset_K` (none yet at a first pass), at its own points per layer unless given."""
    tab = problem.tabulation
    edges = reference_edges(problem)
    offset = np.zeros(edges.size - 1) if offset_K is None else np.asarray(offset_K, dtype="float64")
    if offset.size != edges.size - 1:
        raise ValueError("the level offset is not on the reference's layers")
    level = {"edges_Pa": edges, "offset_K": offset, "sd_K": None}
    return pool.submit(_anchor_job, (level, str(tab.manifest), str(work / "product"),
                                     f"{problem.name}_product" + ("" if points is None else f"_p{points}"), problem.name,
                                     True, (tab.product_points or tab.points) if points is None else points, True,
                                     tab.under and str(tab.under), tab.wind and str(tab.wind), problem.basis.reading))


def find_product_points(problem: Problem, wind, pool, offset_K=None, where="the first pass") -> None:
    """The product's reference's own points per layer under `wind` with the level offset `offset_K` (SPEC_24 section
    11n): the rule of `find_points` on the smoothed reference, doubled from the points it has (`FIRST_POINTS` at
    first) until the targets' runs from it at `n` and at `n / 2` agree within the truncation tolerance on layer
    means."""
    tab = problem.tabulation
    work = problem.directory / "work_tabulation"

    def means(counts):
        made = {n: submit_product(problem, work, pool, offset_K, n) for n in counts}
        jobs = {n: [pool.submit(_run_job, str(copy_run(t.run, f"{problem.name}_product_p{n}_{i}", wind, work, problem.root,
                                                       job.result(), reading=problem.basis.reading)))
                    for i, t in enumerate(problem.radio.targets)] for n, job in made.items()}
        return {n: layer_means(problem, {t.name: tree(job.result()) for t, job in zip(problem.radio.targets, runs)})
                for n, runs in jobs.items()}

    n = tab.product_points or FIRST_POINTS
    found = means((n // 2, n))
    while True:
        estimate = truncation(found[n], found[n // 2])
        tab.tests.append({"where": f"the product's reference, {where}", "points": n, "estimate_K": estimate})
        print(f"tabulation of the product's reference, {where}: {n} against {n // 2} point(s) per layer, largest "
              "difference in layer mean T " + ", ".join(f"{k} {v:.3f} K" for k, v in estimate.items())
              + f"; tolerance {tab.tolerance_K} K", flush=True)
        if max(estimate.values()) <= tab.tolerance_K:
            break
        n *= 2
        if n > MOST_POINTS:
            raise RuntimeError(f"the truncation tolerance {tab.tolerance_K} K is not met by the product's reference at "
                               f"{MOST_POINTS} points per layer")
        found.update(means((n,)))
    tab.product_points, tab.product_estimate_K = n, estimate
    shutil.rmtree(work, ignore_errors=True)


def submit_marches(problem: Problem, wind, work: Path, pool, anchor) -> list:
    """The product's section for one pass, started: `anchor` carried under `wind` to every delivered latitude by two
    marches, one toward each pole, as `casspian-section` makes a section."""
    latitudes = problem.everywhere.latitudes_deg
    limit = float(np.max(np.abs(latitudes)))
    jobs = []
    for target, side in ((-limit, latitudes < problem.everywhere.anchor_latitude_deg),
                         (limit, latitudes >= problem.everywhere.anchor_latitude_deg)):
        if side.any():
            namelist = copy_run(problem.radio.targets[0].run, f"{problem.name}_{'north' if target > 0 else 'south'}", wind,
                                work, problem.root, anchor, target, SECTION_DATUM_Pa, problem.basis.reading)
            jobs.append(pool.submit(_march_job, (str(namelist), latitudes[side])))
    return jobs


def gather_section(problem: Problem, jobs) -> tuple:
    """`(labels, pressure, temperature)` of the marches, the last two `(latitude, level)` on the delivered latitudes."""
    profiles = {}
    for job in jobs:
        profiles.update(job.result())
    latitudes = problem.everywhere.latitudes_deg
    labels = profiles[float(latitudes[0])]["label_pressure_Pa"]
    for latitude in latitudes:
        if not np.array_equal(profiles[float(latitude)]["label_pressure_Pa"], labels):
            raise ValueError(f"the levels at {latitude} deg differ from those at {latitudes[0]} deg")
    return (labels, np.stack([profiles[float(v)]["pressure_Pa"] for v in latitudes]),
            np.stack([profiles[float(v)]["temperature_K"] for v in latitudes]))


def linearize(problem: Problem, state, work: Path, pool, data=None, offset_K=None, wind_term_change=False) -> Pass:
    """The runs and the weights at `state`. `data`, for a synthetic case, replaces the observed `y`. `offset_K` is
    the level offset the product's section is made with, where the rows stand at every delivered latitude.

    The rows are written on the shear's coefficients and widened with zeros (`Basis.pad`): they carry the shear's
    change through the balance weight. The forward runs hold the wind term in full; its change with the state is
    not in the rows unless `wind_term_change` (`gradient.WindTermChange`; SPEC_24 section 11a item G), in the radio
    and one-sided rows, the reference wind's part included. Off by default (section 11i item 2): as built it fails
    its finite-difference check for a move of the reference wind, and the weight's own change with the wind, of the
    same order, is in no row. The gradient rows see the wind through the weights and the wind term, remade here
    from the wind."""
    basis = problem.basis
    wind = wind_dataset(problem, state)
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    reduce_again(problem, wind)
    if problem.tabulation is not None:
        ensure_anchors(problem, pool, (problem.tabulation.points,))
    runs = submit_runs(problem, wind, work, pool)
    made = None if problem.everywhere is None else submit_product(problem, work, pool, offset_K)
    products = {t.name: tree(job.result()) for t, job in zip(problem.radio.targets, runs)}
    first = products[problem.radio.targets[0].name].to_dataset(inherit=False)
    labels = np.asarray(first["pressure_label_Pa"].values, dtype="float64")
    centers = problem.gradients.placements()
    level_p = [layer_pressures(*center) for center in centers]
    flat_p = np.concatenate(level_p)
    cuts = np.cumsum([p.size for p in level_p])[:-1]
    marches = None
    if made is not None:
        made = made.result()
        marches = submit_marches(problem, wind, work, pool, made)
    all_p = np.concatenate([labels, flat_p])
    chunks = np.array_split(np.arange(all_p.size), WORKERS)
    jobs = [(wind, problem.composition, problem.gravity, problem.rotation, all_p[c], problem.lat.size) for c in chunks if c.size]
    unit = np.vstack(list(pool.map(_weight_job, jobs)))
    terms = np.vstack(list(pool.map(_term_job, [(wind, problem.gravity, problem.rotation, p) for p in flat_p])))
    unit_levels, terms_levels = np.split(unit[labels.size:], cuts), np.split(terms, cuts)
    at = {center: (unit_levels[k], terms_levels[k], center[0]) for k, center in enumerate(centers)}
    nodes = None if problem.stability is None else problem.pressure
    change = lambda isobars: None if not wind_term_change else WindTermChange.build(
        basis, problem.lat, isobars, problem.pressure_out,
        list(pool.map(_parts_job, [(wind, problem.gravity, problem.rotation, p) for p in isobars])))
    delivered = problem.radio.delivered(problem.basis, products, unit[:labels.size], problem.lat, nodes, change(labels))
    widen = lambda b: solver.Blocks(b.y, b.h, basis.pad(b.H), b.R, b.groups)
    radio_block = widen(problem.radio.block(problem.basis, products, unit[:labels.size], problem.lat, delivered,
                                            problem.pressure))
    gradient_block = widen(problem.gradients.block(problem.basis, state[:basis.size], at, problem.lat))
    parts = [radio_block, gradient_block]
    if problem.winds is not None:
        held = lambda lat: np.interp(lat, problem.lat, np.asarray(problem.wind["u_reference_ms"].values, dtype="float64"))
        parts.append(problem.winds.block(basis, state, problem.pressure, held))
    observed = solver.concatenate(parts)
    if data is not None:
        # A synthetic case replaces the observations, `data` one value per observation row; the constraint's rows
        # keep their own `y`.
        observed = solver.Blocks(np.asarray(data, dtype="float64"), observed.h, observed.H, observed.R, observed.groups)
    out = Pass(state, products, observed, radio_block, wind, "none", problem.radio.shared, problem.radio.reference_term,
               observed)
    if problem.stability is None:
        return out
    if problem.everywhere is None:
        out.blocks = solver.concatenate([observed, widen(problem.stability.block(delivered, problem.basis.size))])
    else:
        # The one-sided rows before the hinge, the targets' first, then every delivered latitude's.
        at_targets = problem.stability.constraint(delivered)
        s_labels, s_pressure, s_temperature = gather_section(problem, marches)
        # The section's isobars are labeled by its own anchor's reduced pressures, which are not the fit's anchor's
        # to round-off, so they get their own balance weights.
        chunks = np.array_split(np.arange(s_labels.size), WORKERS)
        s_unit = np.vstack(list(pool.map(_weight_job, [(wind, problem.composition, problem.gravity, problem.rotation,
                                                         s_labels[c], problem.lat.size) for c in chunks if c.size])))
        everywhere = problem.everywhere.constraint(problem.basis, problem.everywhere.latitudes_deg, s_labels, s_pressure,
                                              s_temperature, s_unit, problem.lat, change(s_labels))
        out.constraint = Constraint.join([at_targets, everywhere])
        out.constraint.D = basis.pad(out.constraint.D)
        out.field_start = at_targets.z.size
        out.excess, out.rows = problem.everywhere.excess.copy(), problem.everywhere.rows.copy()
        out.offset_K = None if offset_K is None else np.asarray(offset_K, dtype="float64").copy()
        out.reference_margin = np.asarray(made["margin"], dtype="float64")
        out.blocks = solver.concatenate([observed, out.constraint.block()])
    out.active = (problem.stability.report() + "; excess already in the anchor, not penalized: "
                  + problem.stability.report_source())
    return out


def settle(problem: Problem, current: Pass) -> tuple:
    """The solve of one pass, robust by Huber's rule: `(solution, weighted blocks, weights)`. Where the one-sided
    rows are kept before the hinge (`Pass.constraint`), they are settled first: within one linearization of the
    forward model the hinge is the only thing that is not linear, and the solve repeated on its own prediction does
    not converge for a narrow hinge. With Huber's weights held, the observations and the prior are a Gaussian in the
    state, and the rows are brought to their one minimum against it (`stability.settle`); the solve is then made
    with the hinge taken there, which gives the same state and the factors every later reading uses, and its weights
    are held for another round until the two agree. The pass's blocks become the settled ones."""
    if current.constraint is None:
        return solver.robust(problem.prior, current.state, current.blocks, problem.huber_threshold, exempt=(STABILITY,))
    constraint, state, observed = current.constraint, current.state, current.observed
    n = observed.y.size
    BDt = problem.prior.apply(constraint.D).T
    _, held, _ = solver.robust(problem.prior, state, observed, problem.huber_threshold)
    for round_ in range(1, ROUNDS + 1):
        free = solver.linearized(problem.prior, state, held)
        m = free.state - state
        CDt = BDt - free.BHt @ cho_solve(free.factor, held.H @ BDt)
        v, _ = one_sided.settle(constraint.D @ CDt, constraint.predicted(m), constraint.sigma, constraint.width, SETTLED)
        dx = m + CDt @ v
        blocks = solver.concatenate([observed, constraint.block(dx)])
        solution, weighted, weights = solver.robust(problem.prior, state, blocks, problem.huber_threshold,
                                                    exempt=(STABILITY,))
        moved = float(np.max(np.abs(constraint.D @ (solution.state - state - dx))))
        if moved < SETTLED * constraint.width:
            current.blocks, current.rounds = blocks, round_
            return solution, weighted, weights
        held = solver.Blocks(observed.y, observed.h, observed.H, weighted.R[:n, :n], observed.groups)
    raise RuntimeError(f"Huber's weights and the one-sided rows did not agree in {ROUNDS} rounds; the last differed by a slope "
                       f"of {moved:.3g}")


def offset_from(current: Pass, solution) -> np.ndarray:
    """The level offset by layer, in kelvin, read off one solve on `current` (as `level_offset` reads the final one):
    what the product's section of the following pass is made with. None where the radio rows are not layer means."""
    term = current.reference_term
    if term is None:
        return None
    q = term.pressure_Pa
    cross = np.zeros((q.size, solution.innovation.size))
    cross[:, :term.rows] = term.cross(q)
    mean, _ = solver.shared_posterior(solution, cross, term.covariance(q, q))
    W, _ = term.layers()
    return (W * term.temperature_K[None, :]) @ mean


def on_grid(current: Pass, values) -> np.ndarray:
    """One value per delivered latitude's row of `current`, on the `(latitude, layer)` grid."""
    out = np.full(current.rows.shape, np.nan)
    there = current.rows >= 0
    out[there] = np.asarray(values)[current.rows[there]]
    return out


def outcome(problem: Problem, excess, watched=None) -> dict:
    """The stability outcome on a section's `excess` (SPEC_22 v0.7 section 3b item 2): the count of layers of the
    wind grid over the adiabat, and the least stable layer, the largest excess. `ok` where none is over and the least
    stable is within the tolerance of the adiabat, so that something binds; where no layer was over or would be
    without the rows (`watched` empty) nothing need bind. Reported and not bounded: how far past the adiabat the
    `watched` layers are, those over it at the linearization before or in its solve without the rows."""
    field = problem.everywhere
    over = np.isfinite(excess) & (excess > 0.0)
    i, k = np.unravel_index(int(np.nanargmax(excess)), excess.shape)
    past = 0.0
    if watched is not None and (watched & np.isfinite(excess)).any():
        past = float(max(0.0, np.max(-excess[watched & np.isfinite(excess)])))
    return {"layers": int(np.isfinite(excess).sum()), "over": int(over.sum()), "latitudes_over": int(over.any(axis=1).sum()),
            "largest_excess": float(excess[i, k]), "at_latitude_deg": float(field.latitudes_deg[i]),
            "at_pressure_Pa": (float(field.nodes[k]), float(field.nodes[k + 1])),
            "watched": 0 if watched is None else int(watched.sum()), "overshoot": past,
            "ok": bool(not over.any() and (excess[i, k] >= -field.tolerance or watched is None or not watched.any()))}


def describe_outcome(o: dict) -> str:
    return (f"{o['over']} of {o['layers']} delivered layers over the adiabat at {o['latitudes_over']} latitudes, the largest "
            f"excess {o['largest_excess']:+.5f} at {o['at_latitude_deg']:.2f} deg, {o['at_pressure_Pa'][0] / 100:.0f} to "
            f"{o['at_pressure_Pa'][1] / 100:.0f} mbar (the least stable layer); of the {o['watched']} layers that were over "
            f"it or would be without the rows, the farthest past it {o['overshoot']:.5f}")


def _delivered(products, radio):
    return {t.name: np.asarray(products[t.name].to_dataset(inherit=False)["temperature_K"].values, dtype="float64")
            for t in radio.targets}


@dataclass
class Fit:
    state: np.ndarray
    solution: solver.Solution
    last: Pass                 #: the linearization the solution and its diagnostics stand on
    final: Pass                #: the runs at the final state
    changes_K: list
    passes: int
    weights: np.ndarray = None   #: Huber's weights on the last linearization, 1 where untouched
    weighted: solver.Blocks = None
    sigma_wind: np.ndarray = None
    outcomes: list = field(default_factory=list)   #: the stability outcome at every linearization of the passes
    watched: np.ndarray = None   #: the layers followed for overshoot at the final linearization
    reference_winds: list = field(default_factory=list)   #: the reference wind at the start and after every pass


def iterate(problem: Problem, start, work: Path, pool, data=None, offset_K=None) -> Fit:
    """Solve, rebuild, rerun, relinearize, until the delivered temperatures settle. SPEC_19 section 1
    item 5. The first pass stands at `start`.

    Under the v0.3 budget plain passes swing from pass to pass and had not settled by pass 8, so a pass whose
    solve would still move the delivered temperature by the tolerance or more takes an Anderson(1) step, the
    solve mixed with the one before it. A fixed point of the acceleration is a fixed point of the plain pass:
    the route changes, the equations do not. An accelerated step can land near-still by chance, so it cannot end
    the iteration: only a plain step that changes the delivered temperature by under the tolerance does, and
    the fit returned is that plain solve.

    Where the rows stand at every delivered latitude, the product's section of each linearization is made with the
    level offset read off the solve before it (`offset_K` for the first), mixed as the state is on an accelerated
    step, and a plain step ends the iteration only if the stability outcome also holds at the linearization it leads
    to (`outcome`)."""
    state = np.asarray(start, dtype="float64")
    current = linearize(problem, state, work, pool, data, offset_K)
    changes, outcomes = [], []
    reference = [problem.basis.reference_wind(state, problem.lat)] if problem.basis.n_ref else []
    if problem.everywhere is not None:
        outcomes.append(outcome(problem, current.excess))
        print(f"stability at the first linearization: {describe_outcome(outcomes[-1])}; the product's reference itself, "
              f"smallest margin {current.reference_margin.min():+.5f}", flush=True)
    residual_before, solve_before, offset_before = None, None, None
    for count in range(1, problem.max_passes + 1):
        solution, weighted, weights = settle(problem, current)
        blocks = current.blocks
        residual = solution.state - state
        offset, watched = None, None
        if problem.everywhere is not None:
            print(f"pass {count} solve: {current.rounds} round(s) between Huber's weights and the settled rows; "
                  f"{int((blocks.groups == STABILITY).sum())} one-sided rows live", flush=True)
            offset = offset_from(current, solution)
            # The layers to follow: over the adiabat here, or over it in the solve without any one-sided row.
            free, _, _ = solver.robust(problem.prior, state, current.observed, problem.huber_threshold)
            without = on_grid(current, current.constraint.predicted(free.state - state)[current.field_start:])
            with np.errstate(invalid="ignore"):
                watched = (current.excess > 0.0) | (without > 0.0)
        moved = blocks.H @ residual
        parts = solver.cost_parts(problem.prior, state, weighted, solution, current.shared)
        print(f"pass {count} solve, the cost's parts before -> after: " + "; ".join(
            f"{k} {parts['before'][k]:.4g} -> {parts['after'][k]:.4g}" for k in parts["before"])
            + f"; total {sum(parts['before'].values()):.5g} -> {sum(parts['after'].values()):.5g}", flush=True)
        expected = max(float(np.max(np.abs(moved[blocks.groups == t.name] * np.exp(blocks.y[blocks.groups == t.name]))))
                       for t in problem.radio.targets)
        plain = residual_before is None or expected < problem.tolerance_K
        following_offset = offset
        if plain:
            following_state = solution.state
        else:
            step = residual - residual_before
            mix = float(residual @ step / (step @ step))
            following_state = solution.state - mix * (solution.state - solve_before)
            if offset is not None:
                following_offset = offset - mix * (offset - offset_before)
        residual_before, solve_before, offset_before = residual, solution.state, offset
        following = linearize(problem, following_state, work, pool, data, following_offset)
        while problem.tabulation is not None and not check_points(problem, following, pool, f"after pass {count}"):
            # The shear has grown past what this tabulation resolves: the same state at twice the points.
            problem.tabulation.points *= 2
            if problem.tabulation.points > MOST_POINTS:
                raise RuntimeError(f"the truncation tolerance is not met by {MOST_POINTS} points per layer")
            ensure_anchors(problem, pool, (problem.tabulation.points,))
            print(f"the passes go on at {problem.tabulation.points} points per layer", flush=True)
            following = linearize(problem, following_state, work, pool, data, following_offset)
        now, before = _delivered(following.products, problem.radio), _delivered(current.products, problem.radio)
        if all(now[k].shape == before[k].shape for k in now):
            change = {k: float(np.nanmax(np.abs(now[k] - before[k]))) for k in now}
        else:
            # The tabulation changed in this pass, so the levels differ: the change on the wind grid's layer means,
            # which holds the change of tabulation as well as the step's.
            change = truncation(layer_means(problem, following.products), layer_means(problem, current.products))
        changes.append(change)
        if problem.basis.n_ref:
            reference.append(problem.basis.reference_wind(following_state, problem.lat))
            print(f"pass {count}: the reference wind moved by at most {np.max(np.abs(reference[-1] - reference[-2])):.2f} m/s "
                  "from the state before", flush=True)
        print(f"pass {count} ({'plain' if plain else f'Anderson {mix:+.3f}'}): the solve's linear change in T "
              f"{expected:.3f}; largest change in delivered T {change}; stability active at {current.active}", flush=True)
        stable = True
        if problem.everywhere is not None:
            outcomes.append(outcome(problem, following.excess, watched))
            stable = outcomes[-1]["ok"]
            print(f"pass {count}, stability at the linearization it leads to: {describe_outcome(outcomes[-1])}"
                  f"{'' if stable else '; the outcome does not hold yet'}", flush=True)
        last = current
        state, current = following_state, following
        if problem.tabulation is not None:
            # Where a long fit stands, should it have to be taken up again (`run`'s `start` and `start_offset_K`).
            np.savez(problem.directory / "work_anchors" / "checkpoint.npz", state=state, points=problem.tabulation.points,
                     product_points=problem.tabulation.product_points,
                     offset_K=np.empty(0) if current.offset_K is None else current.offset_K)
        if plain and max(change.values()) < problem.tolerance_K and stable:
            return Fit(state, solution, last, current, changes, count, weights, weighted, None, outcomes, watched,
                       reference)
    raise RuntimeError(f"not converged in {problem.max_passes} passes; the changes {changes}")


def wind_sigma(problem: Problem, solution) -> np.ndarray:
    """The posterior standard deviation of the wind on the files' grid, `(latitude, pressure)`."""
    lat_part = problem.basis.lat_matrix(problem.lat)
    x_part = problem.basis.x_integral(problem.pressure_out)
    variance = np.empty((problem.lat.size, problem.pressure_out.size))
    for j in range(problem.pressure_out.size):
        matrix = problem.basis.row(lat_part, np.repeat(x_part[j:j + 1], problem.lat.size, axis=0))
        if problem.basis.n_ref:
            # The whole wind: the reference wind's own part with the shear's (SPEC_23 section 4 deliverable 4).
            matrix = np.hstack([matrix, problem.basis.ref_matrix(problem.lat)])
        variance[:, j] = solver.posterior_variance(problem.prior, solution, matrix)
    return np.sqrt(np.maximum(variance, 0.0))


def size_systematic(problem: Problem, fit: Fit) -> dict:
    """Each temperature-row group's systematic part, sized on the fit's last linearization to bring the group's weighted
    misfit to its expected value (SPEC_21 section 1 item 7). Zero for a group at or below it."""
    blocks = fit.weighted
    innovation = fit.solution.innovation
    sizes = {}
    for level in problem.gradients.levels:
        shape = problem.gradients.shape(level.name, problem.lat)
        sizes[level.name] = solver.systematic_term(problem.prior, blocks, innovation, level.name, shape)
    return sizes


def write_wind(problem: Problem, fit: Fit, record: dict = None) -> Path:
    fit.sigma_wind = wind_sigma(problem, fit.solution)
    out = wind_dataset(problem, fit.state, fit.sigma_wind)
    out.attrs["title"] = (f"{problem.name}: the wind fitted to the radio targets and IRIS gradients (SPEC_19, SPEC_21)"
                          + (", and to the winds at a level, the reference wind with it (SPEC_23)" if problem.basis.n_ref
                             else ""))
    out.attrs["epoch_of_fit"] = problem.basis.epoch
    out.attrs["input_hashes"] = cio.input_hashes([problem.control_path], problem.output)
    for key, value in (record or {}).items():
        out.attrs[key] = value
    cio.history_append(out, f"{TOOL}: {fit.passes} passes; largest last change in delivered T "
                            f"{max(fit.changes_K[-1].values()):.3f} K")
    return cio.write(problem.output, out, "wind", created_by=TOOL)


def level_offset(problem: Problem, fit: Fit, withheld=None) -> dict:
    """The level offset `Lambda(p)` by layer of the forward wind grid, in kelvin, with its posterior covariance
    (SPEC_22 section 1 item 1): the reference's error, which the fit integrates out with a flat prior, read off from
    the solve at the final state and reversed in sign, so that the reference plus `Lambda` is the zonal mean at the
    reference. Carried in `T`: a layer's value is the layer mean of `T` times the offset in `ln T` over the
    reference's own levels. None where the radio rows are not layer means.

    `withheld` names a profile to leave out: a target's rows are dropped, and for the reference its own data are,
    which leaves its error with a flat prior (`solver.leave_out_shared`); the dictionary's `solution` is then the
    full solve's, not the withheld one's."""
    term = fit.final.reference_term
    if term is None:
        return None
    solution, weighted, _ = settle(problem, fit.final)
    blocks = fit.final.blocks
    q = term.pressure_Pa
    cross = np.zeros((q.size, blocks.y.size))
    cross[:, :term.rows] = term.cross(q)
    covariance = term.covariance(q, q)
    if withheld == problem.radio.reference.name:
        withheld_solution, scale = solver.leave_out_shared(problem.prior, weighted, solution.innovation, fit.final.shared)
        mean, posterior = solver.shared_posterior(withheld_solution, scale * cross, scale * covariance)
    else:
        if withheld is not None:
            keep = weighted.groups != withheld
            if keep.all():
                raise ValueError(f"no profile {withheld!r} to withhold")
            solution = solver.solve(problem.prior, weighted.H[keep], weighted.R[np.ix_(keep, keep)], solution.innovation[keep])
            cross = cross[:, keep]
        mean, posterior = solver.shared_posterior(solution, cross, covariance)
    W, index = term.layers()
    kelvin = W * term.temperature_K[None, :]
    edges = np.exp(term.edges)
    return {"pressure_top_Pa": edges[index], "pressure_bottom_Pa": edges[index + 1],
            "level_offset_K": kelvin @ mean, "covariance_K2": kelvin @ posterior @ kelvin.T,
            "prior_covariance_K2": kelvin @ term.covariance(q, q) @ kelvin.T,
            "reference_temperature_K": W @ term.temperature_K, "solution": solution, "weighted": weighted}


def write_level(problem: Problem, fit: Fit) -> Path:
    """`<fit name>_level.nc` beside the wind (SPEC_22 section 1 item 7): a product of the fit, not a kind."""
    level = level_offset(problem, fit)
    if level is None:
        return None
    reference = problem.radio.reference
    path = problem.directory / f"{problem.name}_level.nc"
    layer = ("layer",)
    out = xr.Dataset({
        "pressure_top_Pa": (layer, level["pressure_top_Pa"],
                            {"units": "Pa", "long_name": "the layer's upper edge, a node of the forward wind grid"}),
        "pressure_bottom_Pa": (layer, level["pressure_bottom_Pa"],
                               {"units": "Pa", "long_name": "the layer's lower edge, a node of the forward wind grid"}),
        "level_offset_K": (layer, level["level_offset_K"], {
            "units": "K", "long_name": "the level offset Lambda: the offset at the reference that takes it to the zonal mean, "
                                       "the posterior mean of the reference's error reversed in sign, the layer's mean"}),
        "level_offset_sd_K": (layer, np.sqrt(np.maximum(np.diag(level["covariance_K2"]), 0.0)), {
            "units": "K", "long_name": "posterior standard deviation of the level offset", "uncertainty_kind": "1sigma"}),
        "level_offset_prior_sd_K": (layer, np.sqrt(np.diag(level["prior_covariance_K2"])), {
            "units": "K", "long_name": "the reference's own error in the layer, stated and representativeness: the offset's "
                                       "standard deviation before the other profiles bear on it"}),
        "level_offset_covariance_K2": (("layer", "layer_other"), level["covariance_K2"], {
            "units": "K2", "long_name": "posterior covariance of the level offset between layers"}),
        "reference_temperature_K": (layer, level["reference_temperature_K"], {
            "units": "K", "long_name": "the reference's layer mean temperature in ln p, without the offset"}),
    })
    out.attrs.update({
        "title": f"{problem.name}: the level offset of the fit's reference (SPEC_22)",
        "fit": problem.name,
        "epoch_of_fit": problem.basis.epoch,
        "reference": reference.name,
        "reference_latitude_planetocentric_deg": float(reference.latitude_deg),
        "reference_thermo": Path(reference.thermo).name,
        "layers": "the layers of the forward wind grid that the reference's levels span entirely",
        "carried_in": "temperature: the same number of kelvin at every latitude under the fit's wind",
        "file_kind": "a product of the fit beside its wind; not a CASSPIAN kind, no schema (SPEC_22 section 1 item 7)",
        "input_hashes": cio.input_hashes([problem.control_path, Path(reference.thermo)]
                                         + ([Path(reference.uncertainty)] if reference.uncertainty else []), path),
        "created_by": f"{TOOL} {cio.package_version()}",
        "created_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "casspian_git_commit": cio.git_commit(),
    })
    if problem.tabulation is not None:
        # What `casspian-level-reference` reads: the points per layer the product's reference found by the fit's rule
        # (SPEC_22 section 3b item 1; SPEC_24 section 11n: each tabulated profile its own). The fit's anchor's, the
        # reference as it is, are in the wind file.
        tab = problem.tabulation
        out.attrs.update({
            "points_per_layer": np.int32(tab.product_points),
            "truncation_tolerance_K": tab.tolerance_K,
            "truncation_estimate_K": ", ".join(f"{k} {v:.4f}" for k, v in tab.product_estimate_K.items()),
            "truncation_estimate": f"runs from the product's reference at {tab.product_points} against "
                                   f"{tab.product_points // 2} points per layer under the final wind, the largest "
                                   "difference in layer mean temperature at each target"})
    cio.history_append(out, f"{TOOL}: the level offset read off after the solve at the final state, {out.sizes['layer']} layers")
    out.to_netcdf(path, engine="netcdf4")
    return path


def verify_product(problem: Problem, fit: Fit, offset_K, pool) -> dict:
    """The stability outcome of the product as it will be delivered: the fit's final wind with the level offset
    `offset_K`, its section made as a pass makes it."""
    work = problem.directory / "work_product"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    made = submit_product(problem, work, pool, offset_K).result()
    _, pressure, temperature = gather_section(problem, submit_marches(problem, fit.final.wind, work, pool, made))
    excess = problem.everywhere.measure(pressure, temperature)
    shutil.rmtree(work, ignore_errors=True)
    return outcome(problem, excess, fit.watched)


def run(control_path, pool=None, start=None, write=True, start_offset_K=None) -> tuple:
    """The fit, its IRIS systematic parts sized, and the fit again once from there. Returns the problem, the final
    fit and a record: the first fit, the sizes, and the consistency of each fit.

    With a tabulation the points per layer are found first, at the starting state, and tested again at the final
    state; with the rows at every delivered latitude the product is made once more with the level offset as it is
    written and its stability outcome tested. A test that fails sends the fit back to its passes (SPEC_22 section 3b
    items 1 and 2)."""
    problem = read_control(control_path)
    own = pool is None
    pool = pool or ProcessPoolExecutor(max_workers=WORKERS)
    work = problem.directory / "work"
    try:
        if start is None:
            start = problem.basis.project(base_shear(problem), problem.lat, problem.pressure)
            if problem.basis.n_ref:
                # Where the passes start: the base run's reference wind on the basis (also the prior's mean).
                start = np.concatenate([start, problem.basis.project_reference(
                    np.asarray(problem.wind["u_reference_ms"].values, dtype="float64"), problem.lat)])
        if problem.tabulation is not None:
            shutil.rmtree(problem.directory / "work_anchors", ignore_errors=True)
            find_points(problem, start, pool)
            if problem.everywhere is not None:
                find_product_points(problem, wind_dataset(problem, start), pool, start_offset_K)
        first = iterate(problem, start, work, pool, offset_K=start_offset_K)
        before = solver.consistency(first.weighted, first.solution, exclude=(STABILITY,))
        sizes = size_systematic(problem, first)
        print("IRIS systematic parts, per radian: " + ", ".join(f"{k} {v:.4g}" for k, v in sizes.items()), flush=True)
        problem.gradients.size(sizes)
        fit = (iterate(problem, first.state, work, pool, offset_K=first.final.offset_K) if problem.gradients.systematic
               else first)
        outcomes, product = list(first.outcomes) + ([] if fit is first else list(fit.outcomes)), None
        for _ in range(FINAL_TRIES):
            again = None
            if problem.tabulation is not None and not fit.final.tested and not check_points(problem, fit.final, pool):
                problem.tabulation.points *= 2
                if problem.tabulation.points > MOST_POINTS:
                    raise RuntimeError(f"the truncation tolerance is not met by {MOST_POINTS} points per layer")
                ensure_anchors(problem, pool, (problem.tabulation.points,))
                print(f"the final state fails the truncation test; the passes go on at {problem.tabulation.points} points "
                      "per layer", flush=True)
                again = fit.final.offset_K
            elif problem.tabulation is not None and fit.final.reference_term is not None:
                # The product's reference with the level offset as written, by the same rule.
                written = level_offset(problem, fit)["level_offset_K"]
                find_product_points(problem, fit.final.wind, pool, written, "the final state")
            if again is None and problem.everywhere is not None:
                written = level_offset(problem, fit)["level_offset_K"]
                product = verify_product(problem, fit, written, pool)
                print(f"stability of the product, the final wind with the level offset as written: {describe_outcome(product)}",
                      flush=True)
                if not product["ok"]:
                    print("the product fails the stability outcome; the passes go on with that offset", flush=True)
                    again = written
            if again is None:
                break
            fit = iterate(problem, fit.state, work, pool, offset_K=again)
            outcomes += list(fit.outcomes)
        else:
            raise RuntimeError(f"the tests at the final state still fail after {FINAL_TRIES} returns to the passes")
        after = solver.consistency(fit.weighted, fit.solution, exclude=(STABILITY,))
    finally:
        if own:
            pool.shutdown()
    record = {"first": first, "sizes": sizes, "before": before, "after": after, "outcomes": outcomes, "product": product}
    if write:
        write_wind(problem, fit, {
            "iris_systematic_per_rad": ", ".join(f"{k} {v:.6g}" for k, v in sizes.items()),
            "iris_systematic_latitude_correlation": ", ".join(
                f"{v.name} {v.systematic_length_deg:g} deg {v.systematic_form}" for v in problem.gradients.levels),
            "passes": f"first fit {first.passes}, second fit {fit.passes if fit is not first else 0}",
            **({} if problem.tabulation is None else {"points_per_layer": np.int32(problem.tabulation.points)}),
            **({} if product is None else {
                "stability": f"rows at {problem.everywhere.latitudes_deg.size} delivered latitudes against the dry adiabat for "
                             f"normal hydrogen, tolerance {problem.everywhere.tolerance:g}; the product: {describe_outcome(product)}"})})
        record["level"] = write_level(problem, fit)
    return problem, fit, record


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog=TOOL, description="Fit the wind to its observations; write kind W.")
    parser.add_argument("control", help="path to the fit's TOML control file")
    args = parser.parse_args(argv)
    problem, fit, record = run(args.control)
    if record.get("level") is not None:
        print(f"wrote {record['level']}: the level offset by layer")
    if problem.tabulation is not None:
        print(f"tabulation: the fit's anchor {problem.tabulation.points} points per layer; the estimated truncation at "
              "the final state " + ", ".join(f"{k} {v:.3f} K" for k, v in problem.tabulation.estimate_K.items())
              + f"; the product's reference {problem.tabulation.product_points}")
    if record.get("product") is not None:
        print(f"stability of the product: {describe_outcome(record['product'])}")
    print(f"wrote {problem.output}: first fit {record['first'].passes} passes, second fit {fit.passes} passes, "
          f"last changes {fit.changes_K[-1]}")
    for name, check in (("before the systematic parts", record["before"]), ("after", record["after"])):
        print(f"misfit over expected, {name}: " + ", ".join(f"{k} {v['ratio']:.2f}" for k, v in check.items()))
    down = fit.weights < 1.0
    print(f"Huber's rule downweighted {int(down.sum())} of {down.size} rows; the smallest weight {float(fit.weights.min()):.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
