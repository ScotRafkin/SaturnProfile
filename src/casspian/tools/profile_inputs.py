"""What a profile's stage two shares: kind D from a raw bundle's geodesy, and the reduction manifest.

SPEC_18 v0.3 section 5, the general part of what was `tools/lindal/build_inputs.py`. The source's own
stage two reads its table and writes kind T; everything here operates on the standard form and is
called by every source's tool. A raw bundle's `scalars/geodesy` group and its two surface subgroups
are that form.

**A traced profile's stage two** (`build_traced_inputs`, SPEC_24 section 11a, moved from
`tools/lindal/build_profile_raw.py`) serves any profile given as temperature against pressure in a raw
bundle's `table1` group: kind D, the label latitude, heights, the temperature uncertainty, kind T and the
manifest. With it are the traced table's reader, the insertion of a level, the hydrostatic height and the
radio error rule (SPEC_21 section 1 item 5; SPEC_24 section 4).

Manuscript equations implemented: none. The one physical value here is `SIGMA_BOUNDARY_K`, with its basis.
"""

from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr

from casspian.lib import io as cio
from casspian.lib.composition import mean_molar_mass
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.lib.gravity import g_eff_vector
from casspian.refrac.anchor import freeze_anchor, geoid_setup
from casspian.lib.control import (
    ANCHOR_QUANTITY_FOR_RULE,
    ControlFileError,
    load_section,
)
from casspian.lib.schema import WRITER_FILLED_GLOBALS, CasspianSchemaError

SECTION_KEYS = {
    # SPEC_01 v0.26: required, no default; written into kinds T and D.
    "raw_bundle": True,
    "prefix": False,      # optional (SPEC_24 section 1 item 5): `slug` gives the name without it
    "description": True,
    "thermo_output": True,
    "geodesy_output": True,
    "manifest": True,
    "product": True,
    "gravity_file": True,
    "rotation_file": True,
    "wind_file": True,
    "composition_file": True,
    "anchor_isobar_Pa": True,
    "fixed_point_tolerance_deg": True,
    "max_iterations": True,
    "geoid_anchor_surface_Pa": True,
    "geoid_anchor_quantity": True,
    "geoid_anchor_rule": True,
    "geoid_convergence_m": True,
    # SPEC_01 v0.20 Step 9 amendment: carried into the manifest's [diagnostics] section.
    "diagnostics_figures": False,
    "diagnostics_format": False,
    "diagnostics_dpi": False,
}

#: Attributes that record the writing of a file rather than its content. A kind T or D file
#: that differs from what this run would write only in these is the same file, verified and
#: kept (SPEC_01 v0.20 Step 9): the control file hash changes whenever a manifest choice does.
_WRITING_ATTRIBUTES = frozenset(WRITER_FILLED_GLOBALS) | {"history", "control_file",
                                                        "input_hashes"}

PATH_KEYS = (
    "raw_bundle", "thermo_output", "geodesy_output", "manifest",
    "gravity_file", "rotation_file", "wind_file", "composition_file",
)

#: The four files the other tools wrote, with the kind each must validate as.
COMPANIONS = (
    ("gravity_file", "gravity"),
    ("rotation_file", "rotation"),
    ("wind_file", "wind"),
    ("composition_file", "composition"),
)


def _content(dataset, written):
    """`dataset` with the writing attributes dropped, and with only the globals in `written`.

    SPEC_R1: a global this tool no longer writes (`role`, `thermo_instance` and the source profile
    set) is not content, so a file written before SPEC_R1 that still carries one is kept.
    """
    kept = dataset.copy()
    kept.attrs = {k: v for k, v in dataset.attrs.items()
                  if k not in _WRITING_ATTRIBUTES and k in written}
    return kept


def write_unless_unchanged(path: Path, dataset, kind: str, tool: str) -> Path:
    """Write kind T or D, unless the file on disk already holds exactly this content.

    SPEC_01 v0.20 Step 9: a manifest choice changes nothing in kinds T and D, so they are
    verified and kept rather than rewritten, and their hashes and commits stand.
    """
    if path.exists():
        try:
            handle = cio.read(path, kind)
            try:
                existing = handle.load()
            finally:
                handle.close()
        except CasspianSchemaError:
            existing = None
        written = set(dataset.attrs)
        if existing is not None and _content(existing, written).identical(
                _content(dataset, written)):
            print(f"kept {path}: content unchanged, verified against what this run would write")
            return path
    return cio.write(path, dataset, kind, created_by=tool)


def attrs(units, long_name, provenance, **extra):
    out = {"units": units, "long_name": long_name, "provenance": provenance}
    for key, value in extra.items():
        if value is None or (isinstance(value, str) and not value):
            continue
        out[key] = value
    return out


def read_control(control_path, section: str) -> dict:
    """The stage two section of a build file, with its anchor and diagnostics choices checked."""
    control = load_section(control_path, section, SECTION_KEYS, path_keys=PATH_KEYS)
    expected_quantity = ANCHOR_QUANTITY_FOR_RULE.get(control["geoid_anchor_rule"])
    if expected_quantity is None or control["geoid_anchor_quantity"] != expected_quantity:
        raise ControlFileError(
            f"{control_path}: [{section}] geoid_anchor_rule = {control['geoid_anchor_rule']!r} "
            f"and geoid_anchor_quantity = {control['geoid_anchor_quantity']!r} do not belong "
            f"together; the manifest rules are {dict(ANCHOR_QUANTITY_FOR_RULE)} (SPEC_00 "
            "section 7.1 v0.15)."
        )
    if control.get("diagnostics_figures") and not all(
            k in control for k in ("diagnostics_format", "diagnostics_dpi")):
        raise ControlFileError(
            f"{control_path}: [{section}] diagnostics_figures = true needs diagnostics_format "
            "and diagnostics_dpi; no default is declared for them."
        )
    return control


def slug(control) -> str:
    """The profile's name: `prefix` where the section gives one, else the leading part the names of its kind T,
    manifest and product share (SPEC_24 section 1 item 5)."""
    if control.get("prefix"):
        return control["prefix"]
    names = [Path(control[key]).name for key in ("thermo_output", "manifest", "product")]
    shared = os.path.commonprefix(names).rstrip("_")
    if not shared:
        raise ControlFileError(f"the output names {names} share no leading part to name the profile by; give "
                               "them one or state a prefix")
    return shared


def provenance(raw_path, control_path, product) -> dict:
    """SPEC_00 v0.18 section 5: every path recorded relative to the file that records it."""
    return {
        "raw_bundle": cio.input_hash_entry(raw_path, product),
        "input_hashes": cio.input_hashes([raw_path, control_path], product),
        "control_file": cio.input_hash_entry(control_path, product),
    }


def check_companions(control) -> None:
    """The four companions must already exist and validate."""
    for key, kind in COMPANIONS:
        path = Path(control[key])
        if not path.exists():
            raise ControlFileError(
                f"{path} does not exist. Step 9 completes the directory; it does not build "
                f"the kind {kind} file. Run its tool first."
            )
        handle = cio.read(path, kind)
        try:
            cio.input_hash_entry(path, Path(control["manifest"]))
        finally:
            handle.close()


def season_of(source) -> dict:
    """SPEC_01 v0.25 Step 9: kinds T and D carry the observation's date and season."""
    return {
        "epoch": str(source["observation_date"]),
        "solar_longitude_deg": float(source["solar_longitude_deg"]),
        "solar_longitude_source": str(source["solar_longitude_source"]),
    }


def write_geodesy(control, control_path, raw_path, tool: str) -> Path:
    """Kind D from the raw bundle's `scalars/geodesy` group.

    The group's own `citation`, where it has one, is the source of the surfaces: a profile may
    take its surfaces from another paper's fit (SPEC_18 section 1 item 7).
    """
    prefix = slug(control)
    geodesy_output = Path(control["geodesy_output"])
    raw = cio.read(raw_path, "raw")
    try:
        source = dict(raw["scalars/source"].attrs)
        geodesy = dict(raw["scalars/geodesy"].attrs)
        surfaces = {
            "surface_100mbar": dict(raw["scalars/geodesy/surface_100mbar"].attrs),
            "surface_1bar": dict(raw["scalars/geodesy/surface_1bar"].attrs),
        }
    finally:
        raw.close()

    order = ["surface_100mbar", "surface_1bar"]

    def column(key, scale=1.0):
        return np.array([float(surfaces[s][key]) * scale for s in order], dtype="float64")

    residual_range = np.asarray(geodesy["fit_residual_km"], dtype="float64") * 1e3
    citation = geodesy.get("citation", source["citation"])
    geodesy_ds = xr.Dataset(
        {
            "radius_equatorial_m": (("surface",), column("radius_equatorial_km", 1e3),
                                    attrs("m", "fitted equatorial radius", "derived")),
            "radius_equatorial_uncertainty_m": (
                ("surface",), column("radius_equatorial_unc_km", 1e3),
                attrs("m", "uncertainty on the equatorial radius", "derived",
                      uncertainty_kind="1sigma")),
            "radius_polar_m": (("surface",), column("radius_polar_mean_km", 1e3),
                               attrs("m", "fitted mean polar radius, the anchor of the "
                                     "construction", "derived")),
            "radius_polar_uncertainty_m": (
                ("surface",), column("radius_polar_mean_unc_km", 1e3),
                attrs("m", "uncertainty on the mean polar radius", "derived",
                      uncertainty_kind="1sigma")),
            "oblateness": (("surface",), column("oblateness"),
                           attrs("1", "fitted oblateness", "derived")),
            "oblateness_uncertainty": (("surface",), column("oblateness_unc"),
                                       attrs("1", "uncertainty on the oblateness", "derived",
                                             uncertainty_kind="1sigma")),
            # The source gives a range across its fits, not a value per surface, so the
            # per surface variable is NaN and the range is an attribute. SPEC_00 section 5:
            # NaN is the honest statement of no information at that location.
            "fit_residual_m": (("surface",), np.full(len(order), np.nan),
                               attrs("m", "standard deviation of the fit", "derived",
                                     value_source="stated as a range, see "
                                                  "fit_residual_range_m")),
        },
        coords={
            "surface_pressure_Pa": (("surface",), column("pressure_Pa"),
                                    attrs("Pa", "pressure of the fitted surface", "index",
                                          positive="down", direction="increasing")),
        },
    )
    geodesy_ds.attrs.update({
        "title": f"{prefix} fitted reference surfaces, kind D",
        **season_of(source),
        "source": citation,
        "citation": citation,
        "fit_inputs": geodesy["fit_inputs"],
        "fit_latitude_convention": geodesy["fit_latitude_convention"],
        "fit_method": geodesy["fit_method"],
        "fit_residual_range_m": residual_range,
        "fit_residual_source": geodesy["fit_residual_source"],
        "reference_geoid_polar_radius_m": float(geodesy["reference_geoid_polar_radius_km"]) * 1e3,
        "reference_geoid_source": geodesy["reference_geoid_source"],
        "polar_asymmetry_note": surfaces["surface_100mbar"].get("polar_asymmetry_note", ""),
        "surface_value_sources": "\n".join(
            f"{s}: {surfaces[s]['value_source']}" for s in order),
        **provenance(raw_path, control_path, geodesy_output),
    })
    cio.history_append(
        geodesy_ds,
        f"{tool}: the two fitted surfaces taken from the raw bundle scalars/geodesy groups; "
        "the fit residual is stated by the source as a range across its fits, so the per "
        "surface variable is NaN and the range is in fit_residual_range_m",
    )
    return write_unless_unchanged(geodesy_output, geodesy_ds, "geodesy", tool)


def write_manifest(control, thermo_path: Path, geodesy_path: Path, tool: str) -> Path:
    """The reduction manifest, SPEC_00 section 7.1."""
    prefix = slug(control)
    manifest_path = Path(control["manifest"])
    directory = manifest_path.parent
    names = {
        "thermo": thermo_path.name,
        "composition": Path(control["composition_file"]).name,
        "geodesy": geodesy_path.name,
        "gravity": Path(control["gravity_file"]).name,
        "rotation": Path(control["rotation_file"]).name,
        "wind": Path(control["wind_file"]).name,
    }
    for kind_name, file_name in names.items():
        if not (directory / file_name).exists():
            raise ControlFileError(f"the manifest would name {file_name}, which does not exist")

    lines = [
        f"# Reduction manifest for the {prefix} profile (SPEC_00 section 7.1).",
        f"# Written by {tool}. Pointers and declared choices only; every number the reduction",
        "# consumes is in the files named below.",
        "",
        "[profile]",
        f'slug        = "{prefix}"',
        f'description = "{control["description"]}"',
        "",
        "[inputs]",
    ]
    width = max(len(k) for k in names)
    for kind_name, file_name in names.items():
        lines.append(f'{kind_name:<{width}} = "{file_name}"')
    lines += [
        "",
        "[anchor_isobar]",
        f"pressure_Pa = {control['anchor_isobar_Pa']:.6g}",
        "",
        "[anchor_latitude]",
        f"fixed_point_tolerance_deg = {control['fixed_point_tolerance_deg']:.6g}",
        f"max_iterations            = {int(control['max_iterations'])}",
        "",
        "[geoid]",
        f"anchor_surface_Pa = {control['geoid_anchor_surface_Pa']:.6g}",
        f'anchor_quantity   = "{control["geoid_anchor_quantity"]}"',
        f'anchor_rule       = "{control["geoid_anchor_rule"]}"'
        "   # SPEC_01 v0.16: how the one constant of Eq. B3 is fixed",
        f"convergence_m     = {control['geoid_convergence_m']:.6g}",
        "",
        "[output]",
        f'product = "{Path(control["product"]).name}"',
        "",
    ]
    if "diagnostics_figures" in control:
        lines += [
            "[diagnostics]",
            f"figures = {'true' if control['diagnostics_figures'] else 'false'}",
        ]
        if "diagnostics_format" in control:
            lines.append(f'format  = "{control["diagnostics_format"]}"')
        if "diagnostics_dpi" in control:
            lines.append(f"dpi     = {int(control['diagnostics_dpi'])}")
        lines.append("")
    manifest_path.write_bytes("\n".join(lines).encode("utf-8"))
    return manifest_path


# ---- a traced profile: its table, its heights, its uncertainty, its stage two (SPEC_24 section 11a) ----------

#: The anchor isobar in Pa.
ANCHOR_ISOBAR_Pa = 1.0e4

#: The amplitude of the error an assumed upper boundary temperature leaves in a profile (SPEC_24 section 4): the
#: cap the error budget gives stratospheric temperature anomalies (SPEC_21 section 2), not a value from any data.
SIGMA_BOUNDARY_K = 15.0


def scaled(text: str, scale: str) -> float:
    """Convert one printed value to SI, exactly in decimal, then once to float64.

    A blank cell is no information at that location and becomes NaN. SPEC_00 section 5: the
    reader never fills a NaN, and filling is the job of a tool under a declared rule.
    """
    text = text.strip()
    if not text:
        return float("nan")
    return float(Decimal(text) * Decimal(scale))


def read_trace(path: Path) -> dict:
    """The traced CSV in SI, increasing pressure. `height_m` only where the trace has altitudes."""
    with open(path, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(line for line in handle if not line.lstrip().startswith("#")))
    table = {
        "pressure_Pa": np.array([scaled(r["pressure_mbar"], "100") for r in rows]),
        "temperature_K": np.array([scaled(r["temperature_K"], "1") for r in rows]),
        "temperature_uncertainty_K": np.array([scaled(r["temperature_uncertainty_K"] or "", "1") for r in rows]),
    }
    if "altitude_km" in rows[0]:
        table["height_m"] = np.array([scaled(r["altitude_km"], "1000") for r in rows])
    order = np.argsort(table["pressure_Pa"])
    table = {k: v[order] for k, v in table.items()}
    if np.any(np.diff(table["pressure_Pa"]) <= 0):
        raise ValueError(f"{path}: pressures repeat")
    return table


def insert_level(table: dict, pressure_Pa: float) -> tuple[dict, bool]:
    """The table with a row at `pressure_Pa` if it has none: temperature and height linear in ln p,
    the traced bar NaN there. Returns the table and whether a row was inserted."""
    p = table["pressure_Pa"]
    if np.any(p == pressure_Pa):
        return table, False
    k = int(np.searchsorted(p, pressure_Pa))
    weight = math.log(pressure_Pa / p[k - 1]) / math.log(p[k] / p[k - 1])
    out = {}
    for name, column in table.items():
        if name == "pressure_Pa":
            value = pressure_Pa
        elif name in ("temperature_K", "height_m"):
            value = column[k - 1] + weight * (column[k] - column[k - 1])
        else:
            value = np.nan
        out[name] = np.insert(column, k, value)
    return out, True


def read_kind(path, kind):
    handle = cio.read(path, kind)
    try:
        return handle.load()
    finally:
        handle.close()


def tilt(control, geodesy_path, latitude_deg: float) -> float:
    """`psi` in radians at the planetocentric `latitude_deg`, on the geoid `refrac` will march."""
    def read(path, kind):
        handle = cio.read(path, kind)
        try:
            return handle.load()
        finally:
            handle.close()

    inputs = SimpleNamespace(gravity=read(control["gravity_file"], "gravity"),
                             rotation=read(control["rotation_file"], "rotation"),
                             wind=read(control["wind_file"], "wind"),
                             geodesy=read(geodesy_path, "geodesy"))
    manifest = SimpleNamespace(anchor_surface_Pa=float(control["geoid_anchor_surface_Pa"]),
                               anchor_quantity=control["geoid_anchor_quantity"],
                               anchor_rule=control["geoid_anchor_rule"],
                               convergence_m=float(control["geoid_convergence_m"]))
    setup = geoid_setup(inputs, manifest)
    at = np.radians(np.array([latitude_deg]))
    radius = setup.march(at).radius
    return float(g_eff_vector(setup.u_of_phi(at), radius, at, *setup.constants)[3][0])


def hydrostatic_height(pressure, temperature, composition, anchor, constants, datum_Pa=ANCHOR_ISOBAR_Pa, *,
                       wind_ms) -> np.ndarray:
    """Height along the local vertical above the anchor isobar `datum_Pa`, 100 mbar unless given,
    `dh = -R T / (m_bar g) d ln p`. `wind_ms` is the zonal wind at each of `pressure`, at the anchor's latitude,
    under which `g` is taken. The caller states it: a source's reduction the wind its source assumed, the model's
    derived reference the fitted wind at each pressure (SPEC_24 section 11n). Nothing here chooses."""
    x = np.log(pressure)
    datum = int(np.flatnonzero(pressure == datum_Pa)[0])
    phi_deg = float(np.degrees(anchor.phi_c_rad))
    m = mean_molar_mass(composition, pressure, np.array([phi_deg]))[:, 0]
    wind_ms = np.asarray(wind_ms, dtype="float64")
    if wind_ms.shape != pressure.shape:
        raise ValueError(f"the wind has shape {wind_ms.shape}; one value at each of the {pressure.size} pressures")
    h = np.zeros_like(pressure)
    for _ in range(2):
        radius = anchor.r0_m + h * math.cos(anchor.psi_rad)
        g = np.asarray(g_eff_vector(wind_ms, radius, np.full(h.shape, anchor.phi_c_rad), *constants)[2])
        rate = -MOLAR_GAS_CONSTANT * temperature / (m * g)
        h = np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(x))])
        h = h - h[datum]
    return h


def sigma_curve(trace_csv: Path):
    """A traced sigma_T curve, `(pressure_Pa, sigma_K)` in increasing pressure, from the rows that carry one."""
    table = read_trace(Path(trace_csv))
    good = np.isfinite(table["temperature_uncertainty_K"])
    return table["pressure_Pa"][good], table["temperature_uncertainty_K"][good]


def on_curve(pressure_Pa, curve) -> np.ndarray:
    """The curve at `pressure_Pa`, linear in `ln p`; beyond the drawn bars, the nearest bar (REVIEW_21_step0 ruling 6)."""
    p, s = curve
    return np.interp(np.log(np.asarray(pressure_Pa, dtype="float64")), np.log(p), s)


def boundary_uncertainty(pressure_Pa, boundary_Pa) -> np.ndarray:
    """The error an assumed temperature at the pressure `boundary_Pa` leaves at `pressure_Pa`: it decays downward as
    the pressure ratio, `SIGMA_BOUNDARY_K * (p_b / p)` for `p >= p_b` (SPEC_24 section 4). NaN above the boundary."""
    p = np.asarray(pressure_Pa, dtype="float64")
    return np.where(p >= boundary_Pa, SIGMA_BOUNDARY_K * boundary_Pa / p, np.nan)


def profile_uncertainty(pressure_Pa, table: dict, directory: Path, boundary: dict | None = None):
    """The temperature uncertainty a scalars transcription's `[uncertainty]` table states: a traced curve times a
    factor, and one band added in quadrature. Where the transcription states an assumed upper boundary
    (`[boundary] pressure_Pa`), its error is added in quadrature. Returns the values and the method in words."""
    curve = sigma_curve(directory / str(table["curve"]))
    sigma = float(table["factor"]) * on_curve(pressure_Pa, curve)
    method = f"{table['curve_source']}, times {float(table['factor']):g} ({table['factor_source']})"
    if "added_K" in table:
        p = np.asarray(pressure_Pa, dtype="float64")
        band = (p >= float(table["added_top_Pa"])) & (p <= float(table["added_bottom_Pa"]))
        sigma = np.where(band, np.hypot(sigma, float(table["added_K"])), sigma)
        method += (f"; {float(table['added_K']):g} K added in quadrature from {float(table['added_top_Pa']) / 100:g} to "
                   f"{float(table['added_bottom_Pa']) / 100:g} mbar ({table['added_source']})")
    method += "; beyond the drawn bars, the nearest bar"
    if boundary:
        p_b = float(boundary["pressure_Pa"])
        sigma = np.hypot(sigma, boundary_uncertainty(pressure_Pa, p_b))
        method += (f"; {SIGMA_BOUNDARY_K:g} K times {p_b / 100:g} mbar over the pressure added in quadrature, the error "
                   f"of the assumed {float(boundary['temperature_K']):g} K at {p_b / 100:g} mbar (SPEC_24 section 4)")
    return sigma, method


@dataclass(frozen=True)
class Words:
    """What a source's own tool says in the files stage two writes, where the saying is the source's."""

    tool: str                   #: the tool's name, recorded as the writer
    traced_height_source: str   #: where a trace carries altitudes: what they are
    traced_datum_note: str      #: and their datum
    reduction_set: str          #: whose kinds G, R and W the hydrostatic heights use
    height_basis: str           #: the ruling the hydrostatic heights rest on
    isobar_basis: str           #: the specification that fixes the anchor isobar
    label_basis: str = ""       #: the ruling a label computed from a planetocentric latitude rests on


def build_traced_inputs(control_path, section: str, words: Words):
    """Write kinds D and T and the reduction manifest of a profile traced as temperature against pressure.
    Returns the three paths.

    * **The label.** `refrac` reads a planetographic label. Where the transcription's `[latitude]` gives
      `planetographic_deg`, that is the label. Where it gives `planetocentric_deg`, the label is
      `phi_c + psi(phi_c)` on the geoid `refrac` marches, so `refrac` returns the stated latitude (SPEC_18
      section 5 ruling 1).
    * **Heights.** A trace's own altitudes where it has them; otherwise hydrostatic from the anchor isobar
      (`hydrostatic_height`), at the `phi_c`, `r0` and `psi` that `refrac.anchor.freeze_anchor` finds.
    * **The uncertainty** is the transcription's `[uncertainty]` table's, with its `[boundary]` where it has one
      (`profile_uncertainty`).
    """
    control = read_control(control_path, section)
    prefix = slug(control)
    control_path = Path(control_path)
    thermo_output = Path(control["thermo_output"])
    raw_path = Path(control["raw_bundle"])
    if float(control["anchor_isobar_Pa"]) != ANCHOR_ISOBAR_Pa:
        raise ValueError(f"{control_path}: the anchor isobar is {ANCHOR_ISOBAR_Pa:g} Pa here ({words.isobar_basis})")

    raw = cio.read(raw_path, "raw")
    try:
        table1 = raw["table1"].dataset
        pressure = np.asarray(table1["pressure_Pa"].values, dtype="float64")
        temperature = np.asarray(table1["temperature_K"].values, dtype="float64")
        traced_height = (np.asarray(table1["height_m"].values, dtype="float64")
                         if "height_m" in table1.variables else None)
        source = dict(raw["scalars/source"].attrs)
        latitude = dict(raw["scalars/latitude"].attrs)
        profile = dict(raw["scalars/profile"].attrs)
        uncertainty = dict(raw["scalars/uncertainty"].attrs)
        boundary = (dict(raw["scalars/boundary"].attrs)
                    if any(group.strip("/") == "scalars/boundary" for group in raw.groups) else None)
    finally:
        raw.close()

    check_companions(control)
    geodesy_path = write_geodesy(control, control_path, raw_path, words.tool)

    if "planetographic_deg" in latitude:
        label = float(latitude["planetographic_deg"])
        label_source = latitude["value_source"]
    else:
        phi_c_deg = float(latitude["planetocentric_deg"])
        label = phi_c_deg + float(np.degrees(tilt(control, geodesy_path, phi_c_deg)))
        label_source = (f"computed from {phi_c_deg:g} deg planetocentric ({latitude['value_source']}) as "
                        f"phi_c + psi(phi_c) on the geoid refrac marches ({words.label_basis})")
    if traced_height is not None:
        height = traced_height
        height_source = words.traced_height_source
        datum_note = words.traced_datum_note
        method = "the traced altitudes"
    else:
        inputs = SimpleNamespace(gravity=read_kind(control["gravity_file"], "gravity"),
                                 rotation=read_kind(control["rotation_file"], "rotation"),
                                 wind=read_kind(control["wind_file"], "wind"),
                                 geodesy=read_kind(geodesy_path, "geodesy"),
                                 thermo=SimpleNamespace(attrs={"latitude_planetographic_deg": label}))
        manifest = SimpleNamespace(anchor_surface_Pa=float(control["geoid_anchor_surface_Pa"]),
                                   anchor_quantity=control["geoid_anchor_quantity"],
                                   anchor_rule=control["geoid_anchor_rule"],
                                   convergence_m=float(control["geoid_convergence_m"]),
                                   fixed_point_tolerance_deg=float(control["fixed_point_tolerance_deg"]),
                                   max_iterations=int(control["max_iterations"]))
        anchor = freeze_anchor(inputs, manifest)
        g, r = inputs.gravity, inputs.rotation
        constants = (float(r["angular_rate_rad_s"]), float(g["GM_m3s2"]), np.asarray(g["J"].values, dtype="float64"),
                     np.asarray(g["degree"].values), float(g["normalization_radius_m"]))
        composition = cio.read(control["composition_file"], "composition")
        try:
            # The wind the source's reduction assumed: this set's kind W at its reference level, one value at
            # every height (SPEC_24 section 11n).
            source_wind = np.full(pressure.shape, anchor.u_at_phi_c_ms)
            height = hydrostatic_height(pressure, temperature, composition, anchor, constants, wind_ms=source_wind)
        finally:
            composition.close()
        height_source = (f"hydrostatic from 100 mbar on the traced temperature, m_bar of this profile's kind C, "
                         f"g of {words.reduction_set} at r0 {anchor.r0_m:.1f} m, psi {np.degrees(anchor.psi_rad):.5f} deg, "
                         f"phi_c {np.degrees(anchor.phi_c_rad):.5f} deg, as refrac finds them ({words.height_basis})")
        datum_note = "the 100 mbar level"
        method = (f"heights hydrostatic from 100 mbar at phi_c {np.degrees(anchor.phi_c_rad):.5f} deg, "
                  f"r0 {anchor.r0_m:.1f} m")

    nan = np.full(pressure.shape, np.nan)
    sigma_T, sigma_method = profile_uncertainty(pressure, uncertainty, raw_path.parent, boundary)
    thermo = xr.Dataset({
        "pressure_Pa": (("level",), pressure,
                        attrs("Pa", "pressure of the source profile", "derived", value_source=profile["value_source"],
                              positive="down", direction="increasing")),
        "pressure_printed_Pa": (("level",), pressure.copy(),
                                attrs("Pa", "pressure of the source profile as traced", "derived",
                                      value_source=profile["value_source"])),
        "pressure_uncertainty_Pa": (("level",), nan.copy(),
                                    attrs("Pa", "uncertainty on pressure", "derived", uncertainty_kind="stated",
                                          uncertainty_method="the source states none")),
        "temperature_K": (("level",), temperature,
                          attrs("K", "temperature of the source profile", "derived",
                                value_source=profile["value_source"])),
        "temperature_uncertainty_K": (("level",), sigma_T,
                                      attrs("K", "uncertainty on temperature", "derived", uncertainty_kind="1sigma",
                                            uncertainty_method=sigma_method)),
        "height_m": (("level",), height,
                     attrs("m", "altitude above the datum, along the local vertical", "derived",
                           value_source=height_source)),
        "height_uncertainty_m": (("level",), nan.copy(),
                                 attrs("m", "uncertainty on height", "derived", uncertainty_kind="stated",
                                       uncertainty_method="the source states none")),
    })
    thermo.attrs.update({
        "title": f"{prefix} thermodynamic profile, kind T",
        **season_of(source),
        "source": source["citation"],
        "vertical_coordinate": "pressure_Pa",
        "latitude_planetocentric_absent_meaning": "point",
        "latitude_planetographic_deg": label,
        "latitude_planetographic_deg_value_source": label_source,
        "latitude_definition": latitude["convention_source"],
        "height_datum": datum_note,
        **provenance(raw_path, control_path, thermo_output),
    })
    if boundary:
        # The source's assumed start, for a run that redoes the profile under another composition and holds the
        # temperature the source assumed (SPEC_24, REVIEW_24_step2 section 3.1).
        thermo.attrs["boundary_temperature_K"] = float(boundary["temperature_K"])
        thermo.attrs["boundary_pressure_Pa"] = float(boundary["pressure_Pa"])
    cio.history_append(thermo, f"{words.tool}: pressure and temperature from the raw bundle table1 group; "
                               f"{method}; uncertainties present and NaN; no composition and no geodesy in this file")
    thermo_path = write_unless_unchanged(thermo_output, thermo, "thermo", words.tool)
    manifest_path = write_manifest(control, thermo_path, geodesy_path, words.tool)
    return thermo_path, geodesy_path, manifest_path
