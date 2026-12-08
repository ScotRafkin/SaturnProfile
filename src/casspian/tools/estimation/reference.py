"""`casspian-level-reference`: a fit's reference smoothed to the forward wind grid, with its level offset, as an
anchor. SPEC_22 section 1 items 2, 7 and 8.

The product of a fit is its wind and one level offset `Lambda(p)` at its reference. A forward run takes its anchor
as a kind N file, so the product's anchor is derived here from the fit's level file and the reference's own
reduction manifest, and written under the fit's directory. Nothing of the reference's is written to.

1. **The smoothing.** The reference's layer means of `T` in `ln p` on the level file's layers, with the layer's
   `Lambda` added, reconstructed as a continuous profile that keeps every layer's mean: the cubic spline through the
   cumulative integral of `T` in `ln p` at the layers' edges, differentiated (REVIEW_22_step0 ruling 4). Tabulated on
   the layers' edges, the wind grid's nodes, and points between them, evenly in `ln p`. The points per layer are
   the fit's own, found by its truncation tolerance and recorded in the level file (SPEC_22 section 3b item 1);
   `--points-per-layer` overrides them for a measurement, and a level file without them (Step 1's) takes two, the
   edges and the midpoints. The part layer at each end, between the reference's first or last level and the
   nearest node, is smoothed with the rest as one more layer, with the nearest layer's `Lambda` (SPEC_24 sections
   11n and 11o).
2. **Kind T** on those levels: heights hydrostatic from the reduction's anchor isobar, as SPEC_20 ruled for an
   anchor without its own (`profile_inputs.hydrostatic_height`), under the wind at each pressure at the anchor's
   latitude (SPEC_24 section 11n): the wind the reference is derived under, read as the run that uses it reads it.
   The temperature's uncertainty is the offset's posterior standard deviation.
3. **Kind C** on those levels: the reference's own, each variable linear in `ln p`, as a forward run reads it.
4. **The manifest** is the reference's with only the thermo, the composition, the slug and the product changed, and
   **kind N** is the shared reduction's (`casspian-refrac`).
5. **Stability** (item 8): the derived profile's layers against the dry adiabat for normal hydrogen; a
   superadiabatic layer is reported.

General: any reference, any fit. The level file names its reference's kind T by hash; a manifest for another
profile is refused.

`derive` is the same construction from layers held in memory, which the fit uses for its own anchors (the reference
as it is, not smoothed, at `n` points per layer) and for the product's reference at each pass.

**A reference the fit reduced under its own assumptions** (SPEC_24 section 11i item 1). Where the fit holds its
reference not as the source's kind T but as its kind N produced at its own latitude under the fit's composition,
gravity, rotation and wind, `under` names that run's namelist. The profile is then the run's, and the derived
kinds T, C and N are made under the run's four inputs in place of the manifest's: the composition read from the
run's file straight onto the derived levels, as the forward run reads it. The geodesy and the declared choices stay
the manifest's.

**The wind of a fit that takes its reference as the source states it.** `wind` names the fit's kind W and `reading`
its reading in pressure. The heights are then taken under that wind at each pressure. The reduction's own inputs
stay the manifest's. With neither `under` nor `wind` the heights are under the manifest's wind at each pressure.
"""

from __future__ import annotations

import argparse
import dataclasses
import os
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr
from scipy.interpolate import CubicSpline

from casspian.lib import control as ctl
from casspian.lib import heat_capacity as hc
from casspian.lib import io as cio
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.refrac.anchor import freeze_anchor, wind_column
from casspian.refrac.product import build_product
from casspian.tools.profile_inputs import hydrostatic_height
from casspian.tools.estimation.radio import layer_mean

TOOL = "casspian-level-reference"
#: The tabulation's points per layer unless given: the layers' edges and midpoints (REVIEW_22_step0 ruling 4).
POINTS_PER_LAYER = 2
#: Two pressures nearer than this in `ln p` are one level.
SAME_LEVEL = 1.0e-9
_WRITER_ATTRS = ("Conventions", "casspian_kind", "casspian_schema_version", "created_by", "created_at",
                 "casspian_git_commit", "codata_release", "history", "input_hashes", "raw_bundle", "control_file")


def conserving(edges, means):
    """The continuous profile whose mean over each layer `[edges[k], edges[k + 1]]` is `means[k]`: the derivative of
    the cubic spline through the cumulative integral at the edges. A callable of the coordinate."""
    edges, means = np.asarray(edges, dtype="float64"), np.asarray(means, dtype="float64")
    cumulative = np.concatenate([[0.0], np.cumsum(means * np.diff(edges))])
    return CubicSpline(edges, cumulative, bc_type="not-a-knot").derivative()


def read_level(path) -> dict:
    with xr.open_dataset(path) as level:
        level = level.load()
    top = np.asarray(level["pressure_top_Pa"].values, dtype="float64")
    bottom = np.asarray(level["pressure_bottom_Pa"].values, dtype="float64")
    if not np.allclose(np.log(top[1:]), np.log(bottom[:-1]), rtol=0.0, atol=SAME_LEVEL):
        raise ValueError(f"{path}: the layers are not contiguous in increasing pressure")
    return {"edges_Pa": np.concatenate([top, bottom[-1:]]),
            "offset_K": np.asarray(level["level_offset_K"].values, dtype="float64"),
            "sd_K": np.asarray(level["level_offset_sd_K"].values, dtype="float64"), "attrs": dict(level.attrs)}


def recorded_points(level) -> int:
    """The points per layer the fit found and recorded; `POINTS_PER_LAYER` for a level file without them."""
    return int(level["attrs"].get("points_per_layer", POINTS_PER_LAYER))


def smoothed(pressure_Pa, temperature_K, edges_Pa, offset_K=None, extra_Pa=(), points=POINTS_PER_LAYER, smooth=True):
    """The reference `(pressure, temperature)`, increasing pressure, smoothed to the layers `edges_Pa` with the layers'
    `offset_K` added: `(pressure, temperature, layer means, profile)` on the edges, `points - 1` points evenly in
    `ln p` inside each layer and any `extra_Pa` inside the layers. The part layer at each end, from the reference's
    first level to the first edge and from the last edge to its last level, is one more layer of the smoothing, with
    the nearest layer's offset, tabulated as the others are (SPEC_24 sections 11n and 11o); the means returned are
    the whole layers'.

    `smooth=False` leaves the reference as it is, linear in `ln T` against `ln p` between its rows, as the fit reads
    it, and tabulates that on the same points and on its own levels inside the layers too, with its own levels
    outside them; no offset is then taken."""
    x, edges = np.log(pressure_Pa), np.log(edges_Pa)
    points = int(points)
    if points < 1:
        raise ValueError("at least one point per layer")
    W, covered = layer_mean(x, edges)
    if not covered.all():
        raise ValueError("the reference does not span every layer of the level file")
    means = W @ temperature_K
    offset = np.zeros(means.size) if offset_K is None else np.asarray(offset_K, dtype="float64")
    above, below = x < edges[0] - SAME_LEVEL, x > edges[-1] + SAME_LEVEL
    if smooth:
        own, to, values = [], edges, means + offset
        if above.any():
            part, _ = layer_mean(x, np.array([x[0], edges[0]]))
            to, values = np.append(x[0], to), np.append(part[0] @ temperature_K + offset[0], values)
        if below.any():
            part, _ = layer_mean(x, np.array([edges[-1], x[-1]]))
            to, values = np.append(to, x[-1]), np.append(values, part[0] @ temperature_K + offset[-1])
        profile = conserving(to, values)
        above, below = np.zeros(x.shape, dtype=bool), np.zeros(x.shape, dtype=bool)
    else:
        if offset_K is not None:
            raise ValueError("the level offset is added to the smoothed reference only")
        log_T = np.log(temperature_K)
        profile = lambda at: np.exp(np.interp(at, x, log_T))
        own, to = [v for v in x if edges[0] < v < edges[-1]], edges
    between = [to[:-1] + (k / points) * np.diff(to) for k in range(1, points)]
    inside = np.concatenate([to, *between, own,
                             [v for v in np.log(np.asarray(extra_Pa, dtype="float64")) if to[0] < v < to[-1]]])
    inside = np.sort(inside)
    inside = inside[np.concatenate([[True], np.diff(inside) > SAME_LEVEL])]
    levels = np.concatenate([x[above], inside, x[below]])
    values = np.concatenate([temperature_K[above] + offset[0], profile(inside), temperature_K[below] + offset[-1]])
    return np.exp(levels), values, means, profile


def _snap(pressure, exact):
    """`pressure` with the level nearest each of `exact` set to it exactly, where it is the same level."""
    out = pressure.copy()
    for value in exact:
        k = int(np.argmin(np.abs(np.log(out / value))))
        if abs(np.log(out[k] / value)) > SAME_LEVEL:
            raise ValueError(f"no level at {value:g} Pa")
        out[k] = value
    return out


def _on_levels(dataset, old_p, new_p):
    """A dataset whose variables on `level` are carried to new levels, linear in `ln p`; integer flags by the
    nearest level."""
    order = np.argsort(old_p)
    x, at = np.log(old_p[order]), np.log(new_p)
    out = {}
    for name, variable in dataset.variables.items():
        if "level" not in variable.dims:
            out[name] = variable
            continue
        if name == "pressure_Pa":
            out[name] = (variable.dims, new_p, dict(variable.attrs))
            continue
        values = np.moveaxis(np.asarray(variable.values), variable.dims.index("level"), 0)[order]
        if np.issubdtype(values.dtype, np.integer):
            nearest = np.argmin(np.abs(at[:, None] - x[None, :]), axis=1)
            new = values[nearest]
        else:
            flat = values.reshape(values.shape[0], -1)
            new = np.stack([np.interp(at, x, flat[:, j]) for j in range(flat.shape[1])], axis=1).reshape(
                (at.size,) + values.shape[1:])
        out[name] = (variable.dims, np.moveaxis(new, 0, variable.dims.index("level")), dict(variable.attrs))
    return xr.Dataset({k: v for k, v in out.items() if k not in dataset.coords},
                      coords={k: v for k, v in out.items() if k in dataset.coords}, attrs=dict(dataset.attrs))


def stability(pressure_Pa, temperature_K, edges_Pa, composition, latitude_deg) -> dict:
    """Each layer's `d ln T / d ln p` between its edges against `kappa = R / c_p` for normal hydrogen: the margin
    `kappa - slope` per layer, negative where the layer is superadiabatic."""
    x = np.log(edges_Pa)
    lnT = np.interp(x, np.log(pressure_Pa), np.log(temperature_K))
    slope = np.diff(lnT) / np.diff(x)
    mid_p, mid_T = np.exp(0.5 * (x[:-1] + x[1:])), np.exp(0.5 * (lnT[:-1] + lnT[1:]))
    kappa = MOLAR_GAS_CONSTANT / hc.mixture_cp(composition, mid_p, latitude_deg, mid_T, "normal")
    return {"pressure_top_Pa": edges_Pa[:-1], "pressure_bottom_Pa": edges_Pa[1:], "margin": kappa - slope}


def build(level_path, manifest_path, offset=True, suffix="reference", points=None, smooth=True, under=None, wind=None,
          reading="linear") -> dict:
    """Write the derived kinds T and C, the manifest and kind N beside the level file. `offset=False` leaves the
    level offset out: the smoothing alone, for comparison, under another `suffix`. `points` is the tabulation's
    points per layer, the level file's own unless given. `smooth=False`, with `offset=False`, tabulates the reference
    as it is (`smoothed`). `under`, or `wind` and `reading`, as `derive` takes them. Returns the paths and the
    stability margins."""
    level_path = Path(level_path).resolve()
    level = read_level(level_path)
    manifest = ctl.read_reduction_manifest(manifest_path)
    thermo_path = Path(manifest.inputs["thermo"])
    recorded = cio.hash_entries(level["attrs"]["input_hashes"])
    theirs = [v for k, v in recorded.items() if Path(k).name == thermo_path.name]
    if not theirs or theirs[0] != cio.sha256(thermo_path):
        raise ValueError(f"{manifest.path}: its kind T, {thermo_path.name}, is not the reference {level_path.name} was "
                         f"fitted with ({level['attrs'].get('reference_thermo')})")
    fit = str(level["attrs"]["fit"])
    return derive(level, manifest_path, level_path.parent, f"{fit}_{suffix}", fit, offset=offset,
                  points=recorded_points(level) if points is None else points, smooth=smooth, level_path=level_path,
                  under=under, wind=wind, reading=reading)


def _loaded(path, kind):
    handle = cio.read(path, kind)
    try:
        return handle.load()
    finally:
        handle.close()


def derive(level, manifest_path, here, slug, fit, offset=True, points=POINTS_PER_LAYER, smooth=True, level_path=None,
           under=None, wind=None, reading="linear") -> dict:
    """The derived kinds T and C, the manifest and kind N for the layers of `level`, written in `here` under `slug`.
    `level` holds the layers' `edges_Pa` and, where `offset`, their `offset_K` and `sd_K`; `level_path`, where the
    layers come from a level file, is named in the files' hashes. `under`, the namelist of the reference's own run
    under the fit's assumptions, replaces the manifest's profile and its composition, gravity, rotation and wind by
    that run's (the module's note). `wind`, the fit's kind W where there is no such run, and `reading`, its reading
    in pressure, are what the heights are taken under."""
    if under is not None and wind is not None:
        raise ValueError("the reference's own run already names the fit's wind; `wind` is for a fit without one")
    manifest = ctl.read_reduction_manifest(manifest_path)
    inputs = ctl.load_reduction_inputs(manifest)
    thermo_path = Path(manifest.inputs["thermo"])
    here = Path(here).resolve()
    here.mkdir(parents=True, exist_ok=True)
    sources = [] if level_path is None else [Path(level_path)]
    named = "the layers of the forward wind grid" if level_path is None else Path(level_path).name
    out = {kind: here / f"{slug}_{kind}.nc" for kind in ("thermo", "composition", "refractivity")}
    out["manifest"] = here / f"{slug}_reduction.toml"

    source = inputs.thermo
    files = {key: Path(manifest.inputs[key]) for key in ("composition", "gravity", "rotation", "wind")}
    if under is None:
        p0 = np.asarray(source["pressure_Pa"].values, dtype="float64")
        T0 = np.asarray(source["temperature_K"].values, dtype="float64")
        held = f"the reference {manifest.slug}"
        fitted_wind = inputs.wind if wind is None else _loaded(wind, "wind")
        if wind is not None:
            sources.append(Path(wind))
    else:
        run = ctl.read_run_namelist(under)
        files = {key: Path(run.inputs[key]) for key in files}
        inputs = dataclasses.replace(inputs, **{key: _loaded(files[key], key) for key in files})
        fitted_wind, reading = inputs.wind, run.wind_vertical_reading
        with xr.open_dataset(run.product) as made:
            p0 = np.asarray(made["pressure_Pa"].values, dtype="float64")
            T0 = np.asarray(made["temperature_K"].values, dtype="float64")
        sources.append(Path(run.product))
        held = f"the reference {manifest.slug} as {run.name} produces it from its kind N"
    order = np.argsort(p0)
    p0, T0 = p0[order], T0[order]
    exact = sorted({float(manifest.anchor_isobar_Pa), float(manifest.anchor_surface_Pa)})
    pressure, temperature, means, _ = smoothed(p0, T0, level["edges_Pa"], level["offset_K"] if offset else None, exact,
                                               points, smooth)
    pressure = _snap(pressure, exact)

    # Kind C on the new levels, then the heights it gives.
    tree = inputs.composition
    root = _on_levels(tree.to_dataset(inherit=False), np.asarray(tree.to_dataset(inherit=False)["pressure_Pa"].values,
                                                                dtype="float64"), pressure)
    root.attrs = {k: v for k, v in root.attrs.items() if k not in _WRITER_ATTRS}
    root.attrs["title"] = f"{slug}: the composition {files['composition'].name} on the derived reference's levels"
    root.attrs["profile_or_run"] = slug
    root.attrs["input_hashes"] = cio.input_hashes([files["composition"], *sources], out["composition"])
    cio.history_append(root, f"{TOOL}: {files['composition'].name} carried to {pressure.size} levels, "
                             "linear in ln p")
    cio.write(out["composition"], root, "composition", groups={"species": tree["species"].to_dataset(inherit=False)},
              created_by=TOOL)
    anchor = freeze_anchor(inputs, manifest)
    g, r = inputs.gravity, inputs.rotation
    constants = (float(r["angular_rate_rad_s"]), float(g["GM_m3s2"]), np.asarray(g["J"].values, dtype="float64"),
                 np.asarray(g["degree"].values), float(g["normalization_radius_m"]))
    composition = cio.read(out["composition"], "composition")
    try:
        # The wind at each pressure at the anchor's latitude, as the run that starts from this anchor reads it.
        wind_at_levels = wind_column(fitted_wind, anchor.phi_c_rad, pressure, reading)
        height = hydrostatic_height(pressure, temperature, composition, anchor, constants, float(manifest.anchor_isobar_Pa),
                                    wind_ms=wind_at_levels)
        margins = stability(pressure, temperature, level["edges_Pa"], composition, float(np.degrees(anchor.phi_c_rad)))
    finally:
        composition.close()

    centers = np.sqrt(level["edges_Pa"][:-1] * level["edges_Pa"][1:])
    sigma = (np.interp(np.log(pressure), np.log(centers), level["sd_K"]) if offset and level.get("sd_K") is not None
             else np.full(pressure.shape, np.nan))
    nan = np.full(pressure.shape, np.nan)
    what = (f"{held} " + ("smoothed to the forward wind grid's layers" if smooth else
                                                 "as it is, linear in ln T against ln p between its rows")
            + (f", with the level offset of {fit}" if offset else ", without the level offset")
            + f", {int(points)} points per layer (SPEC_22 section 1 items 2 and 7)")

    def variable(name, values, **changes):
        attrs = dict(source[name].attrs)
        attrs.update(changes)
        return ("level",), values, attrs

    thermo = xr.Dataset({
        "pressure_Pa": variable("pressure_Pa", pressure, long_name="pressure of the derived reference",
                                value_source=f"the forward wind grid's nodes and {int(points)} points per layer"),
        "pressure_printed_Pa": variable("pressure_printed_Pa", pressure.copy(), long_name="pressure of the derived reference",
                                        value_source=f"the forward wind grid's nodes and {int(points)} points per layer"),
        "pressure_uncertainty_Pa": variable("pressure_uncertainty_Pa", nan.copy()),
        "temperature_K": variable("temperature_K", temperature, long_name="temperature of the derived reference",
                                  provenance="derived", value_source=what),
        "temperature_uncertainty_K": variable("temperature_uncertainty_K", sigma, uncertainty_kind="1sigma",
                                              uncertainty_method="posterior standard deviation of the level offset, by layer"
                                              if offset else "none: the smoothing alone"),
        "height_m": variable("height_m", height, long_name="altitude above the datum, along the local vertical",
                             provenance="derived",
                             value_source=f"hydrostatic from {manifest.anchor_isobar_Pa:g} Pa on this temperature, m_bar of this "
                                          f"profile's kind C, at r0 {anchor.r0_m:.1f} m, psi {np.degrees(anchor.psi_rad):.5f} deg, "
                                          f"phi_c {np.degrees(anchor.phi_c_rad):.5f} deg (SPEC_20, REVIEW_20_step0 ruling 1), "
                                          f"g under the wind at each pressure, {reading} in ln p (SPEC_24 section 11n)"),
        "height_uncertainty_m": variable("height_uncertainty_m", nan.copy()),
    })
    thermo.attrs = {k: v for k, v in source.attrs.items() if k not in _WRITER_ATTRS}
    thermo.attrs.update({
        "title": f"{slug} thermodynamic profile, kind T: {what}",
        "profile_or_run": slug,
        "height_datum": f"the {manifest.anchor_isobar_Pa:g} Pa level",
        "derived_from": f"{thermo_path.name} and {named}",
        "input_hashes": cio.input_hashes([thermo_path, *sources, manifest.path], out["thermo"]),
    })
    cio.history_append(thermo, f"{TOOL}: {what}; {pressure.size} levels" + ("; layer means conserved by the cubic spline "
                               "through the cumulative integral of T in ln p" if smooth else ""))
    cio.write(out["thermo"], thermo, "thermo", created_by=TOOL)

    # The manifest: the reference's own, with only the thermo, the composition, the slug and the product changed.
    with open(manifest.path, "rb") as handle:
        document = tomllib.load(handle)
    relative = lambda path: os.path.relpath(path, here).replace(os.sep, "/")
    document["profile"] = {"slug": slug, "description": what}
    document["inputs"] = {key: (out[key].name if key in ("thermo", "composition") else
                                relative(files.get(key, manifest.inputs[key]))) for key in document["inputs"]}
    document["output"] = {"product": out["refractivity"].name}
    document["diagnostics"] = {**document.get("diagnostics", {}), "figures": False}
    lines = [f"# Reduction manifest for {slug} (SPEC_00 section 7.1). Written by {TOOL} from {manifest.path.name}:",
             "# only the thermo, the composition, the slug and the product differ. Pointers and declared choices only.", ""]
    for section, table in document.items():
        lines.append(f"[{section}]")
        for key, value in table.items():
            if isinstance(value, bool):
                text = "true" if value else "false"
            elif isinstance(value, str):
                text = '"' + value.replace("\\", "\\\\").replace('"', '\\"') + '"'
            else:
                text = repr(value)
            lines.append(f"{key} = {text}")
        lines.append("")
    out["manifest"].write_bytes("\n".join(lines).encode("utf-8"))
    build_product(out["manifest"])
    return {"paths": out, "stability": margins, "pressure_Pa": pressure, "temperature_K": temperature, "height_m": height,
            "layer_means_K": means, "slug": slug}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog=TOOL, description="Write a fit's reference, smoothed and with its level offset, "
                                                            "as kinds T, C and N beside the level file.")
    parser.add_argument("level", help="the fit's level file, <fit name>_level.nc")
    parser.add_argument("manifest", help="the reference's own reduction manifest")
    parser.add_argument("--points-per-layer", type=int, default=None,
                        help="the tabulation's points per layer of the forward wind grid, for a measurement (default: the "
                             f"level file's own, the fit's; {POINTS_PER_LAYER} where it records none)")
    parser.add_argument("--wind", default=None,
                        help="the fit's kind W, where the fit took its reference as the source states it: the heights are "
                             "taken under it at each pressure")
    parser.add_argument("--wind-reading", default="linear", help="that wind's reading in pressure, as the fit's runs read it")
    parser.add_argument("--under", default=None,
                        help="where the fit reduced its reference under its own assumptions: the namelist of that run, "
                             "<fit directory>/reduced/<slug>_reduced/<slug>_reduced.toml")
    args = parser.parse_args(argv)
    result = build(args.level, args.manifest, points=args.points_per_layer, under=args.under, wind=args.wind,
                   reading=args.wind_reading)
    for path in result["paths"].values():
        print(f"wrote {path}")
    margin = result["stability"]["margin"]
    worst = int(np.argmin(margin))
    print(f"stability: the smallest margin kappa - d ln T / d ln p is {margin[worst]:.4f}, in the layer "
          f"{result['stability']['pressure_top_Pa'][worst] / 100:.4g} to {result['stability']['pressure_bottom_Pa'][worst] / 100:.4g} mbar")
    for k in np.flatnonzero(margin < 0.0):
        print(f"  superadiabatic: {result['stability']['pressure_top_Pa'][k] / 100:.4g} to "
              f"{result['stability']['pressure_bottom_Pa'][k] / 100:.4g} mbar, excess {-margin[k]:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
