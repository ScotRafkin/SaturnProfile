"""The three other Voyager profiles as anchors: the raw bundle (stage one) and kinds T and D (stage two).

SPEC_20 v0.3 section 2 deliverable 1, REPORT_20_preexecution section 1, REVIEW_20_step0. The source-
specific layer of SPEC_18's line for the profiles SPEC_15 traced from Lindal et al. (1985) Figs. 4, 5 and
6: Voyager 2 egress (31.2 S), Voyager 1 ingress (74.2 S) and Voyager 1 egress (3.0 S). Every tool from
the standard kinds on is the shared one, and Lindal's own files are read, never written.

**Stage one** (`casspian-voyager-raw`) reads a profile's scalars transcription and the traced CSV it
names, and writes the raw bundle:
* the rows in increasing pressure, each printed value converted once in exact decimal;
* one level at exactly 100 mbar, the anchor isobar, where the trace has none (the Voyager 2 egress),
  temperature and height linear in `ln p` between the neighbors, as Kliore's (SPEC_18 section 2);
* Lindal's ammonia (REVIEW_20_step0 ruling 2): his Table I values, linear in pressure onto this
  profile's levels inside the span he tabulates and blank outside it, so that kind C's declared rule
  (`tools/lindal/ammonia.py`) fills the rest exactly as it fills his.

**Stage two** (`casspian-voyager-inputs`) writes kind D under the profile's own name from the bundle's
transcription of Lindal's surfaces, then kind T and the manifest. Heights (ruling 1):
* where the trace carries Lindal's altitudes (the Voyager 2 egress), they are used as they are;
* otherwise, hydrostatic from `h = 0` at 100 mbar, `dh = -R T / (m_bar g) d ln p`, along the local
  vertical, with `m_bar` from the profile's own kind C and `g` the effective gravity of Lindal's G, R
  and W at `r = r0 + h cos psi`. `phi_c`, `r0` and `psi` are those `refrac` itself will find, from
  `refrac.anchor.freeze_anchor` on this profile's label and kind D, so the heights and the reduction
  agree. The integral is the trapezoid in `ln p`, repeated once with `g` at the first pass's heights.
`refrac` uses only `h - h_ref` (REPORT_20_preexecution section 1.2). sigma_T is NaN in kind T
(ruling 4) until SPEC_21: from it, kind T carries the uncertainty the transcription's `[uncertainty]` table
states (SPEC_21 section 1 item 5). The traced bars also stay in the raw bundle.

Manuscript equations implemented: none. No physical value appears in this module.
"""

from __future__ import annotations

import argparse
import csv
import math
import tomllib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import xarray as xr

from casspian.lib import io as cio
from casspian.lib.constants import MOLAR_GAS_CONSTANT
from casspian.lib.gravity import g_eff_vector
from casspian.refrac.anchor import freeze_anchor
from casspian.tools import profile_inputs as pi
from casspian.tools.lindal.build_raw import SEASON_KEYS, read_scalars
from casspian.tools.profile_inputs import (  # noqa: F401  (moved there, SPEC_24; kept under these names for their users)
    ANCHOR_ISOBAR_Pa, hydrostatic_height, insert_level, on_curve, profile_uncertainty, read_trace, sigma_curve)

RAW_TOOL = "casspian-voyager-raw"
INPUTS_TOOL = "casspian-voyager-inputs"


# ---- stage one ------------------------------------------------------------------------------------

def lindal_ammonia(bundle: Path, pressure_Pa) -> np.ndarray:
    """Lindal's Table I ammonia, linear in pressure onto `pressure_Pa` inside his tabulated span, NaN
    outside it, where kind C's declared rule fills (REVIEW_20_step0 ruling 2)."""
    raw = cio.read(bundle, "raw")
    try:
        table1 = raw["table1"].dataset
        p = np.asarray(table1["pressure_Pa"].values, dtype="float64")
        x = np.asarray(table1["nh3_mole_fraction"].values, dtype="float64")
    finally:
        raw.close()
    good = np.isfinite(x)
    p, x = p[good], x[good]
    order = np.argsort(p)
    p, x = p[order], x[order]
    at = np.asarray(pressure_Pa, dtype="float64")
    out = np.interp(at, p, x)
    out[(at < p[0]) | (at > p[-1])] = np.nan
    return out


def build_raw(scalars_toml) -> Path:
    """Build a profile's raw bundle from its scalars transcription. Returns its path."""
    scalars_toml = Path(scalars_toml).resolve()
    with open(scalars_toml, "rb") as handle:
        scalars = tomllib.load(handle)
    source, profile = scalars["source"], scalars["profile"]
    missing = [key for key in SEASON_KEYS if key not in source]
    if missing:
        raise ValueError(f"{scalars_toml}: [source] lacks {missing}")
    here = scalars_toml.parent
    trace_csv = (here / profile["trace"]).resolve()
    ammonia_bundle = (here / profile["ammonia_bundle"]).resolve()
    output = (here / profile["output"]).resolve()

    table, inserted = insert_level(read_trace(trace_csv), ANCHOR_ISOBAR_Pa)
    table["nh3_mole_fraction"] = lindal_ammonia(ammonia_bundle, table["pressure_Pa"])
    names = {
        "pressure_Pa": ("Pa", "pressure, as traced"),
        "temperature_K": ("K", "temperature, as traced"),
        "temperature_uncertainty_K": ("K", "half a drawn error bar, at the pressure where it is drawn; NaN elsewhere"),
        "height_m": ("m", "Lindal's altitude above 1 bar along the local vertical, as traced"),
        "nh3_mole_fraction": ("mol/mol", "Lindal's Table I ammonia, linear in pressure onto these levels "
                                         "inside his tabulated span; blank outside it"),
    }
    variables = {name: (("level",), table[name], {"units": units, "long_name": long_name,
                                                  "value_source": profile["value_source"]})
                 for name, (units, long_name) in names.items() if name in table}
    table1 = xr.Dataset(variables, attrs={"level_order": "increasing pressure",
                                         "inserted_level_Pa": ANCHOR_ISOBAR_Pa if inserted else np.nan})
    groups = {"table1": table1}
    groups.update(read_scalars(scalars_toml))
    data_inputs = [trace_csv, scalars_toml, ammonia_bundle]
    root = xr.Dataset(attrs={
        "title": f"{source['spacecraft']} {source['event']}, Lindal et al. (1985), raw bundle",
        "source": source["citation"],
        "epoch": str(source["observation_date"]),
        "solar_longitude_deg": float(source["solar_longitude_deg"]),
        "subsolar_latitude_deg": float(source["subsolar_latitude_deg"]),
        "solar_longitude_source": str(source["solar_longitude_source"]),
        "input_hashes": cio.input_hashes(data_inputs, output),
    })
    cio.history_append(root, f"{RAW_TOOL}: the trace in SI by exact decimal conversion, increasing pressure; "
                             + (f"one level inserted at {ANCHOR_ISOBAR_Pa:g} Pa, linear in ln p; " if inserted else "")
                             + "Lindal's Table I ammonia carried onto these levels")
    return cio.write(output, root, "raw", groups=groups, created_by=RAW_TOOL)


# ---- stage two ------------------------------------------------------------------------------------

#: What this tool says in the files the shared stage two writes.
WORDS = pi.Words(
    tool=INPUTS_TOOL,
    traced_height_source="Lindal's altitude above 1 bar along the local vertical, as traced (SPEC_15)",
    traced_datum_note="1 bar, Lindal's datum; refrac uses only the height above 100 mbar",
    reduction_set="Lindal's G, R and W",
    height_basis="REVIEW_20_step0 ruling 1",
    isobar_basis="SPEC_20",
)


def build_inputs(control_path, section: str = "stage_two"):
    """Write kinds D and T and the reduction manifest, by the shared stage two. Returns the three paths."""
    return pi.build_traced_inputs(control_path, section, WORDS)


def main_raw(argv=None) -> int:
    parser = argparse.ArgumentParser(prog=RAW_TOOL, description="Build a Voyager profile's raw bundle.")
    parser.add_argument("scalars", help="the profile's scalars transcription, occul_data/lindal/raw/<prefix>_scalars.toml")
    args = parser.parse_args(argv)
    print(f"wrote {build_raw(args.scalars)}")
    return 0


def main_inputs(argv=None) -> int:
    parser = argparse.ArgumentParser(prog=INPUTS_TOOL,
                                     description="Write a Voyager profile's kinds T and D and its reduction manifest.")
    parser.add_argument("control", help="the profile's build file")
    parser.add_argument("--section", default="stage_two", help="section (default stage_two)")
    args = parser.parse_args(argv)
    for written in build_inputs(args.control, args.section):
        print(f"ready {written}")
    return 0


# ---- each profile's uncertainty (SPEC_21 section 1 item 5, REVIEW_21_step0) --------------------------------

UNCERTAINTY_TOOL = "casspian-anchor-uncertainty"


def write_anchor_uncertainty(thermo_path, curve_csv, factor, output, basis) -> Path:
    """An anchor's temperature uncertainty on its own levels, as a data file beside its kind T, for an anchor whose
    registered kind T must not change (Lindal's, REVIEW_21_step0). Columns pressure_mbar, temperature_uncertainty_K."""
    handle = cio.read(Path(thermo_path), "thermo")
    try:
        pressure = np.asarray(handle["pressure_Pa"].values, dtype="float64")
    finally:
        handle.close()
    sigma = float(factor) * on_curve(pressure, sigma_curve(Path(curve_csv)))
    lines = [f"# {line}" for line in basis.splitlines()]
    lines += [f"# Written by {UNCERTAINTY_TOOL} from {Path(curve_csv).name} times {float(factor):g}, on the levels of "
              f"{Path(thermo_path).name}; beyond the drawn bars, the nearest bar.", "pressure_mbar,temperature_uncertainty_K"]
    lines += [f"{p / 100.0:.10g},{s:.4f}" for p, s in zip(pressure, sigma)]
    Path(output).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return Path(output)


def main_uncertainty(argv=None) -> int:
    parser = argparse.ArgumentParser(prog=UNCERTAINTY_TOOL,
                                     description="Write an anchor's temperature uncertainty beside its kind T.")
    parser.add_argument("thermo", help="the anchor's kind T, whose levels the file takes")
    parser.add_argument("curve", help="a traced profile carrying the sigma_T curve")
    parser.add_argument("output", help="the CSV to write")
    parser.add_argument("--factor", type=float, default=1.0)
    parser.add_argument("--basis", required=True, help="the basis, written as the file's comment")
    args = parser.parse_args(argv)
    print(f"wrote {write_anchor_uncertainty(args.thermo, args.curve, args.factor, args.output, args.basis)}")
    return 0
