"""The Cassini equatorial radio profiles of Schinder et al. (2011): the raw bundle (stage one) and stage two.

SPEC_24 v0.3 section 4 and Step 2. The source-specific layer for the three profiles of the window, read from
the paper's Fig. 1 by `radio_profiles.py`: Rev 123E, Rev 125I and Rev 125E. Every tool from the standard kinds
on is the shared one.

**Stage one** (`python -m casspian.tools.schinder2011.build_raw raw <scalars>`) reads a profile's scalars
transcription and the read table it names, and writes the raw bundle: the rows in increasing pressure, each
printed value converted once in exact decimal, with a level at exactly 100 mbar, the anchor isobar, inserted
where the table has none. The paper's mixture is hydrogen and helium only, so the bundle has no ammonia column.

**Stage two** (`... build_raw inputs <build file>`) is the shared one for a traced profile
(`tools.profile_inputs.build_traced_inputs`): kind D from the transcription's surfaces, the planetographic label
from the paper's planetocentric latitude, heights hydrostatic from 100 mbar under the paper's own gravity,
rotation and wind (no radius or altitude is published), the uncertainty with the boundary term, kind T and the
manifest.

Manuscript equations implemented: none. No physical value appears in this module.
"""

from __future__ import annotations

import argparse
import tomllib
from pathlib import Path

import numpy as np
import xarray as xr

from casspian.lib import io as cio
from casspian.tools import profile_inputs as pi
from casspian.tools.lindal.build_raw import SEASON_KEYS, read_scalars

RAW_TOOL = "casspian.tools.schinder2011.build_raw raw"
INPUTS_TOOL = "casspian.tools.schinder2011.build_raw inputs"

#: What this tool says in the files the shared stage two writes.
WORDS = pi.Words(
    tool=INPUTS_TOOL,
    traced_height_source="",
    traced_datum_note="",
    reduction_set="Schinder's G and R and the kind W that stands for his wind",
    height_basis="SPEC_24 section 4",
    isobar_basis="SPEC_24 section 4",
    label_basis="SPEC_18 section 5 ruling 1; SPEC_24 section 4",
)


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
    output = (here / profile["output"]).resolve()

    table, inserted = pi.insert_level(pi.read_trace(trace_csv), pi.ANCHOR_ISOBAR_Pa)
    names = {
        "pressure_Pa": ("Pa", "pressure, as read from the figure"),
        "temperature_K": ("K", "temperature, as read from the figure"),
        "temperature_uncertainty_K": ("K", "half a drawn error bar, at the pressure where it is drawn; NaN elsewhere"),
    }
    variables = {name: (("level",), table[name], {"units": units, "long_name": long_name,
                                                  "value_source": profile["value_source"]})
                 for name, (units, long_name) in names.items()}
    table1 = xr.Dataset(variables, attrs={"level_order": "increasing pressure",
                                         "inserted_level_Pa": pi.ANCHOR_ISOBAR_Pa if inserted else np.nan})
    groups = {"table1": table1}
    groups.update(read_scalars(scalars_toml))
    root = xr.Dataset(attrs={
        "title": f"{source['spacecraft']} {source['event']}, Schinder et al. (2011), raw bundle",
        "source": source["citation"],
        "epoch": str(source["observation_date"]),
        "solar_longitude_deg": float(source["solar_longitude_deg"]),
        "subsolar_latitude_deg": float(source["subsolar_latitude_deg"]),
        "solar_longitude_source": str(source["solar_longitude_source"]),
        "input_hashes": cio.input_hashes([trace_csv, scalars_toml], output),
    })
    cio.history_append(root, f"{RAW_TOOL}: the read table in SI by exact decimal conversion, increasing pressure"
                             + (f"; one level inserted at {pi.ANCHOR_ISOBAR_Pa:g} Pa, linear in ln p" if inserted else ""))
    return cio.write(output, root, "raw", groups=groups, created_by=RAW_TOOL)


def build_inputs(control_path, section: str = "stage_two"):
    """Write kinds D and T and the reduction manifest, by the shared stage two. Returns the three paths."""
    return pi.build_traced_inputs(control_path, section, WORDS)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    stages = parser.add_subparsers(dest="stage", required=True)
    stages.add_parser("raw", help="stage one").add_argument("scalars", help="raw/<profile>_scalars.toml")
    inputs = stages.add_parser("inputs", help="stage two")
    inputs.add_argument("control", help="the profile's build file")
    inputs.add_argument("--section", default="stage_two")
    args = parser.parse_args(argv)
    if args.stage == "raw":
        print(f"wrote {build_raw(args.scalars)}")
    else:
        for written in build_inputs(args.control, args.section):
            print(f"ready {written}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
