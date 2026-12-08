"""SPEC_24 Step 3: the control files of the fits that acceptance 6, 7 and 8 compare with `cassini_fit_1`.

Each is `fits/cassini_fit_1/cassini_fit_1.toml` with one thing changed, written under
`reports/step24_3/<name>/<name>.toml` (not tracked; made again by this script):

- `cassini_start_prior`, `cassini_start_voyager`: nothing but the name; the start is the fit script's `--start`
  (acceptance 6).
- `cassini_ref_125i`, `cassini_ref_125e`: the reference and one target exchanged (acceptance 7). A target's `run`
  gives only the target's latitude and the run's inputs, so Rev 123E as a target takes `rev123e_model`, Step 2's run
  to its own latitude under the model's assumptions.
- `cassini_window`: every temperature row dated before 27 April 2010 removed, the radio kept (section 11 item 1;
  acceptance 8). A row dated by an interval is removed if the interval begins before that day. The filtered tables
  keep their file names, so the groups keep their labels. A level left with no row is taken out of its entry, and
  an entry left with no level is taken out.

Run from the repository root: `python tests/step24_3/build_variants.py`.
"""

import re
import tomllib
from pathlib import Path

SOURCE = Path("fits/cassini_fit_1/cassini_fit_1.toml")
HERE = Path("reports/step24_3")
CUT = "2010-04-27"
PROFILES = {"Rev 123E": ("rev123e", "rev123e_model", 1.5000000780479283),
            "Rev 125I": ("rev125i", "cassini_base", -1.5000000694068198),
            "Rev 125E": ("rev125e", "cassini_base_125e", 2.1000001014458456)}


def write(name, text) -> Path:
    text = text.replace('name   = "cassini_fit_1"', f'name   = "{name}"').replace(
        'output = "cassini_fit_1_wind.nc"', f'output = "{name}_wind.nc"').replace(
        'repository_root = "../.."', 'repository_root = "../../.."')
    path = HERE / name / f"{name}.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode("utf-8"))
    tomllib.loads(text)
    return path


def radio(reference) -> str:
    slug, _, latitude = PROFILES[reference]
    out = [f'[radio.reference]\nname = "{reference}"\nlatitude_planetocentric_deg = {latitude!r}\n'
           f'manifest = "occul_data/schinder2011/{slug}_reduction.toml"\n']
    for name, (slug, run, latitude) in PROFILES.items():
        if name != reference:
            out.append(f'[[radio.target]]\nname = "{name}"\nrun  = "{run}"\nlatitude_planetocentric_deg = {latitude!r}\n'
                       f'manifest = "occul_data/schinder2011/{slug}_reduction.toml"\n')
    return "\n".join(out) + "\n"


def main() -> int:
    text = SOURCE.read_bytes().decode("utf-8")
    for name in ("cassini_start_prior", "cassini_start_voyager"):
        print(write(name, text))
    a, b = text.index("[radio.reference]"), text.index("# Temperature rows, one entry per dataset")
    for name, reference in (("cassini_ref_125i", "Rev 125I"), ("cassini_ref_125e", "Rev 125E")):
        print(write(name, text[:a] + radio(reference) + text[b:]))

    # The within-window check.
    window = text
    for entry in tomllib.loads(text)["gradient"]:
        source = Path(entry["data"])
        lines = source.read_bytes().decode("utf-8").splitlines()
        head = [k for k, line in enumerate(lines) if line and not line.startswith("#")][0]
        date = lines[head].split(",").index("date")
        level = lines[head].split(",").index("pressure_mbar")
        kept = [line for line in lines[head + 1:] if line and line.split(",")[date].split("/")[0] >= CUT]
        left = {float(line.split(",")[level]) for line in kept}
        block = re.search(rf'(?ms)^\[\[gradient\]\]\n(?:(?!^\[\[gradient\]\]|^\[stability\]).)*?data = "{re.escape(entry["data"])}".*?(?=^\[\[gradient\]\]|^\[stability\])', window)
        new = block.group(0)
        print(f"{source.name}: {len(kept)} of {len(lines) - head - 1} rows dated on or after {CUT}; levels left {sorted(left)}")
        if not kept:
            new = ""
        else:
            target = HERE / "cassini_window" / source.name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(("\n".join(lines[:head + 1] + kept) + "\n").encode("utf-8"))
            new = new.replace(f'data = "{entry["data"]}"', f'data = "reports/step24_3/cassini_window/{source.name}"')
            for printed in entry["levels_Pa"]:
                if float(printed) not in left:
                    new, count = re.subn(rf'(?m)^"?{re.escape(printed)}"? = .*\n', "", new)
                    assert count == 1
        window = window.replace(block.group(0), new)
    print(write("cassini_window", window))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
