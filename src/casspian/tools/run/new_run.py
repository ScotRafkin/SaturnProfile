"""`casspian-new-run`: a new named run, copied from an existing one. SPEC_05 Step 3 deliverable 4.

`casspian-new-run <name> --from <run directory>` makes `<name>/` beside the run it copies, holding
`<name>_build.toml` and `<name>.toml`: the source run's two control files with every whole-token
occurrence of the source run's name, comments included, replaced by the new name, and nothing
else changed. A whole token is the name not preceded by a letter, digit or underscore and not
followed by a letter or digit; an underscore may follow, since `<run>_` is how a run's files carry
its prefix. So the prefixes, output names, `[inputs]` paths, `[output] product`, `[run] name` and
titles follow, and a path that merely contains the name inside a longer word does not.

One thing more is changed (SPEC_R2 v0.4 section 2): the new run's namelist is given
`[wind] vertical_reading = "spline"`, whatever the source's says or does not say, so that a new run
reads the wind between its pressure nodes as a spline without anyone having to remember. The
forward model's default stays linear, so the source run and every run made before give the numbers
they gave. A run that must be linear is made by changing that one line afterwards.

It makes no inputs. The person edits `[shear]`, `[target]` or whatever the experiment changes,
then runs `casspian-run-inputs` and `casspian-forward` as the runbook says. It refuses if the new
directory exists, and it refuses a source directory without its two control files.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from casspian.lib.control import ControlFileError

TOOL = "casspian-new-run"
#: How a new run reads the wind between its pressure nodes (SPEC_R2 v0.4 section 2).
READING = "spline"


def renamed(text: str, old: str, new: str) -> str:
    """`text` with every whole-token occurrence of `old` replaced by `new`."""
    return re.sub(rf"(?<![A-Za-z0-9_]){re.escape(old)}(?![A-Za-z0-9])", new, text)


def with_wind_reading(text: str, reading: str) -> str:
    """A run namelist's `text` with `[wind] vertical_reading` set to `reading`: the key's line replaced where the
    namelist has it, added to a `[wind]` table that lacks it, or the table written before `[target]` (at the end,
    for a namelist without one)."""
    line = f'vertical_reading = "{reading}"'
    table = re.search(r"(?ms)^\[wind\][^\n]*\n(.*?)(?=^\[|\Z)", text)
    if table is None:
        block = f"[wind]\n{line}\n"
        if "\n[target]" in text:
            return text.replace("\n[target]", f"\n{block}\n[target]", 1)
        return text.rstrip("\n") + f"\n\n{block}"
    body, count = re.subn(r"(?m)^vertical_reading[ \t]*=.*$", line, table.group(1))
    if not count:
        body = line + "\n" + table.group(1)
    return text[:table.start(1)] + body + text[table.end(1):]


def new_run(name: str, source_directory) -> Path:
    """Make the run `name` beside `source_directory`, from its two control files, the namelist with the wind read
    as a spline. Returns it."""
    source = Path(source_directory).resolve()
    old = source.name
    files = [source / f"{old}_build.toml", source / f"{old}.toml"]
    missing = [path.name for path in files if not path.exists()]
    if missing:
        raise ControlFileError(f"{source}: a run directory holds {old}_build.toml and {old}.toml; "
                               f"missing {missing}.")
    target = source.parent / name
    # Without exist_ok, so that an existing run is never written over: mkdir raises
    # FileExistsError (SPEC_R1 section 2).
    target.mkdir()
    for path in files:
        text = renamed(path.read_bytes().decode("utf-8"), old, name)
        if path is files[1]:
            text = with_wind_reading(text, READING)
        (target / path.name.replace(old, name, 1)).write_bytes(text.encode("utf-8"))
    return target


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog=TOOL, description="Make a new forward run from an existing run's control files.")
    parser.add_argument("name", help="the new run's name, which becomes its prefix")
    parser.add_argument("--from", dest="source", required=True,
                        help="the run directory to copy, for example forward/lindal_transfer")
    args = parser.parse_args(argv)
    print(f"made {new_run(args.name, args.source)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
