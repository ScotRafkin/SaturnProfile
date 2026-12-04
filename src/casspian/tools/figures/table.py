"""Writing what was read: a plain table with its comments on top, the form `lib.io.read_csv` reads."""

from __future__ import annotations

from pathlib import Path


def write_table(path, comments, names, rows, formats) -> Path:
    """`comments` are lines, each written after `# `; `rows` are tuples formatted by `formats` (a format
    specification, or a callable, per column). Written as bytes with `\\n` line ends."""
    def cell(value, how):
        return how(value) if callable(how) else format(value, how)

    lines = [f"# {line}".rstrip() for line in comments]
    lines.append(",".join(names))
    for row in rows:
        lines.append(",".join(cell(value, how) for value, how in zip(row, formats)))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return path


def number_or_blank(specification):
    """A format for a column that may hold NaN, written as an empty cell."""
    return lambda value: "" if value != value else format(value, specification)
