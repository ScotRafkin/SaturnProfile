"""`sanchezlavega2000_table2.csv` from `vasavada_saturn_winds.txt`: the table's rows, and nothing else.

SPEC_23 v0.5 section 1 item 1. The source file is Sanchez-Lavega, Rojas and Sada (2000), Icarus 147, 405, Table II,
as received (see `vasavada_saturn_winds.note.md`): planetocentric latitude, planetographic latitude, the mean zonal
wind of each 0.5 deg bin (their Eq. 5) and the standard deviation of the measurements in it (their Eq. 6). The two
rows at the poles that the file itself marks "fake data added here" are left out. Nothing is interpolated, bridged
or filled: 260 rows, each a measurement, ordered from south to north.

The latitude kept is the planetographic one, the source's own convention (their abstract); the file's
planetocentric column is the same latitudes converted and rounded to 0.1 deg, and a reader converts on its own
grid. Run once from the repository root: `python data_static/winds/make_sanchezlavega2000_table2.py`.
"""

from pathlib import Path

from casspian.tools.voyager_clouds.curve import read_table

HERE = Path(__file__).resolve().parent


def main() -> int:
    table = read_table(HERE / "vasavada_saturn_winds.txt")
    lines = ["latitude_planetographic_deg,u_ms,u_rms_ms"]
    lines += [f"{lat:.1f},{u:.1f},{rms:.1f}" for lat, u, rms in zip(table.latitude_deg, table.u_ms, table.u_rms_ms)]
    (HERE / "sanchezlavega2000_table2.csv").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    print(f"{table.latitude_deg.size} rows written, {table.dropped} left out as not data")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
