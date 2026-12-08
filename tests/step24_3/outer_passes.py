"""SPEC_24 section 11l item 6, report only: where the outer loop's last change sits in a hemisphere run of the fit.

Run from the repository root: `python tests/step24_3/outer_passes.py <run directory> [...]`. Each run is made again
as it stands, by the forward model unchanged, with the loop's map kept at every pass by a wrapper about
`transfer._map_from_curves` (nothing in the run is altered). For each pass: the largest change of `ln p` on the mesh
from the pass before, the latitude and pressure of the node that holds it, and how many nodes and latitudes change by
more than the stopping value. Writes `reports/step24_3/outer_passes.log`.
"""

import sys
import time
from pathlib import Path

import numpy as np

from casspian.forward import transfer

NEWLINE = chr(10)


def main(argv) -> int:
    out = []
    original = transfer._map_from_curves
    for run in argv:
        run = Path(run)
        kept = []

        def wrapped(mesh, traced, labels, kept=kept):
            new = original(mesh, traced, labels)
            kept.append((mesh, new))
            return new

        transfer._map_from_curves = wrapped
        began = time.time()
        result = transfer.run(run / f"{run.name}.toml")
        transfer._map_from_curves = original
        out.append(f"{run}: {len(kept)} passes, {time.time() - began:.0f} s; pass, largest |d ln p| from the pass before, at "
                   "planetocentric latitude (deg) and pressure (mbar); nodes and latitudes changing by more than 1e-8; the share of "
                   "those nodes above 1 mbar, and within 5 deg of the mesh's ends")
        for k in range(1, len(kept)):
            mesh, new = kept[k]
            a, b = new.on_nodes(mesh), kept[k - 1][1].on_nodes(mesh)
            d = np.abs(a - b)
            i, j = np.unravel_index(int(np.nanargmax(d)), d.shape)
            lat = np.degrees(mesh.latitude_rad)
            over = d > 1.0e-8
            ends = (np.abs(lat - lat.min()) < 5.0) | (np.abs(lat - lat.max()) < 5.0)
            out.append(f"  {k + 1:2d}  {d[i, j]:.3e}  {lat[i]:+7.2f}  {np.exp(a[i, j]) / 100:10.4f}   {int(over.sum()):7d} {int(over.any(axis=1).sum()):5d}   "
                       f"{(np.mean(np.exp(a[over]) < 100.0) if over.any() else 0.0):.2f}  {(over[ends].sum() / max(over.sum(), 1)):.2f}")
            print(out[-1], flush=True)
        del result
    Path("reports/step24_3/outer_passes.log").write_bytes((NEWLINE.join(out) + NEWLINE).encode("utf-8"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
