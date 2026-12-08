"""SPEC_24 section 11m item 2: reads the runs of `product_tabulation.py`. Writes
`reports/step24_3/product_tabulation.log`: the product at n against n / 2 points per layer on layer means, the n
the tabulation rule finds for it, closure at Rev 125E at each n, and the product at its reference's own latitude
against its derived reference at each n."""
import pickle
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "step22_2"))
import accept_step22_2 as b  # noqa: E402

HERE = Path("reports/step24_3")
NEWLINE = chr(10)
RUN = {1: "step24_3_half_{}", 2: "cassini_fit_1_product_{}", 4: "step24_3_tab4_{}", 8: "step24_3_tab8_{}", 16: "step24_3_tab16_{}"}
THERMO = {n: (Path("fits/cassini_fit_1/cassini_fit_1_reference_thermo.nc") if n == 2 else HERE / f"cassini_fit_1_reference_p{n}_thermo.nc")
          for n in RUN}

if __name__ == "__main__":
    kept = pickle.load(open(HERE / "cassini_fit_1.pkl", "rb"))
    with open("fits/cassini_fit_1/cassini_fit_1.toml", "rb") as handle:
        import tomllib
        tolerance = float(tomllib.load(handle)["tabulation"]["truncation_tolerance_K"])
    nodes = np.sort(kept["nodes_Pa"])
    edges, centers = np.log(nodes), np.sqrt(nodes[:-1] * nodes[1:])
    level = kept["level"]
    offset = np.full(centers.size, np.nan)
    offset[np.searchsorted(nodes, level["pressure_top_Pa"] * (1 - 1e-9))] = level["level_offset_K"]
    band = centers >= 100.0
    out = ["SPEC_24 section 11m item 2: the tabulation rule applied to the reference the product uses; layer means to 1 mbar, K"]
    means, found = {}, None
    for n in RUN:
        for tag in ("125e", "123e"):
            if (Path("forward") / RUN[n].format(tag)).exists():
                run = b.run_profile(RUN[n].format(tag))
                means[n, tag] = b.means_on(run["p"], run["T"], edges)
    for n in (2, 4, 8, 16):
        d = means[n, "125e"] - means[n // 2, "125e"]
        good = np.isfinite(d) & band
        k = int(np.argmax(np.abs(d[good])))
        size = xr.open_dataset(THERMO[n])["pressure_Pa"].size
        ok = np.max(np.abs(d[good])) <= tolerance
        found = n if ok and found is None else found
        out.append(f"  {n:2d} against {n // 2:2d} points per layer ({size} levels), Rev 125E: largest {np.max(np.abs(d[good])):.4f} K at "
                   f"{centers[good][k] / 100:.1f} mbar, RMS {np.sqrt(np.mean(d[good] ** 2)):.4f}; at 730, 290, 110, 30, 10, 1, 0.3 mbar "
                   + b.row(b.at_standard(centers[np.isfinite(d)], d[np.isfinite(d)]), "{:+8.3f}") + f"; tolerance {tolerance} K: "
                   + ("within" if ok else "over"))
    out.append(f"  the n the rule finds for the product's reference: {found}")
    out.append("closure at Rev 125E, the product's run minus the fit's prediction (its final run's layer mean plus the offset):")
    for n in RUN:
        d = means[n, "125e"] - (kept["final_layer_means"]["Rev 125E"] + offset)
        good = np.isfinite(d) & band
        k = int(np.argmax(np.abs(d[good])))
        out.append(f"  {n:2d} points per layer: largest {np.max(np.abs(d[good])):.4f} K at {centers[good][k] / 100:.1f} mbar, RMS "
                   f"{np.sqrt(np.mean(d[good] ** 2)):.4f}; at 730, 290, 110, 30, 10, 1, 0.3 mbar "
                   + b.row(b.at_standard(centers[np.isfinite(d)], d[np.isfinite(d)]), "{:+8.3f}"))
    out.append("the product at its reference's own latitude minus its derived reference, on the derived levels from 0.2 mbar:")
    for n in RUN:
        if (n, "123e") not in means:
            continue
        thermo = xr.open_dataset(THERMO[n])
        p, T = thermo["pressure_Pa"].values, thermo["temperature_K"].values
        run = b.run_profile(RUN[n].format("123e"))
        d = np.interp(np.log(p), np.log(run["p"]), run["T"], left=np.nan, right=np.nan) - T
        good = np.isfinite(d) & (p >= 20.0)
        out.append(f"  {n:2d} points per layer: RMS {np.sqrt(np.mean(d[good] ** 2)):.3f} K, largest {np.max(np.abs(d[good])):.3f}; near 730, 290, "
                   "110, 30, 10, 1, 0.3 mbar " + b.row(b.at_standard(p[good], d[good]), "{:+8.3f}"))
    print(NEWLINE.join(out))
    (HERE / "product_tabulation.log").write_bytes((NEWLINE.join(out) + NEWLINE).encode("utf-8"))
