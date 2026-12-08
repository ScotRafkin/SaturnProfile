"""SPEC_24 section 11m item 2, measurement only: the tabulation rule applied to the reference the product uses.

Run from the repository root: `python tests/step24_3/product_tabulation.py`. The product's derived reference at
n = 4, 8 and 16 points per layer (2 and 1 are `build_step24_3.py`'s), written under `reports/step24_3/` (ignored by
git), each transferred to Rev 125E's latitude and to the reference's own, `forward/step24_3_tab<n>_<tag>`.
`product_tabulation_read.py` reads them.
"""
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_step24_3 as product  # noqa: E402

HERE = Path("reports/step24_3")
NAME = product.NAME
MANIFEST = "occul_data/schinder2011/rev123e_reduction.toml"
UNDER = str(product.FIT / "reduced" / "rev123e_reduced" / "rev123e_reduced.toml")
POINTS = (4, 8, 16)
TARGETS = {"125e": 2.1000001014458456, "123e": 1.5000000780479283}

if __name__ == "__main__":
    began = time.time()
    shutil.copyfile(product.FIT / f"{NAME}_level.nc", HERE / f"{NAME}_level.nc")
    jobs = [(str(HERE / f"{NAME}_level.nc"), MANIFEST, n, f"reference_p{n}", UNDER) for n in POINTS]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for made, levels, margin in pool.map(product.build_reference, jobs):
            print(f"{made}: {levels} levels, smallest stability margin {margin:+.4f} ({time.time() - began:.0f} s)", flush=True)
    wind = f"{product.FIT.as_posix()}/{NAME}_wind.nc"
    runs = [(f"step24_3_tab{n}_{tag}", Path("forward/cassini_base"), f"{NAME}_reference_p{n}", HERE.as_posix(), wind, lat,
             f"SPEC_24 section 11m, the product of {NAME} at {n} points per layer", product.READING)
            for n in POINTS for tag, lat in TARGETS.items()]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for name in pool.map(lambda job: product.make_run(*job), runs):
            print(f"ran {name} ({time.time() - began:.0f} s)", flush=True)
