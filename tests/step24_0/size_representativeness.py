"""SPEC_24 Step 0, item 9: the representativeness of limb rows under both readings, sized.

A reduced calculation on one isobar, not the fit: T(phi) = c + delta(phi), c with a flat prior, delta the prior's
contrast (voyager_fit_4.toml: sigma_T(p) = 2 K (1 bar / p)^(1/2) capped at 15 K, Matern 5/2 over 5 deg). The radio
profiles give T at the equator with the sd of size_boundary.py (rank one, common). Each limb set gives T at its
latitudes with its stated error and, under reading A, sigma_rep(p) independent from latitude to latitude; as the
fit uses gradients along isobars, each dataset carries a free offset ("separate"), or the two limb sets share one
("joined"), which is what reading them as one dataset would give. No vertical coupling, and the fit's smoothing
window is left out: the sizes are indicative.

Limb sets as read for this report: 13 February 2010, nine latitudes 20 S to 20 N every 5 deg (Guerlet et al. 2011);
23 September 2010, 25, 30, 35, 40, 45, 50, 60, 70, 79 N (Sylvestre et al. 2015, Fig. 7). Stated errors: Sylvestre's
Table 2 quadratic sums at their upper ends.

Writes reports/step24_0/representativeness.txt.
"""
from pathlib import Path
import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).parent))
from size_boundary import cases as boundary_cases

#: hPa: the stated error (K), Sylvestre's Table 2 at its upper end; 0.11 hPa is the radio's top layer.
LEVELS = {10.0: 2.0, 1.0: 1.1, 0.3: 2.0, 0.11: 2.0}
FEBRUARY = np.arange(-20.0, 20.1, 5.0)
SEPTEMBER = np.array([25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0, 70.0, 79.0])
REPORT_AT = np.array([-20.0, -10.0, 0.0, 10.0, 20.0, 25.0, 30.0, 45.0, 60.0, 79.0])
FLAT = 1.0e8


def matern52(d, L):
    a = np.sqrt(5.0) * np.abs(d) / L
    return (1.0 + a + a * a / 3.0) * np.exp(-a)


def posterior_sd(p_Pa, stated, radio_sd, rep, joined):
    grid = np.unique(np.concatenate([np.arange(-25.0, 85.1, 1.0), SEPTEMBER, FEBRUARY]))
    sigma_T = min(2.0 * np.sqrt(1.0e5 / p_Pa), 15.0)
    n = grid.size
    sets = [FEBRUARY, SEPTEMBER]
    n_off = 1 if joined else 2
    # unknowns: T on the grid, then the datasets' offsets
    P = np.zeros((n + n_off, n + n_off))
    P[:n, :n] = sigma_T ** 2 * matern52(grid[:, None] - grid[None, :], 5.0) + FLAT
    P[n:, n:] = FLAT * np.eye(n_off)
    rows, var = [], []
    if radio_sd is not None:
        h = np.zeros(n + n_off); h[np.argmin(np.abs(grid))] = 1.0
        rows.append(h); var.append(radio_sd ** 2)
    for k, lats in enumerate(sets):
        for lat in lats:
            h = np.zeros(n + n_off); h[np.argmin(np.abs(grid - lat))] = 1.0; h[n + (0 if joined else k)] = 1.0
            rows.append(h); var.append(stated ** 2 + rep ** 2)
    H, R = np.array(rows), np.diag(var)
    S = H @ P @ H.T + R
    post = P - P @ H.T @ np.linalg.solve(S, H @ P)
    sd = np.sqrt(np.diag(post)[:n])
    return np.array([sd[np.argmin(np.abs(grid - lat))] for lat in REPORT_AT])


def main():
    lines = ["# SPEC_24 Step 0 item 9. Posterior sd (K) of T on an isobar, a reduced calculation (see the script).",
             "# reading A: sigma_rep(p) on every limb row; reading B: none; W: 0.9 K, the rms of Guerlet's 2.5 K peak to peak waves",
             "level_hPa,reading,offsets," + ",".join(f"{v:g}" for v in REPORT_AT)]
    bp, _, _, _, treatments, _, _ = boundary_cases()
    radio = treatments["rank one, common to the profiles"]
    for level, stated in LEVELS.items():
        p = level * 100.0
        radio_sd = float(np.exp(np.interp(np.log(p), np.log(bp), np.log(radio))))
        lines.append(f"# {level:g} hPa: the radio's sd at the equator {radio_sd:.2f} K")
        sigma_rep = min(0.5 * np.sqrt(1.0e5 / p), 15.0)
        for name, rep in (("A", sigma_rep), ("B", 0.0), ("W", 0.9)):
            for joined in (False, True):
                sd = posterior_sd(p, stated, radio_sd, rep, joined)
                lines.append(f"{level:g},{name} ({rep:.1f} K),{'joined' if joined else 'separate'}," + ",".join(f"{v:.1f}" for v in sd))
    out = Path("reports/step24_0/representativeness.txt")
    out.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
