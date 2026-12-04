"""SPEC_24 Step 0, item 6: the upper boundary error as specified (added in quadrature to the stated error, so
correlated in ln p as the radio's own error is, and independent from profile to profile) against a rank-one term,
at the equator, from the radio rows alone.

A reduced calculation, not the fit: the zonal mean T(p) at the equator with a flat prior (the level offset's own,
SPEC_22 section 1 item 1), observed by three profiles on the forward wind grid's layers. Each profile's error is
voyager_fit_4.toml's: its stated error (Matern 3/2 over 0.5 in ln p), the representativeness
0.5 K (1 bar / p)^(1/2) capped at 15 K (Matern 3/2 over 0.5), and the 0.3 K floor once per layer. The stated error
is the one set of bars Schinder et al. (2011) Fig. 1 draws on a profile of the window (Rev 123E), as read from the
drawing commands for this report, given to all three. sigma_b(p) = 15 K (p_b / p), p_b = 0.1 mbar.

Writes reports/step24_0/boundary.txt.
"""
from pathlib import Path
import numpy as np

BARS_mbar = np.array([0.3, 1.0, 3.0, 10.0, 100.0, 1000.0])
BARS_K = np.array([8.0, 6.0, 3.0, 2.0, 0.08, 0.02])
P_B, SIGMA_B = 10.0, 15.0          # Pa, K
N_PROFILES = 3


def matern32(d, L):
    a = np.sqrt(3.0) * np.abs(d) / L
    return (1.0 + a) * np.exp(-a)


def cases():
    """`(p, stated, rep, b, {treatment: posterior sd})` on the layers, and the pieces the second test uses."""
    edges = np.exp(np.arange(np.log(10.0), np.log(1.0e5) + 1e-9, 0.05 * np.log(10.0)))   # the wind grid's nodes
    p = np.sqrt(edges[:-1] * edges[1:])
    x = np.log(p)
    rho = matern32(x[:, None] - x[None, :], 0.5)
    stated = np.exp(np.interp(x, np.log(BARS_mbar * 100.0), np.log(BARS_K)))
    rep = np.minimum(0.5 * np.sqrt(1.0e5 / p), 15.0)
    b = SIGMA_B * P_B / p
    floor = 0.3 ** 2 * np.eye(p.size)
    own = np.outer(rep, rep) * rho + floor
    as_specified = own + np.outer(np.hypot(stated, b), np.hypot(stated, b)) * rho
    without = own + np.outer(stated, stated) * rho
    rank_one = without + np.outer(b, b)
    sd = lambda C: np.sqrt(np.diag(C))
    out = {
        "no boundary term": sd(without / N_PROFILES),
        "as specified": sd(as_specified / N_PROFILES),
        "rank one, independent by profile": sd(rank_one / N_PROFILES),
        "rank one, common to the profiles": sd(without / N_PROFILES + np.outer(b, b)),
    }
    return p, stated, rep, b, out, own, rho


def main():
    p, stated, rep, b, cases, own, rho = globals()["cases"]()
    # The posterior mean's response to one boundary error of SIGMA_B at p_b carried by every profile: the three
    # profiles have one error covariance, so the estimate is their mean under any of the covariances.
    lines = ["# SPEC_24 Step 0 item 6. Posterior sd (K) of the zonal mean T at the equator from three radio profiles alone.",
             "# layer center (mbar), stated, sigma_rep, sigma_b, then the posterior sd under each treatment",
             "p_mbar,stated_K,sigma_rep_K,sigma_b_K," + ",".join(k.replace(",", "") for k in cases)]
    for k in range(p.size):
        if p[k] <= 2.0e3:
            lines.append(f"{p[k] / 100:.4g},{stated[k]:.2f},{rep[k]:.2f},{b[k]:.2f}," + ",".join(f"{v[k]:.2f}" for v in cases.values()))
    # Profiles with unequal stated errors (two at twice the bars): the weights then differ by profile, and the mean
    # responds to a boundary error that is not common.
    stated2 = 2.0 * stated
    R1 = own + np.outer(np.hypot(stated, b), np.hypot(stated, b)) * rho
    R2 = own + np.outer(np.hypot(stated2, b), np.hypot(stated2, b)) * rho
    Q1 = own + np.outer(stated, stated) * rho + np.outer(b, b)
    Q2 = own + np.outer(stated2, stated2) * rho + np.outer(b, b)
    def gain(A, B):   # the weight of profile 1 in the estimate from one profile of A and two of B
        Ai, Bi = np.linalg.inv(A), np.linalg.inv(B)
        return np.linalg.solve(Ai + 2 * Bi, Ai)
    delta = b.copy()                                  # a 15 K error at p_b in profile 1 only
    d_spec, d_rank = gain(R1, R2) @ delta, gain(Q1, Q2) @ delta
    lines.append("# One profile at the drawn bars and two at twice them; a 15 K boundary error in the first profile only.")
    lines.append("# The estimate's response (K) as specified, with a rank-one term, and the difference:")
    for k in range(p.size):
        if p[k] <= 2.0e2:
            lines.append(f"{p[k] / 100:.4g},{d_spec[k]:.2f},{d_rank[k]:.2f},{d_spec[k] - d_rank[k]:+.2f}")
    out = Path("reports/step24_0/boundary.txt")
    out.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
