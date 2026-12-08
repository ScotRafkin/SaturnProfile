"""SPEC_24 v0.17 section 11o: closure off the equator, on the temperature rows.

For a fit and its product's section, at every temperature row's latitude and level, over its row width:

* the retrieved temperature (the row's local fit of the data), the product's section, and the fit's own model
  temperature at its final state: the model's balance `dT/dphi = unit s + a T` integrated along each isobar of the
  row's layer from the reference's latitude, where it starts at the product's own value, then averaged over the
  layer as the row's operator averages;
* each row's observed gradient, the fit's model gradient (the row's `h`), and the product's gradient, the section's
  `d ln T / dphi` along the same isobars averaged the same way;
* each row's error (its own, and with the correlated parts) against the prior's standard deviation of the same
  model gradient.

Nothing is fitted and nothing of a fit's is written to. The Cassini fit's control file is read from a copy under
`reports/step24_3/rows_diag/`, so that the profiles it reduces when read are not made again under the fit's own
directory.

Usage: python tests/step24_3/rows_off_equator.py cassini|voyager. Writes `reports/step24_3/rows_off_equator_<which>.log`
and `.npz`.
"""

import importlib.util
import pickle
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

from casspian.tools.estimation import driver
from casspian.tools.estimation.gradient import layer_pressures, layer_weights

warnings.filterwarnings("ignore")
HERE = Path("reports/step24_3")
NEWLINE = chr(10)
PER_DEG = np.pi / 180.0


def cassini():
    work = HERE / "rows_diag"
    work.mkdir(parents=True, exist_ok=True)
    text = Path("fits/cassini_fit_1/cassini_fit_1.toml").read_bytes().decode("utf-8")
    if text.count('repository_root = "../.."') != 1:
        raise ValueError("the control file's repository_root is not as expected")
    (work / "cassini_fit_1.toml").write_bytes(text.replace('repository_root = "../.."', 'repository_root = "../../.."').encode("utf-8"))
    problem = driver.read_control(work / "cassini_fit_1.toml")
    kept = pickle.load(open(HERE / "cassini_fit_1.pkl", "rb"))
    problem.gradients.size(kept["sizes"])
    data = {"groups": np.asarray(kept["observed_groups"]).astype(str), "h": kept["observed_h"]}
    return problem, np.asarray(kept["state"], dtype="float64"), Path("sections/cassini_fit_1_product/cassini_fit_1_product_section.nc"), data


def voyager():
    spec = importlib.util.spec_from_file_location("fit4_linearization", "tests/step24_3/fit4_linearization.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    _, problem, state, _ = module.problem_at_final()
    return problem, state, Path("sections/voyager_fit_4_product/voyager_fit_4_product_section.nc"), None


def section_on(path, pressures):
    """The section's temperature at each of `pressures` along its latitudes, `(pressure, latitude)`, NaN where a
    column does not reach the pressure; and its latitudes."""
    with xr.open_dataset(path) as s:
        lat = np.asarray(s["latitude_planetocentric_deg"].values, dtype="float64")
        p = np.asarray(s["pressure_Pa"].values, dtype="float64")
        T = np.asarray(s["temperature_K"].values, dtype="float64")
    out = np.full((pressures.size, lat.size), np.nan)
    for i in range(lat.size):
        good = np.isfinite(p[i]) & np.isfinite(T[i])
        order = np.argsort(p[i][good])
        x, y = np.log(p[i][good][order]), np.log(T[i][good][order])
        inside = (np.log(pressures) >= x[0]) & (np.log(pressures) <= x[-1])
        out[inside, i] = np.exp(np.interp(np.log(pressures[inside]), x, y))
    return out, lat


def integrate(phi, forcing, a, start, T0):
    """`dT/dphi = forcing + a T` on the grid `phi` from index `start`, where `T = T0`, both ways by the trapezoid."""
    T = np.full(phi.size, np.nan)
    T[start] = T0
    for step in (1, -1):
        k = start
        while 0 <= k + step < phi.size:
            n = k + step
            h = phi[n] - phi[k]
            if not np.isfinite(forcing[n] + a[n] + forcing[k] + a[k]):
                break
            T[n] = (T[k] * (1.0 + 0.5 * h * a[k]) + 0.5 * h * (forcing[k] + forcing[n])) / (1.0 - 0.5 * h * a[n])
            k = n
    return T


def main(which):
    problem, state, section_path, data = {"cassini": cassini, "voyager": voyager}[which]()
    basis = problem.basis
    wind = driver.wind_dataset(problem, state)
    lat = problem.lat
    lat_g = np.asarray(problem.wind["latitude_planetographic_deg"].values, dtype="float64")
    phi = np.radians(lat)
    centers = problem.gradients.placements()
    level_p = [layer_pressures(*center) for center in centers]
    flat_p = np.concatenate(level_p)
    cuts = np.cumsum([p.size for p in level_p])[:-1]
    with ProcessPoolExecutor(max_workers=driver.WORKERS) as pool:
        chunks = np.array_split(np.arange(flat_p.size), driver.WORKERS)
        unit = np.vstack(list(pool.map(driver._weight_job, [(wind, problem.composition, problem.gravity, problem.rotation,
                                                              flat_p[c], lat.size) for c in chunks if c.size])))
        terms = np.vstack(list(pool.map(driver._term_job, [(wind, problem.gravity, problem.rotation, p) for p in flat_p])))
    unit_levels, terms_levels = np.split(unit, cuts), np.split(terms, cuts)
    at = {center: (unit_levels[k], terms_levels[k], center[0]) for k, center in enumerate(centers)}
    block = problem.gradients.block(basis, state[:basis.size], at, lat)
    padded = basis.pad(block.H)
    prior_sd = np.sqrt(np.maximum(np.einsum("mi,mi->m", problem.prior.apply(padded), padded), 0.0))
    total_sd = np.sqrt(np.diag(block.R))
    reference = float(problem.radio.reference.latitude_deg)
    start = int(np.argmin(np.abs(lat - reference)))
    lat_all = basis.lat_matrix(lat)

    lines = [f"{problem.name}: the temperature rows off the equator, at the fit's final state. The product's section {section_path}.",
             f"The fit's own model temperature: the balance integrated along each isobar from {lat[start]:+.1f} deg planetocentric, the "
             f"grid latitude nearest the reference's {reference:+.2f}, where it starts at the section's value.",
             "Latitudes planetographic, planetocentric in parentheses. Gradients in K per degree of planetocentric latitude, a "
             "row's d ln T / dphi times its retrieved temperature.", ""]
    keep, first = {}, 0
    for level in problem.gradients.levels:
        n = level.indices.size
        rows = slice(first, first + n)
        first += n
        P, weights = layer_pressures(level.pressure_Pa, level.thickness), layer_weights(level.thickness)
        u, a, _ = at[(level.pressure_Pa, level.thickness)]
        x_parts = basis.x_matrix(P)
        shear = np.stack([basis.row(lat_all, np.repeat(x_parts[q:q + 1], lat.size, axis=0)) @ state[:basis.size] for q in range(P.size)])
        section, lat_s = section_on(section_path, P)
        at_start = np.array([np.interp(lat[start], lat_s, section[q]) for q in range(P.size)])
        model = np.stack([integrate(phi, u[q] * shear[q], a[q], start, at_start[q]) for q in range(P.size)])
        T_fit = weights @ model
        T_product = np.interp(lat, lat_s, weights @ section, left=np.nan, right=np.nan)
        slope_s = np.stack([np.gradient(np.log(section[q]), np.radians(lat_s)) for q in range(P.size)])
        g_product = np.interp(lat, lat_s, weights @ slope_s, left=np.nan, right=np.nan)
        # The model's gradient formed at the model's own temperature, not the retrieved one.
        g_fit_T = weights @ (u * shear / model + a)
        i = level.indices
        T_obs = level.temperature_K
        scale = T_obs * PER_DEG
        y, h = level.y * scale, block.h[rows] * scale
        h_kept = None
        if data is not None:
            h_kept = np.asarray(data["h"])[data["groups"] == level.name] * scale
        gp, gf = g_product[i] * scale, g_fit_T[i] * scale
        rms = lambda v: float(np.sqrt(np.nanmean(np.square(v))))
        big = lambda v: float(v[int(np.nanargmax(np.abs(v)))])
        lines += [
            f"{level.name}: {n} rows; the layer {level.pressure_Pa / 100:g} mbar, {level.thickness:g} in ln p "
            f"({P.min() / 100:.3g} to {P.max() / 100:.3g} mbar sampled)"
            + ("" if h_kept is None else f"; the rows' h here against the fit's own at its final state: largest difference "
                                         f"{np.max(np.abs(h - h_kept)):.2e} K/deg"),
            f"  temperature, K: product minus retrieved RMS {rms(T_product[i] - T_obs):.2f}, largest {big(T_product[i] - T_obs):+.2f}; "
            f"the fit's model minus retrieved RMS {rms(T_fit[i] - T_obs):.2f}, largest {big(T_fit[i] - T_obs):+.2f}; "
            f"the fit's model minus the product RMS {rms(T_fit[i] - T_product[i]):.2f}, largest {big(T_fit[i] - T_product[i]):+.2f}",
            f"  gradient, K/deg: observed minus the fit's rows RMS {rms(y - h):.3f}, largest {big(y - h):+.3f}; observed minus the "
            f"product RMS {rms(y - gp):.3f}, largest {big(y - gp):+.3f}; the fit's rows minus the product RMS {rms(h - gp):.3f}, "
            f"largest {big(h - gp):+.3f}; the model's gradient at its own temperature minus the product RMS {rms(gf - gp):.3f}",
            f"  the rows' error, K/deg: their own median {np.median(level.sigma * scale):.3f}; with the correlated parts median "
            f"{np.median(total_sd[rows] * scale):.3f}; the prior's sd of the same model gradient median "
            f"{np.median(prior_sd[rows] * scale):.3f}, smallest {np.min(prior_sd[rows] * scale):.3f}, largest {np.max(prior_sd[rows] * scale):.3f}",
            "  latitude; retrieved T, product T, fit's model T; gradient observed, fit's row, product; the row's error, with "
            "correlated parts, the prior's sd"]
        for k in range(n):
            j = i[k]
            lines.append(f"    {lat_g[j]:+6.1f} ({lat[j]:+6.1f})  {T_obs[k]:7.2f} {T_product[j]:7.2f} {T_fit[j]:7.2f}   "
                         f"{y[k]:+7.3f} {h[k]:+7.3f} {gp[k]:+7.3f}   {level.sigma[k] * scale[k]:6.3f} {total_sd[rows][k] * scale[k]:6.3f} "
                         f"{prior_sd[rows][k] * scale[k]:6.3f}")
        lines.append("")
        keep[level.name] = dict(latitude_planetocentric_deg=lat[i], latitude_planetographic_deg=lat_g[i], T_retrieved=T_obs,
                                T_product=T_product[i], T_fit=T_fit[i], g_observed=y, g_row=h, g_product=gp, sigma=level.sigma * scale,
                                sigma_total=total_sd[rows] * scale, prior_sd=prior_sd[rows] * scale,
                                T_fit_all=T_fit, T_product_all=T_product)
    np.savez(HERE / f"rows_off_equator_{which}.npz", latitude_all=lat, **{f"{name}|{key}": value for name, d in keep.items()
                                                                           for key, value in d.items()})
    (HERE / f"rows_off_equator_{which}.log").write_bytes((NEWLINE.join(lines) + NEWLINE).encode("utf-8"))
    print(NEWLINE.join(lines))


if __name__ == "__main__":
    main(sys.argv[1])
