"""SPEC_24 Step 3, report only: the composition correction of section 11c sized on every temperature-row dataset,
and the infrared's absolute temperatures against the delivered field (section 11h). The fit, its rows and its
acceptance are unchanged; nothing here is built into the model.

Run from the repository root after `build_step24_3.py`: `python tests/step24_3/infrared_absolute.py`. Reads the
product's section, the fit's kept memory and control file and the datasets' tables; writes
`reports/step24_3/infrared_absolute.log` and `reports/figures/step24_3_infrared_absolute.png`.

**The delivered temperature at a row** is the product's section at the row's latitude (linear between the section's
latitudes), averaged uniformly in `ln p` over the row's layer, the dataset's own width, as the gradient operator
averages the model.

**The first-order correction (section 11c).** For a level set by the collision-induced continuum, a retrieval made
with one composition and read under another has its temperatures at pressures moved by
`delta ln p = -(1/2) [ln(f / mu)_model - ln(f / mu)_retrieval]`, with `f = x_H2^2 + rho x_H2 x_He` the pair-weighted
opacity per unit of the H2-H2 pair strength and `mu` the mean molar mass. `rho` is the H2-He pair strength over the
H2-H2 one in the band that sets the level. **No sourced value of `rho` is in the repository:** the retrievals cite
Borysow et al. (1985, 1988) and Orton et al. (2007) for the coefficients, which are tables this project does not
hold. Every number is therefore given for `RHO`, a range, and the author is asked for the value. The retrieval's
temperature at a pressure then changes by `-(dT / d ln p) delta ln p`, the lapse rate the delivered field's own over
the row's layer.

**Each dataset's retrieval composition, from its paper** (not a key yet):
* Fletcher et al. (2016): helium at a mole fraction of 0.135, methane 4.7e-3 (pp. 140, 141).
* Sinclair et al. (2014): not stated. Taken as Fletcher's, the same retrieval code (NEMESIS) and group; so marked.
* Sylvestre et al. (2015): He/H2 = 0.1355, methane 4.5e-3 with the vertical profile of Moses et al. (pp. 226, 227);
  its own Table 2 gives the temperature error from He/H2 between 0.08 and 0.16 as up to 1.9 K at 10 hPa and 0.4 K at
  1 hPa, and from methane's 20 percent as 0.1 K at 10 hPa and 0.7 K at 1 hPa.
"""

from __future__ import annotations

import pickle
import sys
import tomllib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import xarray as xr  # noqa: E402

from casspian.lib import io as cio  # noqa: E402
from casspian.tools.estimation.gradient import layer_pressures, layer_weights, read_levels  # noqa: E402

HERE = Path("reports/step24_3")
FIG = Path("reports/figures")
NAME = "cassini_fit_1"
CONTROL = Path("fits") / NAME / f"{NAME}.toml"
SECTION = Path("sections") / f"{NAME}_product" / f"{NAME}_product_section.nc"
MODEL = Path("data_static/composition/model_composition.nc")
NEWLINE = chr(10)
#: The H2-He pair strength over the H2-H2 one: a range, no sourced value being held (the module's note).
RHO = (0.5, 1.0, 2.0)
#: Each dataset's retrieval composition as mole fractions (H2, He, CH4), and whether its paper states it.
RETRIEVAL = {"fletcher2016_fig4": ((1.0 - 0.135 - 4.7e-3, 0.135, 4.7e-3), "stated"),
             "sinclair2014_fig8": ((1.0 - 0.135 - 4.7e-3, 0.135, 4.7e-3), "not stated; taken as Fletcher et al. (2016)"),
             "sylvestre2015_fig7": ((1.0 / 1.14, 0.1355 / 1.14, 4.5e-3), "stated")}
#: What sets each group's level (section 11h item 2).
CONTINUUM = ("fletcher2016_fig4 110 mbar", "fletcher2016_fig4 330 mbar", "sinclair2014_fig8 145.1 mbar")
MOLAR = {"H2": 2.01588e-3, "He": 4.002602e-3, "CH4": 16.0425e-3}
#: Guerlet et al. (2018) Fig. 3, the 2010 panel, read by eye at Step 1 (REPORT_24_step1): contour value (K), the
#: isobar (Pa) and the planetographic latitude of the crossing. A check, not data.
GUERLET = ((110.0, 1000.0, -12.6), (110.0, 1000.0, -10.6), (140.0, 100.0, -4.8), (140.0, 100.0, 7.7))
LINES = []


def say(text=""):
    print(text, flush=True)
    LINES.append(text)


def shift(model, retrieval, rho) -> float:
    """`delta ln p` of a continuum level read under the model's composition (the module's note)."""
    def ln_f_over_mu(x):
        h2, he, ch4 = x
        return np.log((h2 * h2 + rho * h2 * he) / (h2 * MOLAR["H2"] + he * MOLAR["He"] + ch4 * MOLAR["CH4"]))
    return -0.5 * float(ln_f_over_mu(model) - ln_f_over_mu(retrieval))


class Field:
    """The product's section as a function of planetocentric latitude and pressure."""

    def __init__(self, section):
        self.lat = section["latitude_planetocentric_deg"].values
        p, T = section["pressure_Pa"].values, section["temperature_K"].values
        self.columns = []
        for i in range(self.lat.size):
            good = np.isfinite(p[i]) & np.isfinite(T[i])
            order = np.argsort(p[i][good])
            self.columns.append((np.log(p[i][good][order]), T[i][good][order]))

    def at(self, lat_c, pressure_Pa) -> np.ndarray:
        x = np.log(np.atleast_1d(pressure_Pa))
        j = int(np.clip(np.searchsorted(self.lat, lat_c) - 1, 0, self.lat.size - 2))
        w = (lat_c - self.lat[j]) / (self.lat[j + 1] - self.lat[j])
        if w < -1e-9 or w > 1 + 1e-9:
            return np.full(x.size, np.nan)
        a, b = (np.interp(x, lx, T, left=np.nan, right=np.nan) for lx, T in (self.columns[j], self.columns[j + 1]))
        return (1 - w) * a + w * b

    def layer(self, lat_c, pressure_Pa, thickness) -> float:
        return float(layer_weights(thickness) @ self.at(lat_c, layer_pressures(pressure_Pa, thickness)))

    def lapse(self, lat_c, pressure_Pa, thickness) -> float:
        """The layer's mean `dT / d ln p`."""
        ends = self.at(lat_c, pressure_Pa * np.exp(np.array([0.5, -0.5]) * thickness))
        return float((ends[0] - ends[1]) / thickness)


def dates_of(path) -> list:
    """The `date` column of a dataset's table, as text, in the rows' order."""
    rows = [line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
    column = rows[0].split(",").index("date")
    return [line.split(",")[column] for line in rows[1:]]


def smoothed(p, T, pressure_Pa, thickness) -> float:
    order = np.argsort(p)
    x = np.log(layer_pressures(pressure_Pa, thickness))
    return float(layer_weights(thickness) @ np.interp(x, np.log(p[order]), T[order], left=np.nan, right=np.nan))


def main() -> int:
    kept = pickle.load(open(HERE / f"{NAME}.pkl", "rb"))
    with open(CONTROL, "rb") as handle:
        control = tomllib.load(handle)
    with xr.open_dataset(SECTION) as handle:
        field = Field(handle.load())
    lat_c, lat_g = kept["latitude_planetocentric_deg"], kept["latitude_planetographic_deg"]
    centric = lambda g: float(np.interp(g, lat_g, lat_c))
    graphic = lambda c: float(np.interp(c, lat_c, lat_g))
    tree = xr.open_datatree(MODEL)
    root = tree.to_dataset(inherit=False)
    model = (float(root["x_H2"].values.ravel()[0]), float(root["x_He"].values.ravel()[0]), 0.0)
    number = lambda t: {float(k): v for k, v in t.items()}

    say("SPEC_24 Step 3, report only: the composition correction (section 11c) and the infrared's absolute temperatures (section 11h)")
    say(f"the model's composition ({MODEL.name}): H2 {model[0]:.4f}, He {model[1]:.4f} by mole; no methane in it")
    say("the level shift of a continuum level read under the model's composition, delta ln p, by the H2-He pair strength over the "
        "H2-H2 one (rho; no sourced value is held, the module's note):")
    for stem, (x, stated) in RETRIEVAL.items():
        say(f"    {stem}: retrieval H2 {x[0]:.4f}, He {x[1]:.4f}, CH4 {x[2]:.4f} ({stated}): " + "; ".join(
            f"rho {rho:g}: {shift(model, x, rho):+.4f}" for rho in RHO))
    say("    a check against Fletcher et al. (2007), Fig. 6 (He/H2 from 0.135 to 0.05 and to 0.20; the largest change in T between 100 "
        "and 1000 mbar 6 K): the same formula for those two changes, with the delivered lapse rate at the equator, K:")
    nominal = (1 / 1.135, 0.135 / 1.135, 0.0)
    for ratio in (0.05, 0.20):
        other = (1 / (1 + ratio), ratio / (1 + ratio), 0.0)
        parts = []
        for rho in RHO:
            d = shift(other, nominal, rho)
            parts.append(f"rho {rho:g}: delta ln p {d:+.3f}, " + ", ".join(
                f"{-field.lapse(0.0, p, 1.3) * d:+.1f} at {p / 100:.0f} mbar" for p in (11000.0, 33000.0, 60000.0)))
        say(f"        He/H2 {ratio}: " + "; ".join(parts))
    say()

    # Every row of every dataset, by group.
    groups, tables = {}, {}
    levels = []
    for g in control["gradient"]:
        stem = Path(g["data"]).stem
        with open(g["properties"], "rb") as handle:
            properties = tomllib.load(handle)
        thickness = number(properties.get("layer_thickness_ln_p", {}))
        table = cio.read_csv(g["data"])
        tables[stem] = table
        levels += read_levels(table, stem, number(g["levels_Pa"]), lat_c, lat_g, g["sample_deg"], g["gap_deg"], thickness,
                              (g["systematic"]["latitude_correlation_deg"], g["systematic"]["form"]),
                              number(properties.get("level_range_Pa", {})))
        for printed, pressure in number(g["levels_Pa"]).items():
            rows = table["pressure_mbar"] == printed
            lat = table["latitude_planetographic_deg"][rows]
            delivered = np.array([field.layer(centric(x), pressure, thickness[printed]) for x in lat])
            lapse = np.array([field.lapse(centric(x), pressure, thickness[printed]) for x in lat])
            groups[f"{stem} {printed:g} mbar"] = {
                "stem": stem, "pressure": float(pressure), "thickness": float(thickness[printed]), "lat": lat,
                "T": table["temperature_K"][rows], "sigma": table["temperature_uncertainty_K"][rows],
                "date": np.array(dates_of(g["data"]))[rows], "delivered": delivered, "lapse": lapse}

    say("1 to 3. delivered minus retrieved, K, every row of every dataset at its own latitude and level; the mean offset with its "
        "standard error, the RMS about it beside the rows' stated errors (median); within 5 deg of the equator and poleward of it; "
        "by 20 deg bands of planetographic latitude:")
    for name, g in groups.items():
        r = g["delivered"] - g["T"]
        good = np.isfinite(r)
        continuum = name in CONTINUUM
        say(f"  {name} ({'the collision-induced continuum' if continuum else 'methane emission, no correction applied'}; "
            f"{int(good.sum())} rows of {r.size}; the row's width {g['thickness']} in ln p; dates {sorted(set(g['date']))[0]} to "
            f"{sorted(set(g['date']))[-1]}):")

        def stats(mask, values=r):
            m = mask & good
            if m.sum() < 2:
                return f"{int(m.sum())} rows" + (f", {values[m][0]:+.2f}" if m.sum() == 1 else "")
            return (f"{values[m].mean():+.2f} +- {values[m].std(ddof=1) / np.sqrt(m.sum()):.2f} (RMS about it {values[m].std(ddof=1):.2f}; "
                    f"{int(m.sum())} rows)")

        say(f"      all: {stats(np.ones(r.size, bool))}; the rows' stated errors, median {np.median(g['sigma'][good]):.2f} K")
        say(f"      within 5 deg of the equator: {stats(np.abs(g['lat']) <= 5.0)}; poleward of 5 deg: {stats(np.abs(g['lat']) > 5.0)}")
        say("      by latitude: " + "; ".join(f"{a:+d} to {a + 20:+d}: {stats((g['lat'] >= a) & (g['lat'] < a + 20))}"
                                             for a in range(-80, 80, 20) if ((g["lat"] >= a) & (g["lat"] < a + 20) & good).any()))
        if continuum:
            x, _ = RETRIEVAL[g["stem"]]
            for rho in RHO:
                d = shift(model, x, rho)
                corrected = g["T"] - g["lapse"] * d
                rc = g["delivered"] - corrected
                say(f"      with the correction, rho {rho:g} (delta ln p {d:+.4f}; the retrieved T moves by {np.nanmean(-g['lapse'] * d):+.2f} K "
                    f"on average, {np.nanmin(-g['lapse'] * d):+.2f} to {np.nanmax(-g['lapse'] * d):+.2f}): all {stats(np.ones(r.size, bool), rc)}; "
                    f"within 5 deg {stats(np.abs(g['lat']) <= 5.0, rc)}")
        else:
            x, stated = RETRIEVAL[g["stem"]]
            say(f"      to first order a methane abundance error shifts the level by delta ln p = -delta ln q_CH4; with the delivered lapse "
                f"rate (mean {np.nanmean(g['lapse']):+.1f} K per unit ln p) a 20 percent error is {abs(np.nanmean(g['lapse'])) * 0.2:.1f} K "
                f"here; the retrieval's methane {x[2]:.1e} ({'stated' if g['stem'] != 'sinclair2014_fig8' else 'not stated in the paper; Fletcher value shown'}); not applied")
    say("  by pressure, the mean offsets in order of level: " + "; ".join(
        f"{name.split(' ', 1)[1]} ({name.split('_')[0]}) {np.nanmean(g['delivered'] - g['T']):+.2f}"
        for name, g in sorted(groups.items(), key=lambda kv: -kv[1]["pressure"])))
    say()

    say("section 11c: the correction on the gradient rows, the latitude variation of (lapse rate times level shift), K per degree of "
        "planetocentric latitude, beside the rows' own gradient errors:")
    for level in levels:
        if level.name not in CONTINUUM:
            continue
        stem = level.name.split(" ")[0]
        x, _ = RETRIEVAL[stem]
        at = lat_c[level.indices]
        lapse = np.array([field.lapse(c, level.pressure_Pa, level.thickness) for c in at])
        error = level.sigma * level.temperature_K * np.pi / 180.0
        parts = []
        for rho in RHO:
            c = -lapse * shift(model, x, rho)
            slope = np.gradient(c, at)
            k = int(np.nanargmax(np.abs(slope)))
            parts.append(f"rho {rho:g}: the correction {np.nanmin(c):+.2f} to {np.nanmax(c):+.2f} K; its gradient RMS "
                         f"{np.sqrt(np.nanmean(slope ** 2)):.4f}, largest {slope[k]:+.4f} at {graphic(at[k]):+.1f} ({at[k]:+.1f}); over the "
                         f"rows' errors RMS {np.sqrt(np.nanmean((slope / error) ** 2)):.2f}, largest {np.nanmax(np.abs(slope / error)):.2f}")
        say(f"  {level.name} ({level.indices.size} rows; the rows' gradient errors median {np.median(error):.4f} K/deg): " + "; ".join(parts))
    say()

    say("4. the vertical correlation of the residuals (each about its level's mean offset), for the rows of a dataset at one latitude "
        "and date at both of its levels:")
    for stem in RETRIEVAL:
        names = [n for n in groups if groups[n]["stem"] == stem]
        if len(names) != 2:
            continue
        a, b = (groups[n] for n in names)
        key = lambda g: [(float(x), d) for x, d in zip(g["lat"], g["date"])]
        ka, kb = key(a), key(b)
        pairs = [(i, kb.index(k)) for i, k in enumerate(ka) if k in kb]
        ra = np.array([a["delivered"][i] - a["T"][i] for i, _ in pairs])
        rb = np.array([b["delivered"][j] - b["T"][j] for _, j in pairs])
        good = np.isfinite(ra) & np.isfinite(rb)
        gap = abs(np.log(a["pressure"] / b["pressure"]))
        if good.sum() < 3:
            say(f"  {stem}: {int(good.sum())} pairs, too few")
            continue
        corr = float(np.corrcoef(ra[good], rb[good])[0, 1])
        lag = f"{gap / -np.log(corr):.1f} in ln p" if 0.0 < corr < 1.0 else "not defined (the correlation is not between 0 and 1)"
        say(f"  {stem}, {names[0].split(' ', 1)[1]} and {names[1].split(' ', 1)[1]} ({gap:.2f} apart in ln p; {int(good.sum())} pairs): "
            f"correlation {corr:+.2f}; if it falls off exponentially, to 1/e at a lag of {lag}; the row widths {a['thickness']} and "
            f"{b['thickness']}")
    say()

    say("5. radio against infrared where they meet: each Cassini radio profile as the fit reduced it (the model's composition, the "
        "fitted wind), averaged over the row's layer, minus the mean of the infrared rows within 3 deg of its latitude, K:")
    radio = {e["name"]: float(e["latitude_planetocentric_deg"]) for e in (control["radio"]["reference"], *control["radio"]["target"])}
    for profile, c in radio.items():
        p, T, _ = kept["last_reduced"][profile]
        say(f"  {profile}, {graphic(c):+.1f} ({c:+.1f}), {p.min() / 100:.2f} to {p.max() / 100:.0f} mbar:")
        for name, g in sorted(groups.items(), key=lambda kv: -kv[1]["pressure"]):
            near = np.abs(g["lat"] - graphic(c)) <= 3.0
            if not near.any():
                say(f"      {name}: no row within 3 deg")
                continue
            value = smoothed(p, T, g["pressure"], g["thickness"])
            if not np.isfinite(value):
                lo, hi = g["pressure"] * np.exp(-0.5 * g["thickness"]), g["pressure"] * np.exp(0.5 * g["thickness"])
                say(f"      {name}: the profile does not span the row's layer ({lo / 100:.2f} to {hi / 100:.0f} mbar); {int(near.sum())} rows near")
                continue
            ir, err = float(np.mean(g["T"][near])), float(np.sqrt(np.sum(g["sigma"][near] ** 2)) / near.sum())
            text = (f"      {name}: radio {value:.2f}, infrared {ir:.2f} +- {err:.2f} ({int(near.sum())} rows, "
                    f"{', '.join(sorted(set(g['date'][near])))}), radio minus infrared {value - ir:+.2f}")
            if name in CONTINUUM:
                x, _ = RETRIEVAL[g["stem"]]
                lapse = float(np.nanmean(g["lapse"][near]))
                text += "; with the correction " + ", ".join(f"rho {rho:g}: {value - (ir - lapse * shift(model, x, rho)):+.2f}" for rho in RHO)
            else:
                text += "; methane emission, no correction"
            say(text)
    say()

    say("Guerlet et al. (2018) Fig. 3, the 2010 map, a check in the same form: the delivered temperature over Sylvestre's row width at "
        "the four contour crossings read at Step 1, minus the contour's value, K:")
    width = groups["sylvestre2015_fig7 10 mbar"]["thickness"]
    for value, pressure, lat in GUERLET:
        d = field.layer(centric(lat), pressure, width)
        say(f"    {value:.0f} K at {pressure / 100:.0f} hPa, {lat:+.1f} ({centric(lat):+.1f}): delivered {d:.1f}, minus the contour {d - value:+.1f}")

    # The figure: absolute first, then delivered minus retrieved.
    names = sorted(groups, key=lambda n: -groups[n]["pressure"])
    fig, axes = plt.subplots(2, len(names), figsize=(4.6 * len(names), 9), sharex=True)
    for column, name in enumerate(names):
        g = groups[name]
        order = np.argsort(g["lat"])
        ax = axes[0, column]
        for date, color in zip(sorted(set(g["date"])), plt.cm.viridis(np.linspace(0, 0.9, len(set(g["date"]))))):
            m = g["date"] == date
            ax.errorbar(g["lat"][m], g["T"][m], yerr=g["sigma"][m], fmt=".", color=color, markersize=4, elinewidth=0.6)
        ax.plot(g["lat"][order], g["delivered"][order], color="C3", linewidth=1.2, label="delivered, over the row's width")
        ax.set_title(name.replace("_", " ") + (NEWLINE + "continuum" if name in CONTINUUM else NEWLINE + "methane emission"), fontsize=9)
        ax.grid(alpha=0.3)
        if column == 0:
            ax.set_ylabel("temperature (K); points: retrieved, colored by date")
            ax.legend(fontsize=7)
        ax = axes[1, column]
        ax.errorbar(g["lat"], g["delivered"] - g["T"], yerr=g["sigma"], fmt=".", color="k", markersize=4, elinewidth=0.6)
        if name in CONTINUUM:
            d = shift(model, RETRIEVAL[g["stem"]][0], 1.0)
            ax.plot(g["lat"], g["delivered"] - (g["T"] - g["lapse"] * d), "x", color="C0", markersize=3, label="with the correction, rho 1")
            ax.legend(fontsize=7)
        ax.axhline(0.0, color="k", linewidth=0.5)
        ax.axvspan(-5, 5, color="0.9")
        ax.grid(alpha=0.3)
        ax.set_xlabel("planetographic latitude (deg)")
        if column == 0:
            ax.set_ylabel("delivered minus retrieved (K)")
    fig.suptitle("SPEC_24 Step 3, section 11h: the infrared's absolute temperatures against the delivered field of cassini_fit_1. "
                 "Above, absolute; below, delivered minus retrieved. Shaded: within 5 deg of the equator.", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG / "step24_3_infrared_absolute.png", dpi=110)
    plt.close(fig)
    (HERE / "infrared_absolute.log").write_bytes((NEWLINE.join(LINES) + NEWLINE).encode("utf-8"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
