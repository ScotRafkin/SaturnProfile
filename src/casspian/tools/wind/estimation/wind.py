"""Observation type: a wind at a level. SPEC_23 section 1 items 1 to 6.

**Data.** A plain table of a source's measured winds at their own latitudes with their uncertainty, as the IRIS
temperatures are (SPEC_23 v0.5 section 1 item 1): a CSV with the columns `latitude_planetographic_deg`, `u_ms` and
`u_rms_ms`, every row an observation. Only the model is restricted to the kinds; the fit is a tool outside it, and a
wind a run can use, with its gaps bridged and its poles filled, is a different file. The latitudes are carried to
planetocentric on the fit's own wind grid, as the IRIS reader does. A dataset has one level, known only as a
range of pressure, which is the data's own property and is read from the source's property file
(`[observation_level] range_Pa`); a level that is known is a range of no width. The nominal level is the middle of
the range in `ln p`.
**Operator.** The model's wind at the observation's latitude and nominal level: the reference wind plus the shear
integrated in `ln p` from the state's reference level, read between the wind grid's nodes as the fit's forward runs
read the wind (`Basis.x_integral_forward`). Linear in the state and exact: it needs no forward run. Where the
reference wind is held, the held wind takes its place and the rows bear on the shear alone.
**Error.** The source's own, as the file carries it, independent from value to value. And the uncertain level, by
the rule made for the temperature gradients (`gradient.py`, design note section 4): one level serves every
latitude of a dataset, so the error is rank one, the vector `d` of the operator's change across the range, scaled
for a uniform range, `d d^T / 12`. For a wind `d` is the shear's integral across the range, so it is evaluated at
the current state and remade each pass. No representativeness term: the type is for zonal means.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from casspian.tools.wind.estimation.solver import Blocks


@dataclass(frozen=True)
class WindData:
    name: str                 #: the group label: the data file's stem
    latitude_deg: np.ndarray  #: planetocentric
    u_ms: np.ndarray
    sigma_ms: np.ndarray
    range_Pa: tuple           #: the pressures the level may take, `(low, high)`

    @property
    def nominal_Pa(self):
        return float(np.sqrt(self.range_Pa[0] * self.range_Pa[1]))


def read_wind(data_path, properties_path, lat_c, lat_g) -> WindData:
    """A dataset from its table and its property file. `lat_c`, `lat_g` are the fit's wind grid, planetocentric
    and planetographic, by which the table's latitudes are converted."""
    with open(properties_path, "rb") as handle:
        low, high = sorted(float(v) for v in tomllib.load(handle)["observation_level"]["range_Pa"])
    table = np.genfromtxt(data_path, delimiter=",", names=True)
    latitude = np.interp(table["latitude_planetographic_deg"], lat_g, lat_c)
    return WindData(Path(data_path).stem, latitude, np.asarray(table["u_ms"], dtype="float64"),
                    np.asarray(table["u_rms_ms"], dtype="float64"), (low, high))


class WindsAtLevels:
    def __init__(self, datasets):
        self.datasets = list(datasets)

    def block(self, basis, state, nodes_Pa, held=None) -> Blocks:
        """The term at one linearization, its rows on the whole state. `nodes_Pa` are the forward wind grid's
        pressure nodes. `held`, where the reference wind is not part of the state, gives it at any latitudes."""
        state = np.asarray(state, dtype="float64")
        shear = state[:basis.size]
        ys, hs, rows, groups, Rs = [], [], [], [], []
        for data in self.datasets:
            n = data.u_ms.size
            lat_part = basis.lat_matrix(data.latitude_deg)
            at = lambda pressure: basis.row(lat_part, np.repeat(basis.x_integral_forward(pressure, nodes_Pa), n, axis=0))
            H_shear = at(data.nominal_Pa)
            if basis.n_ref:
                H = np.hstack([H_shear, basis.ref_matrix(data.latitude_deg)])
                h = H @ state
            else:
                H = H_shear
                h = np.asarray(held(data.latitude_deg), dtype="float64") + H_shear @ shear
            R = np.diag(data.sigma_ms ** 2)
            if data.range_Pa[1] > data.range_Pa[0]:
                d = (at(data.range_Pa[1]) - at(data.range_Pa[0])) @ shear
                R = R + np.outer(d, d) / 12.0
            ys.append(data.u_ms)
            hs.append(h)
            rows.append(H)
            groups += [data.name] * n
            Rs.append(R)
        size = sum(r.shape[0] for r in Rs)
        R = np.zeros((size, size))
        start = 0
        for r in Rs:
            R[start:start + r.shape[0], start:start + r.shape[0]] = r
            start += r.shape[0]
        return Blocks(np.concatenate(ys), np.concatenate(hs), np.vstack(rows), R, np.array(groups))
