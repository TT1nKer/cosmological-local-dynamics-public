"""Fit actual topocentric ICRS directions, then score later unfit observations."""

import argparse
from datetime import date
import json

import erfa
import numpy as np
from scipy.optimize import least_squares

from atlas_l5_orbit import AU, ARCSEC, C, DATA, DAY, EPOCH, Planets, paper_seed, propagate


SCALE = np.array([1., 1., 1., 100., 100., 100.])


class Astrometry:
    def __init__(self, planets):
        stations = json.loads((DATA / "stations.json").read_text())
        times, dirs, nights, sites, codes = [], [], [], [], []
        for row in (DATA / "positions.mpc").read_text().splitlines():
            if len(row) != 80 or row[14] not in ("C", "B"):
                raise ValueError(f"Unsupported astrometric row {row!r}")
            year, month, day = row[15:19], row[20:22], float(row[23:32])
            night = date(int(year), int(month), int(day))
            times.append(night.toordinal() + 1721424.5 + day % 1)
            nights.append(night.isoformat())
            h, m, s = map(float, row[32:44].split())
            d, am, asec = map(float, row[45:56].split())
            dirs.append([15 * (h + m / 60 + s / 3600), (-1 if row[44] == "-" else 1) * (d + am / 60 + asec / 3600)])
            code = row[77:80]
            lon, rhocos, rhosin = stations[code]
            sites.append([rhocos * np.cos(np.deg2rad(lon)), rhocos * np.sin(np.deg2rad(lon)), rhosin])
            codes.append(code)
        utc = np.array(times)
        tt = utc + 69.184 / DAY
        g = np.deg2rad(357.53 + 0.9856003 * (tt - 2451545))
        tdb = tt + (0.001657 * np.sin(g) + 0.000022 * np.sin(2 * g)) / DAY
        self.t = tdb - EPOCH
        self.nights, self.stations = np.array(nights), np.array(codes)
        site_rotation = erfa.c2t06a(2451545., tt - 2451545., 2451545., utc - 2451545., 0., 0.)
        self.observers = (planets.direct(399, tdb)[0].T
                          + np.einsum("nji,nj->ni", site_rotation, sites) * (6378.14 / AU))
        ra, dec = np.deg2rad(dirs).T
        self.observed = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]).T
        self.east = np.array([-np.sin(ra), np.cos(ra), np.zeros_like(ra)]).T
        self.north = np.cross(self.observed, self.east)
        self.groups = np.array([a + "/" + b for a, b in zip(nights, codes)])

    def residuals(self, planets, state, mask, ng=()):
        times = self.t[mask]
        observer = self.observers[mask]
        before = propagate(planets, state, 0, min(-0.2, times.min() - 0.2), ng=ng, dense=True).sol
        after = propagate(planets, state, 0, max(0.01, times.max()), ng=ng, dense=True).sol
        emit = times.copy()
        for _ in range(4):
            earlier = emit < 0
            pos = np.empty_like(observer)
            if np.any(earlier):
                pos[earlier] = before(emit[earlier])[:3].T
            if np.any(~earlier):
                pos[~earlier] = after(emit[~earlier])[:3].T
            relative = pos - observer
            emit = times - np.linalg.norm(relative, axis=1) / C
        depth = np.einsum("ij,ij->i", relative, self.observed[mask])
        east = np.einsum("ij,ij->i", relative, self.east[mask])
        north = np.einsum("ij,ij->i", relative, self.north[mask])
        return np.column_stack([np.arctan2(east, depth), np.arctan2(north, depth)]) * ARCSEC


def group_means(groups, residuals):
    labels, inv, counts = np.unique(groups, return_inverse=True, return_counts=True)
    means = np.stack([np.bincount(inv, weights=v) / counts for v in residuals.T], axis=1)
    return labels, means


def fit(planets, obs, mask, start, ng=False):
    params = np.r_[np.asarray(start[:6]) * SCALE, start[6:] if ng and len(start) > 6 else ([0., 0.] if ng else [])]
    groups = obs.groups[mask]

    def objective(x):
        diffs = obs.residuals(planets, x[:6] / SCALE, mask, x[6:])
        return group_means(groups, diffs)[1].ravel()

    # With printed elements, an ordinary first correction establishes the basin.
    if np.median(np.abs(objective(params))) > 4:
        params = least_squares(objective, params, jac="2-point", x_scale="jac", max_nfev=14).x
    opt = least_squares(objective, params, jac="3-point", x_scale="jac", loss="soft_l1",
                        f_scale=0.65, ftol=2e-10, xtol=5e-11, max_nfev=50)
    if not opt.success:
        raise RuntimeError(opt.message)
    return np.r_[opt.x[:6] / SCALE, opt.x[6:]]


def score(planets, obs, mask, params):
    residuals = obs.residuals(planets, params[:6], mask, params[6:])
    labels, nightly = group_means(obs.groups[mask], residuals)
    errors = np.linalg.norm(nightly, axis=1)
    return {"observations": int(sum(mask)), "station_nights": len(labels),
            "stations": len(set(obs.stations[mask])), "median_arcsec": float(np.median(errors)),
            "p90_arcsec": float(np.quantile(errors, 0.9)), "rms_arcsec": float(np.sqrt(np.mean(errors ** 2))),
            "median_east_north_arcsec": np.median(nightly, axis=0).tolist(),
            "station_night_offsets_arcsec": {s: xy.tolist() for s, xy in zip(labels, nightly)}}


def save(name, result):
    (DATA / name).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["forecast", "full"])
    args = parser.parse_args()
    planets = Planets(last="2027-01-01")
    obs = Astrometry(planets)
    in_2025 = (obs.nights >= "2025-01-01") & (obs.nights < "2026-01-01")
    in_2026 = obs.nights >= "2026-01-01"
    if args.stage == "forecast":
        result = {}
        seed = paper_seed(planets)
        for label, mask in [("early", obs.nights <= "2024-09-04"), ("through_2025", ~in_2026)]:
            solution = fit(planets, obs, mask, seed)
            seed = solution
            models = [("gravity", solution)]
            if label == "through_2025":
                models.append(("outgassing", fit(planets, obs, mask, solution, ng=True)))
            for model, params in models:
                key = label + "_" + model
                row = {"params": params.tolist(), "train": score(planets, obs, mask, params),
                       "hold_2026": score(planets, obs, in_2026, params)}
                if label == "early":
                    row["hold_2025"] = score(planets, obs, in_2025, params)
                result[key] = row
                print(key, {k: (v["observations"], v["median_arcsec"]) for k, v in row.items() if k != "params"}, flush=True)
        save("forecasts.json", result)
    else:
        forecasts = json.loads((DATA / "forecasts.json").read_text())
        mask = np.ones(len(obs.t), dtype=bool)
        result = {}
        for model in ["gravity", "outgassing"]:
            seed = forecasts["through_2025_" + model]["params"]
            params = fit(planets, obs, mask, seed, ng=model == "outgassing")
            result[model] = {"params": params.tolist(), "fit": score(planets, obs, mask, params)}
            print(model, result[model]["fit"]["median_arcsec"], params.tolist(), flush=True)
        save("full_fit.json", result)


if __name__ == "__main__":
    main()
