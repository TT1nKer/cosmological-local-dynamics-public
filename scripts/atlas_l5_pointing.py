"""Historical pointing radii and pre-registered early-measurement deletion tests."""

import argparse
import json

import numpy as np

from atlas_l5_orbit import DATA, Planets
from check_atlas_l5 import from_elements
from fit_atlas_l5 import Astrometry, fit, group_means, save


def read(name):
    return json.loads((DATA / name).read_text())


def pointing(planets, obs):
    early = read("forecasts.json")["early_gravity"]["params"]
    solutions = {r["id"]: from_elements(planets, r) for r in read("published_orbits.json")["orbits"]}
    solutions["early_robust"] = early
    result = {"radii_arcsec": [5, 10, 30, 60, 120], "years": {}}
    for year in ("2025", "2026"):
        use = np.char.startswith(obs.nights, year)
        rows = {}
        for name, state in solutions.items():
            resid = obs.residuals(planets, state, use)
            labels, means = group_means(obs.groups[use], resid)
            exposure = np.linalg.norm(resid, axis=1)
            nights = np.linalg.norm(means, axis=1)
            rows[name] = {
                "n_exposures": len(exposure), "n_station_nights": len(nights),
                "exposures_inside": [int(sum(exposure <= t)) for t in result["radii_arcsec"]],
                "station_nights_inside": [int(sum(nights <= t)) for t in result["radii_arcsec"]],
                "station_night_error_arcsec": dict(zip(labels, nights.tolist())),
            }
            print(year, name, rows[name]["exposures_inside"], rows[name]["station_nights_inside"], flush=True)
        result["years"][year] = rows
    save("pointing.json", result)


def influence(planets, obs):
    early = obs.nights <= "2024-09-04"
    indices = np.flatnonzero(early)
    reference = read("forecasts.json")["early_gravity"]["params"]
    early_errors = np.linalg.norm(obs.residuals(planets, reference, early), axis=1)
    ranks = np.argsort(-early_errors, kind="stable")
    ordinary = fit(planets, obs, early, reference, robust=False, station_nights=False)
    years = {year: np.char.startswith(obs.nights, year) for year in ("2025", "2026")}

    def refit(drop):
        keep = early.copy()
        keep[indices[drop]] = False
        x = fit(planets, obs, keep, ordinary, robust=False, station_nights=False) if len(drop) else ordinary
        row = {"removed_mpc_lines": sorted((indices[drop]+1).tolist())}
        for year, mask in years.items():
            residuals = obs.residuals(planets, x, mask)
            means = group_means(obs.groups[mask], residuals)[1]
            row[year] = float(np.median(np.linalg.norm(means, axis=1)))
        return row

    ranked_rows = [{"mpc_line": int(indices[i]+1), "station": str(obs.stations[indices[i]]),
                    "date": str(obs.nights[indices[i]]), "early_error_arcsec": float(early_errors[i])}
                   for i in ranks[:20]]
    top = {str(k): refit(ranks[:k]) for k in [0, 1, 2, 3, 5, 10, 20]}
    print("Early-ranked deletion", {k: round(v["2026"], 3) for k, v in top.items()}, flush=True)
    rng = np.random.Generator(np.random.PCG64(20261129))
    random = []
    for i in range(99):
        random.append(refit(rng.choice(len(indices), size=5, replace=False)))
        if (i+1) % 25 == 0:
            print("Random controls", i+1, flush=True)
    wins = sum(x["2026"] > top["5"]["2026"] for x in random)
    save("influence.json", {"ranked_train_rows": ranked_rows, "remove_ranked": top,
                            "random_five": random, "targeted_beats_n_of_99": wins,
                            "random_median_2026_arcsec": float(np.median([x["2026"] for x in random])),
                            "one_sided_empirical_rank": (100-wins)/100,
                            "halves_2026_error": top["5"]["2026"] <= top["0"]["2026"]/2,
                            "beats_at_least_95_controls": wins >= 95})
    print("Targeted five beat", wins, "of 99 controls", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["pointing", "influence"])
    args = parser.parse_args()
    planets = Planets(last="2027-01-01")
    (pointing if args.stage == "pointing" else influence)(planets, Astrometry(planets))
