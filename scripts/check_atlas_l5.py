"""Validate archival orbit circulars, Saturn encounter dynamics and model sensitivity."""

import argparse
from datetime import date, timedelta
import json

import numpy as np

from atlas_l5_orbit import (
    AU, DATA, DAY, EPOCH, GM, Planets, encounter, hyperbolic_state, outbound, paper_seed, propagate, remove_saturn,
)
from fit_atlas_l5 import Astrometry, fit, save, score


def from_elements(planets, elements):
    epoch, tp = elements["epoch"], elements["tp"]
    scale = elements["q"] / (elements["e"] - 1)
    mean = np.sqrt(GM[0] / scale ** 3) * (epoch - tp)
    state = hyperbolic_state(planets, epoch, elements["q"], elements["e"], elements["inc"],
                             elements["node"], elements["arg"], mean)
    return propagate(planets, state, epoch - EPOCH, 0).y[:, -1]


def compact(row):
    return {k: v for k, v in row.items() if k != "station_night_offsets_arcsec"}


def published_tests(planets, obs):
    ref = json.loads((DATA / "published_orbits.json").read_text())
    results = {}
    for item in ref["orbits"]:
        state = from_elements(planets, item)
        row = {"epoch_state": state.tolist(), "flyby": encounter(planets, state)}
        row["own_arc"] = compact(score(planets, obs, obs.nights <= item["last"], state))
        for year in ("2025", "2026"):
            mask = np.char.startswith(obs.nights, year)
            row[year] = compact(score(planets, obs, mask, state))
        results[item["id"]] = row
        print(item["id"], row["2025"]["median_arcsec"], row["2026"]["median_arcsec"],
              row["flyby"]["planet_distance_km"], flush=True)
    return results


def jpl_check(planets):
    data = json.loads((DATA / "jpl_orbit_43.json").read_text())["orbit"]
    elements = {e["name"]: float(e["value"]) for e in data["elements"] if e["value"] is not None}
    labels = data["covariance"]["labels"]
    if labels != ["e", "q", "tp", "node", "peri", "i"] or data["covariance"]["epoch"] != data["epoch"]:
        raise ValueError("Unexpected JPL covariance labels or epoch")
    x = np.array([elements[k] for k in ("e", "q", "tp", "om", "w", "i")])
    L = np.linalg.cholesky(np.array(data["covariance"]["data"], dtype=float))

    def evaluate(vec):
        el = dict(zip(("e", "q", "tp", "node", "arg", "inc"), vec))
        el["epoch"] = float(data["epoch"])
        row = encounter(planets, from_elements(planets, el))
        return np.array([row["planet_distance_km"], row["t_tdb_days"] * DAY,
                         row["pre_2020_heliocentric"]["eccentricity"]])

    centre = evaluate(x)
    differences, curvature = [], []
    for direction in L.T:
        plus, minus = evaluate(x + direction), evaluate(x - direction)
        differences.append((plus - minus) / 2)
        curvature.append((plus + minus) / 2 - centre)
    sigmas = np.linalg.norm(differences, axis=0)
    archive = json.loads((DATA / "jpl_close_approach.json").read_text())
    official = dict(zip(archive["fields"], archive["data"][0]))
    return {"orbit_id": data["orbit_id"], "data_arc_days": data["data_arc"], "n_used": data["n_obs_used"],
            "integrated_nominal_km": centre[0], "jpl_CAD_nominal_km": float(official["dist"]) * AU,
            "jpl_CAD_3sigma_km": [float(official["dist_min"]) * AU, float(official["dist_max"]) * AU],
            "integrated_minus_CAD_seconds": centre[1] - (float(official["jd"]) - EPOCH) * DAY,
            "covariance_1sigma": dict(zip(("distance_km", "time_seconds", "pre_2020_e"), sigmas.tolist())),
            "largest_one_sigma_second_difference_half": np.max(np.abs(curvature), axis=0).tolist()}


def main_dynamics(planets, obs, fits):
    forecasts = json.loads((DATA / "forecasts.json").read_text())
    result = {"archived_forecasts": published_tests(planets, obs), "jpl": jpl_check(planets)}
    for label, values in [("early", forecasts["early_gravity"]), *fits.items()]:
        x = np.array(values["params"])
        flyby = encounter(planets, x[:6], x[6:], moon_distances=label != "early")
        out = outbound(planets, x[:6], x[6:])
        result[label] = {"flyby": flyby, "outbound": out,
                         "counterfactual": remove_saturn(planets, x[:6], flyby, x[6:])}
    x = np.array(fits["gravity"]["params"])
    result["gravity_saturn_as_monopole"] = encounter(planets, x, resolved=False)
    result["gravity_smaller_step"] = encounter(planets, x, step=0.08)
    earlyerr = forecasts["early_gravity"]["hold_2026"]["median_arcsec"]
    lateerr = forecasts["through_2025_gravity"]["hold_2026"]["median_arcsec"]
    g = result["gravity"]
    result["registered_outcomes"] = {
        "2026_median_below_3_arcsec": lateerr < 3,
        "2026_improved_at_least_twofold": earlyerr >= 2 * lateerr,
        "encounter_date": "2022-01-23" <= g["flyby"]["utc"][:10] <= "2022-01-25",
        "encounter_distance": 0.0021 <= g["flyby"]["planet_distance_au"] <= 0.0033,
        "excess_speed": 2.75 <= g["outbound"][-1]["v_excess_km_s"] <= 2.92,
        "energy_sign_switch_gravity_and_activity": all(
            result[m]["counterfactual"]["full_barycentric_energy_km2_s2"] > 0 >
            result[m]["counterfactual"]["no_saturn_barycentric_energy_km2_s2"] for m in fits),
    }
    save("dynamics.json", result)
    print("Registered outcomes", result["registered_outcomes"], flush=True)


def sensitivity(planets, obs, fits):
    gravity = np.array(fits["gravity"]["params"])
    mask = np.ones(len(obs.t), dtype=bool)
    earlier = obs.nights < "2026-01-01"
    training_seed = json.loads((DATA / "forecasts.json").read_text())["through_2025_gravity"]["params"]
    rows = {}
    for label, options in [("outward_radial_constraint", {"ng": True, "outward": True}),
                           ("antisolar_photocentre", {"photocentre": True})]:
        phot = options.get("photocentre", False)
        training = fit(planets, obs, earlier, training_seed, **options)
        test_score = compact(score(planets, obs, ~earlier, training, photocentre=phot))
        x = fit(planets, obs, mask, training, **options)
        ng = x[6:] if not phot else ()
        flyby = encounter(planets, x[:6], ng)
        rows[label] = {"full_params": x.tolist(), "through_2025_params": training.tolist(),
                       "held_2026": test_score, "all_data_score": compact(score(planets, obs, mask, x, photocentre=phot)),
                       "flyby": flyby, "outbound": outbound(planets, x[:6], ng),
                       "counterfactual": remove_saturn(planets, x[:6], flyby, ng)}
        print(label, test_score["median_arcsec"], x[6:].tolist(), flyby["planet_distance_km"], flush=True)
    # Omissions fixed by cadence, never by their residual or recovered flyby.
    keys = np.unique(obs.groups)
    codes, n_nights = np.unique([k.split("/")[1] for k in keys], return_counts=True)
    top = sorted(zip(n_nights.tolist(), codes.tolist()), key=lambda p: (-p[0], p[1]))[:6]
    groups = [(f"omit_station_{c}", obs.stations != c) for _, c in top]
    for start, end in [("2024-06", "2024-10"), ("2025-01", "2025-05"),
                       ("2025-05", "2025-09"), ("2026-01", "2026-05")]:
        groups.append(("omit_" + start + "_to_" + end, (obs.nights < start) | (obs.nights >= end)))
    rows["gravity_omissions"] = {}
    for name, keep in groups:
        x = fit(planets, obs, keep, gravity)
        flyby = encounter(planets, x)
        rows["gravity_omissions"][name] = {"positions_kept": int(keep.sum()),
                                           "station_nights_kept": int(len(set(obs.groups[keep]))),
                                           "distance_km": flyby["planet_distance_km"],
                                           "utc": flyby["utc"],
                                           "incoming_e": flyby["pre_2020_heliocentric"]["eccentricity"]}
        print(name, flyby["planet_distance_km"], flush=True)
    save("sensitivity.json", rows)


def weights(planets, obs):
    cutoffs = [34, 50, 65, 82]
    grid = {}
    years = [np.char.startswith(obs.nights, str(year)) for year in (2025, 2026)]
    passed = []
    for days in cutoffs:
        end = (date(2024, 6, 14) + timedelta(days=days)).isoformat()
        use = obs.nights <= end
        rows = {}
        for grouped in [False, True]:
            for robust in [False, True]:
                label = ("night" if grouped else "exposure") + ("_robust" if robust else "_ordinary")
                x = fit(planets, obs, use, paper_seed(planets), robust=robust, station_nights=grouped)
                rows[label] = {name: compact(score(planets, obs, sample, x))
                               for name, sample in zip(("train", "2025", "2026"), [use, *years])}
        passed.append(all(rows["night_robust"][y]["median_arcsec"] < rows["exposure_ordinary"][y]["median_arcsec"]
                          for y in ("2025", "2026")))
        grid[end] = rows
        print(end, {k: round(row["2026"]["median_arcsec"], 2) for k, row in rows.items()}, flush=True)
    last = obs.nights <= "2024-09-04"
    labels = np.unique(obs.groups[last])
    codes, n_nights = np.unique([s.split("/")[1] for s in labels], return_counts=True)
    top = sorted(zip(n_nights.tolist(), codes.tolist()), key=lambda p: (-p[0], p[1]))[:6]
    omissions = {}
    for n, code in top:
        use = last & (obs.stations != code)
        x = fit(planets, obs, use, paper_seed(planets))
        omissions[code] = {"removed_nights": n, "removed_positions": int((last & ~use).sum()),
                           "2025": compact(score(planets, obs, years[0], x)),
                           "2026": compact(score(planets, obs, years[1], x))}
    save("weighting.json", {"cutoff_grid": grid, "omissions_82_days": omissions,
                            "both_years_improve_by_cutoff": passed, "three_of_four": sum(passed) >= 3})


def geometry(planets, obs):
    earlier = obs.nights < "2026-01-01"
    all_rows = np.ones(len(earlier), dtype=bool)
    initial = json.loads((DATA / "forecasts.json").read_text())["through_2025_gravity"]["params"]
    radial = json.loads((DATA / "sensitivity.json").read_text())["antisolar_photocentre"]
    rows = {}
    for name, is_mixed in [("negative_velocity", False), ("two_directions", True)]:
        kwargs = {"photocentre": is_mixed, "trail": True}
        trained = fit(planets, obs, earlier, initial, **kwargs)
        result = compact(score(planets, obs, ~earlier, trained, **kwargs))
        params = fit(planets, obs, all_rows, trained, **kwargs)
        flyby = encounter(planets, params[:6])
        rows[name] = {"through_2025_params": trained.tolist(), "held_2026": result, "full_params": params.tolist(),
                      "full_residual": compact(score(planets, obs, all_rows, params, **kwargs)), "flyby": flyby,
                      "outbound": outbound(planets, params[:6]), "counterfactual": remove_saturn(planets, params[:6], flyby)}
        print(name, trained[6:].tolist(), result["median_arcsec"], params[6:].tolist(), flyby["planet_distance_km"],
              flush=True)
    rows["registered_pass"] = rows["negative_velocity"]["held_2026"]["median_arcsec"] <= radial["held_2026"]["median_arcsec"]-0.05
    save("geometry.json", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["dynamics", "sensitivity", "weights", "geometry"])
    stage = parser.parse_args().stage
    planets = Planets()
    obs = Astrometry(planets)
    if stage == "weights":
        weights(planets, obs)
    elif stage == "geometry":
        geometry(planets, obs)
    else:
        fitted = json.loads((DATA / "full_fit.json").read_text())
        (main_dynamics if stage == "dynamics" else sensitivity)(planets, obs, fitted)
