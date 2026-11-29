"""Compare reported outer-tail angles to two projected directions on the sky."""

import argparse
from collections import defaultdict
import csv
import json

from astropy.time import Time
import numpy as np
import requests

from atlas_l5_images import Sky
from atlas_l5_orbit import DATA, Planets
from fit_atlas_l5 import save


def download():
    params = {"format": "json", "des": "C/2024 L5", "from_date": "2024-07-14 00:00",
              "to_date": "2026-04-13 23:59", "page": 1}
    rows = []
    while True:
        response = requests.get("https://cobs.si/api/obs_list.api", params=params, timeout=60)
        response.raise_for_status()
        page = response.json()
        for r in page["objects"]:
            rows.append({"date_utc": r["obs_date"], "observer": r["observer"]["icq_name"],
                         "length": r["tail_length"], "length_unit": r["tail_length_unit"],
                         "pa_deg": r["tail_pa"]})
        if params["page"] >= page["info"]["pages"]:
            break
        params["page"] += 1
    if len(rows) != page["info"]["recordsTotal"]:
        raise ValueError("Incomplete COBS pagination")
    save("cobs_reports.json", {"provider": page["signature"], "query": params, "reports": rows})


def direction(angles):
    c = np.mean(np.exp(1j*np.deg2rad(angles)))
    if abs(c) < 1e-12:
        raise ValueError("Undefined mean direction")
    return float(np.angle(c, deg=True) % 360)


def distance(a, b):
    return abs((a - b + 180) % 360 - 180)


def retained(reports):
    return [r for r in reports if r["pa_deg"] is not None and np.isfinite(float(r["pa_deg"]))
            and r["length"] is not None and float(r["length"]) > 0]


def horizons():
    reports = json.loads((DATA / "cobs_reports.json").read_text())["reports"]
    dates = sorted({r["date_utc"] for r in retained(reports)})
    jds = Time(dates, scale="utc").jd
    params = {"format": "json", "COMMAND": "'DES=1004014;'", "CENTER": "500@399", "EPHEM_TYPE": "OBSERVER",
              "QUANTITIES": "'24,27,28'", "CSV_FORMAT": "YES", "CAL_FORMAT": "JD",
              "TLIST": "'" + ",".join(f"{v:.8f}" for v in jds) + "'"}
    r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=params, timeout=60)
    r.raise_for_status()
    api = r.json()
    if "$$SOE" not in api.get("result", ""):
        raise ValueError(api.get("error", "Missing Horizons observer table"))
    save("jpl_tail_reference.json", {"query": params, "response": api})


def score():
    reports = json.loads((DATA / "cobs_reports.json").read_text())["reports"]
    eligible = retained(reports)
    sky = Sky(Planets(last="2027-01-01"), json.loads((DATA / "full_fit.json").read_text())["gravity"]["params"])
    jd = Time([r["date_utc"] for r in eligible], scale="utc").jd
    _, _, anti, _, trail = sky.at(jd, site=np.zeros(3), with_trail=True)
    grouped = defaultdict(list)
    for r, a, t in zip(eligible, anti, trail):
        grouped[r["date_utc"][:10]].append([float(r["pa_deg"]), a, t])
    nights = {}
    for d, rows in sorted(grouped.items()):
        observed, anti, trail = map(direction, np.array(rows).T)
        nights[d] = {"reports": len(rows), "observed_deg": observed, "antisolar_deg": anti,
                     "trailing_deg": trail, "antisolar_error_deg": distance(observed, anti),
                     "trailing_error_deg": distance(observed, trail)}
    err = np.array([[v["antisolar_error_deg"], v["trailing_error_deg"]] for v in nights.values()])
    count = np.sum(err <= 45, axis=0)
    result = {"all_reports": len(reports), "eligible_reports": len(eligible), "eligible_nights": len(nights),
              "observers": sorted({r["observer"] for r in eligible}), "night_angles": nights,
              "antisolar_within_45": int(count[0]), "trailing_within_45": int(count[1]),
              "median_antisolar_error_deg": float(np.median(err[:, 0])),
              "median_trailing_error_deg": float(np.median(err[:, 1])),
              "antisolar_closer_nights": int(sum(err[:, 0] < err[:, 1])),
              "sunward_projected_half_plane": [d for d, v in nights.items() if v["antisolar_error_deg"] > 90],
              "registered_pass": bool(len(nights) >= 8 and count[0] / len(nights) >= 0.70)}
    reference = json.loads((DATA / "jpl_tail_reference.json").read_text())["response"]["result"]
    lines = reference.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    jpl = np.array([[float(row[i]) for i in (0, 3, 4, 5, 6)] for row in csv.reader(lines)])
    mjd = Time(sorted({r["date_utc"] for r in eligible}), scale="utc").jd
    if not np.allclose(mjd, jpl[:, 0], atol=1e-7, rtol=0):
        raise ValueError("JPL dates differ from reported tail angles")
    _, _, pa, _, pv = sky.at(mjd, site=np.zeros(3), with_trail=True)
    result["jpl_crosscheck_max_deg"] = {"antisolar": float(np.max(distance(jpl[:, 2], pa))),
                                        "trailing": float(np.max(distance(jpl[:, 3], pv)))}
    save("cobs_tail_test.json", result)
    print({k: v for k, v in result.items() if k != "night_angles"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["download", "score", "horizons"])
    {"download": download, "score": score, "horizons": horizons}[parser.parse_args().stage]()
