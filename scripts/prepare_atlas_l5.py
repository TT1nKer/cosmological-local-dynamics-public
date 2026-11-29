"""Archive public MPC measurements and small Horizons vectors for C/2024 L5."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import requests


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/atlas_l5"
CACHE = ROOT / "tmp/comet_escape"
KERNEL_URL = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp"
KERNEL_SHA = "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
MPC = "https://data.minorplanetcenter.net/api/get-obs"
STATIONS = "https://minorplanetcenter.net/iau/lists/ObsCodes.html"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
MOONS = [699, 601, 602, 603, 604, 605, 606, 607, 608]


def download(url, path, **kwargs):
    response = requests.get(url, timeout=90, **kwargs)
    response.raise_for_status()
    path.write_bytes(response.content)


def archive_astrometry():
    for path, url, params in [
        (CACHE / "atlas_obs.json", MPC, {"json": {"desigs": ["C/2024 L5"], "output_format": ["OBS80"]}}),
        (CACHE / "ObsCodes.html", STATIONS, {}),
    ]:
        if not path.exists():
            download(url, path, **params)
    rows = json.loads((CACHE / "atlas_obs.json").read_text())[0]["OBS80"]
    if isinstance(rows, str):
        rows = rows.splitlines()
    # Freeze the reported data release date, so future new measurements stay out.
    rows = [row for row in rows if row[15:25] <= "2026 04 13"]
    (OUT / "positions.mpc").write_text("\n".join(rows) + "\n")
    codes = {r[77:80] for r in rows}
    stations = {}
    for line in (CACHE / "ObsCodes.html").read_text().splitlines():
        code = line[:3]
        if code in codes:
            stations[code] = [float(line[4:13]), float(line[13:21]), float(line[21:30])]
    if set(stations) != codes:
        raise ValueError(f"Missing observatory coordinates for {codes - set(stations)}")
    (OUT / "stations.json").write_text(json.dumps(stations, indent=2, sort_keys=True) + "\n")


def archive_saturn():
    arrays = {}
    for body in MOONS:
        path = CACHE / f"saturn_{body}.json"
        params = {"format": "json", "COMMAND": str(body), "CENTER": "500@6",
                  "EPHEM_TYPE": "VECTORS", "REF_PLANE": "FRAME", "VEC_TABLE": "2",
                  "OUT_UNITS": "AU-D", "CSV_FORMAT": "YES", "VEC_CORR": "NONE",
                  "START_TIME": "'2022-01-10'", "STOP_TIME": "'2022-02-07'", "STEP_SIZE": "'2 h'"}
        if not path.exists():
            download(HORIZONS, path, params=params)
        result = json.loads(path.read_text())["result"]
        if "$$SOE" not in result:
            raise ValueError(result[-2000:])
        lines = result.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
        values = [[float(x) for i, x in enumerate(line.split(",")[:8]) if i != 1] for line in lines]
        values = np.array(values)
        if arrays and not np.array_equal(arrays["jd"], values[:, 0]):
            raise ValueError("Inconsistent satellite ephemeris dates")
        arrays["jd"] = values[:, 0]
        arrays[str(body)] = values[:, 1:]
    np.savez_compressed(OUT / "saturn_system.npz", **arrays)


def archive_jpl_reference():
    orbit = requests.get("https://ssd-api.jpl.nasa.gov/sbdb.api", params={
        "sstr": "C/2024 L5", "cov": "mat", "full-prec": "true"}, timeout=60)
    orbit.raise_for_status()
    if str(orbit.json()["orbit"]["orbit_id"]) != "43":
        raise ValueError("The live JPL solution has changed. Use the archived orbit 43 for the historical comparison.")
    cad = requests.get("https://ssd-api.jpl.nasa.gov/cad.api", params={
        "spk": "1004014", "body": "Satrn", "date-min": "2022-01-01",
        "date-max": "2022-02-10", "dist-max": "0.05"}, timeout=60)
    cad.raise_for_status()
    table = cad.json()
    if str(table["data"][0][table["fields"].index("orbit_id")]) != "43":
        raise ValueError("The live CAD result has a different orbit ID.")
    (OUT / "jpl_orbit_43.json").write_bytes(orbit.content)
    (OUT / "jpl_close_approach.json").write_bytes(cad.content)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="+", choices=["kernel", "observations", "saturn", "jpl"])
    args = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    if "kernel" in args.inputs:
        path = CACHE / "de440s.bsp"
        if not path.exists():
            download(KERNEL_URL, path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != KERNEL_SHA:
            raise ValueError("DE440s differs from the archived input")
    if "observations" in args.inputs:
        archive_astrometry()
    if "saturn" in args.inputs:
        archive_saturn()
    if "jpl" in args.inputs:
        archive_jpl_reference()


if __name__ == "__main__":
    main()
