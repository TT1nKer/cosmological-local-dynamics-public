"""Select independent ZTF exposures of C/2024 L5 and archive reproducible cutout URLs."""

import argparse
from collections import defaultdict
import csv
import hashlib
import io
import json

import erfa
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from atlas_l5_orbit import AU, CACHE, C, DATA, DAY, EPOCH, Planets, clock, propagate


ZCACHE = CACHE / "ztf"
SEARCH_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
IMAGE_URL = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"
SEASONS = [("2025-04-01", "2025-07-01"), ("2026-01-01", "2026-04-01")]


def unit(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], axis=-1)


class Sky:
    def __init__(self, planets, state):
        self.planets = planets
        self.solution = propagate(planets, state, 0, clock("2026-05-01"), dense=True).sol

    def at(self, jd, site=None, with_trail=False):
        utc = np.atleast_1d(jd)
        tt = utc + 69.184 / DAY
        g = np.deg2rad(357.53 + 0.9856003 * (tt - 2451545))
        tdb = tt + (0.001657 * np.sin(g) + 0.000022 * np.sin(2 * g)) / DAY
        matrix = erfa.c2t06a(2451545., tt - 2451545., 2451545., utc - 2451545., 0., 0.)
        # I41 from MPC ObsCodes, longitude east and geocentric parallax constants.
        if site is None:
            lon = np.deg2rad(243.14022)
            site = np.array([0.836322 * np.cos(lon), 0.836322 * np.sin(lon), 0.546875])
        observer = self.planets.direct(399, tdb)[0].T + np.einsum("nji,j->ni", matrix, site) * 6378.14 / AU
        emit = tdb - EPOCH
        for _ in range(4):
            position = self.solution(emit)[:3].T
            dr = position - observer
            distance = np.linalg.norm(dr, axis=1)
            emit = tdb - EPOCH - distance / C
        ra = np.arctan2(dr[:, 1], dr[:, 0])
        dec = np.arcsin(dr[:, 2] / distance)
        east = np.stack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)], axis=1)
        north = np.cross(dr / distance[:, None], east)
        sun = self.planets.direct(10, EPOCH + emit)
        radial = position - sun[0].T
        pa = np.arctan2(np.sum(radial * east, axis=1), np.sum(radial * north, axis=1))
        result = (np.rad2deg(ra) % 360, np.rad2deg(dec), np.rad2deg(pa), distance)
        if with_trail:
            opposite_velocity = sun[1].T - self.solution(emit)[3:].T
            trail = np.arctan2(np.sum(opposite_velocity * east, axis=1),
                               np.sum(opposite_velocity * north, axis=1))
            return (*result, np.rad2deg(trail))
        return result


def client():
    session = requests.Session()
    retry = Retry(total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


def search(sky, session):
    selected, counts = [], []
    corner_keys = [f"{k}{j}" for j in range(1, 5) for k in ("ra", "dec")]
    cols = ["filefracday", "field", "ccdid", "qid", "filtercode", "obsjd", "exptime",
            "seeing", "maglimit", "infobits", *corner_keys]
    for begin, end in SEASONS:
        nights = defaultdict(list)
        start, stop = clock(begin) + EPOCH, clock(end) + EPOCH
        for first in np.arange(start, stop, 8):
            last = min(first + 8, stop)
            ra, dec, _, _ = sky.at(np.linspace(first, last, 17))
            # Two-degree declination padding exceeds the distance from the centre
            # of a ZTF quadrant to its corners. Check exact corners below.
            query = (f"SELECT {','.join(cols)} FROM ztf.ztf_current_meta_sci "
                     f"WHERE obsjd>={first:.1f} AND obsjd<{last:.1f} AND maglimit>=19 AND seeing<=4 "
                     f"AND fid IN (1,2) AND ra BETWEEN {min(ra)-3:.6f} AND {max(ra)+3:.6f} "
                     f"AND dec BETWEEN {min(dec)-2:.6f} AND {max(dec)+2:.6f} "
                     "AND ipac_pub_date <= '2026-11-29T00:00:00'")
            params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": 30000, "QUERY": query}
            path = ZCACHE / f"footprints_{int(first)}.csv"
            if not path.exists():
                response = session.get(SEARCH_URL, params=params, timeout=90)
                if not response.ok or not response.text.startswith("filefracday,"):
                    raise RuntimeError(f"IRSA TAP {response.status_code}: {response.text[:1000]}")
                path.write_bytes(response.content)
            rows = list(csv.DictReader(io.StringIO(path.read_text())))
            if len(rows) >= 30000:
                raise RuntimeError("Truncated footprint query")
            if not rows:
                continue
            jds = np.array([float(row["obsjd"]) + float(row["exptime"]) / DAY / 2 for row in rows])
            ra, dec, pa, distance = sky.at(jds)
            corners = np.array([[float(row[k]) for k in corner_keys] for row in rows]).reshape(-1, 4, 2)
            c = unit(corners[:, :, 0], corners[:, :, 1])
            inside = np.einsum("ijk,ik->ij", np.cross(c, np.roll(c, -1, axis=1)), unit(ra, dec))
            for i in np.flatnonzero(np.all(inside > 0, axis=1) | np.all(inside < 0, axis=1)):
                row = rows[i]
                frac = row["filefracday"]
                field, ccd = int(row["field"]), int(row["ccdid"])
                name = f"ztf_{frac}_{field:06d}_{row['filtercode']}_c{ccd:02d}_o_q{row['qid']}_sciimg.fits"
                url = f"{IMAGE_URL}/{frac[:4]}/{frac[4:8]}/{frac[8:]}/{name}"
                url += f"?center={ra[i]:.7f},{dec[i]:.7f}&size=155arcsec&gzip=false"
                nights[frac[:8]].append({"id": name, "url": url, "jd_utc_mid": float(jds[i]),
                                         "ra": ra[i], "dec": dec[i], "antisolar_pa_deg": pa[i],
                                         "distance_au": distance[i], "lim_mag": float(row["maglimit"]),
                                         "seeing_arcsec": float(row["seeing"]), "night": frac[:8],
                                         "filter": row["filtercode"], "infobits": int(row["infobits"])})
        keys = sorted(nights)
        if keys:
            for idx in np.rint(np.linspace(0, len(keys) - 1, min(len(keys), 12))).astype(int):
                selected.extend(sorted(nights[keys[idx]], key=lambda a: (-a["lim_mag"], a["jd_utc_mid"]))[:2])
        counts.append({"begin": begin, "end_exclusive": end, "eligible_nights": len(keys),
                       "eligible_images": sum(map(len, nights.values()))})
    return {"seasons": counts, "selected": selected}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["select", "download"])
    stage = p.parse_args().stage
    ZCACHE.mkdir(exist_ok=True, parents=True)
    session = client()
    manifest = DATA / "ztf_selection.json"
    if stage == "select":
        planets = Planets(last="2027-01-01")
        state = json.loads((DATA / "full_fit.json").read_text())["gravity"]["params"]
        result = search(Sky(planets, state), session)
        manifest.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(result["seasons"], "selected", len(result["selected"]), flush=True)
    else:
        hashes = {}
        for row in json.loads(manifest.read_text())["selected"]:
            path = ZCACHE / row["id"]
            if not path.exists():
                response = session.get(row["url"], timeout=80)
                response.raise_for_status()
                if not response.content.startswith(b"SIMPLE"):
                    raise ValueError(f"No FITS image for {row['id']}")
                path.write_bytes(response.content)
            hashes[row["id"]] = hashlib.sha256(path.read_bytes()).hexdigest()
        (DATA / "ztf_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
        print("Downloaded", len(hashes), "independent science cutouts", flush=True)


if __name__ == "__main__":
    main()
