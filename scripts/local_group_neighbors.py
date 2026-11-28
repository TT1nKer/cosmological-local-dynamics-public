"""Rebuild Local Volume neighbor templates and their sky-coverage comparison."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
import tarfile
import zipfile
from pathlib import Path
from urllib.request import urlopen

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "tmp/group_neighbors"
OUTPUT = ROOT / "results/group_flow/neighbors.json"

SOURCES = {
    "table6": {
        "citation": "Kashibadze & Karachentsev (2018), A&A 609 A11, table 6",
        "doi": "https://doi.org/10.1051/0004-6361/201731645",
        "url": "https://arxiv.org/src/1709.09420v2",
        "file": "paper.tar.gz",
        "member": "table6.tex",
        "member_sha256": "f141e24c0fd9f94c60da5a8c964547b15ef800559fafccaf79d73f172aa61055",
    },
    "suite_masses": {
        "citation": "Karachentsev & Kudrya (2014), AJ 148 50, Basic properties of the nearby galaxy suites",
        "doi": "https://doi.org/10.1088/0004-6256/148/3/50",
        "url": "https://arxiv.org/src/1405.7496v1",
        "file": "masses.tar.gz",
        "member": "Karachentsev.tex",
        "member_sha256": "d58c8cf308881140659e86a6e3f7630b0ce6b0d5f0cf935210ae66b2b62761df",
    },
    "maffei_distance": {
        "citation": "Anand et al. (2019), ApJL 872 L4, section II.2",
        "url": "https://arxiv.org/html/1901.05981v2#S2.SS2",
        "doi": "https://doi.org/10.3847/2041-8213/aafee6",
        "distance_mpc": 5.73,
        "uncertainty_mpc": 0.40,
    },
    "wempe_tracers": {
        "citation": "Wempe et al. (2026), Nature Astronomy 10, 548, Supplementary Code 1",
        "doi": "https://doi.org/10.1038/s41550-025-02770-w",
        "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41550-025-02770-w/MediaObjects/41550_2025_2770_MOESM1_ESM.zip",
        "file": "wempe_supp.zip",
        "member": "galaxy_sample.csv",
        "member_sha256": "562245f134b28955b5ccedc5b1e88b85465d38f173cb9831e3b6df4bad8e5942",
    },
}


def source_text(key, cache):
    record = SOURCES[key]
    path = cache / record["file"]
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        with urlopen(record["url"], timeout=120) as response:
            data = response.read()
        path.write_bytes(data)
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            data = archive.read(record["member"])
    else:
        with tarfile.open(path) as archive:
            data = archive.extractfile(record["member"]).read()
    if hashlib.sha256(data).hexdigest() != record["member_sha256"]:
        raise ValueError(f"Source checksum mismatch for {record['member']}")
    return data.decode("utf-8")


def unit(lon, lat):
    lon, lat = np.radians([lon, lat])
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def lonlat(vec):
    return (math.degrees(math.atan2(vec[1], vec[0])) % 360,
            math.degrees(math.atan2(vec[2], math.hypot(vec[0], vec[1]))))


# de Vaucouleurs definition, Galactic (l,b) for the SG origin and north pole.
SG_X = unit(137.37, 0)
SG_Z = unit(47.37, 6.32)
SG_TO_GAL = np.stack([SG_X, np.cross(SG_Z, SG_X), SG_Z])
# Standard equatorial J2000 to Galactic rotation (column-vector convention).
EQ_TO_GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669],
])


def parse_table6(source):
    rows = {}
    for line in source.splitlines():
        fields = [f.strip() for f in line.replace("$-$", "-").split("&")]
        if len(fields) != 8 or not re.fullmatch(r"[\d.]+", fields[1]) or fields[1] == "...":
            continue
        name = fields[0]
        sgl, sgb = map(float, fields[1:3])
        galactic = unit(sgl, sgb) @ SG_TO_GAL
        l_deg, b_deg = lonlat(galactic)
        ra_deg, dec_deg = lonlat(galactic @ EQ_TO_GAL)
        row = {
            "name": name,
            "sgl_deg": sgl, "sgb_deg": sgb,
            "l_deg": round(l_deg, 7), "b_deg": round(b_deg, 7),
            "ra_deg": round(ra_deg, 7), "dec_deg": round(dec_deg, 7),
            "distance_mpc": float(fields[3].rstrip(":")),
            "distance_source": "table6",
        }
        if fields[6]:
            row.update(mass_msun=round(10.0 ** float(fields[6])), mass_source="table6")
        rows[name] = row
    return rows


def parse_suite_masses(text):
    masses = {}
    for match in re.finditer(r"^(IC342|N5128|N5236)\s*&(.+)$", text, re.MULTILINE):
        fields = match.group().split("&")
        if len(fields) != 7 or not fields[6].lstrip().startswith(r"$\pm$"):
            continue
        mass = float(fields[5])
        err = float(fields[6].replace(r"$\pm$", "").replace("\\", "").strip())
        masses[fields[0].strip()] = {
            "mass_msun": round(1e12 * mass),
            "mass_error_msun": round(1e12 * err),
            "mass_source": "suite_masses",
        }
    if set(masses) != {"IC342", "N5128", "N5236"}:
        raise ValueError("Expected three independently tabulated suite masses")
    return masses


def axis_angle_deg(x, y):
    return math.degrees(math.acos(np.clip(abs(x @ y), 0, 1)))


def coverage_check(source, variants, midpoint):
    """Compare sampled positions with the compression axis of the local gradient."""
    rows = list(csv.DictReader(io.StringIO(source)))
    coordinates = (map(float, r["coords"].split(",")) for r in rows)
    positions = np.array([d * unit(l, b) for l, b, d in coordinates])
    report = {}
    for label, origin in [("milky_way", np.zeros(3)), ("mw_m31_midpoint", midpoint)]:
        offsets = positions - origin
        directions = offsets / np.linalg.norm(offsets, axis=1)[:, None]
        latitudes = np.degrees(np.arcsin(np.abs(directions @ SG_Z)))
        moment_sum = directions.T @ directions
        eigenvalues, axes = np.linalg.eigh(moment_sum / len(rows))
        weak_axis = axes[:, 0]
        if weak_axis @ SG_Z < 0:
            weak_axis = -weak_axis
        measurements = {
            "n": len(rows),
            "within_30deg_of_supergalactic_plane": int(sum(latitudes <= 30)),
            "above_45deg_abs_supergalactic_latitude": int(sum(latitudes > 45)),
            "max_abs_supergalactic_latitude_deg": float(max(latitudes)),
            "direction_second_moment_eigenvalues": eigenvalues.tolist(),
            "least_sampled_axis_galactic_l_b_deg": lonlat(weak_axis),
            "point_mass_tides": {},
        }
        for name, galaxies in variants.items():
            contributions = []
            for galaxy in galaxies:
                offset = galaxy["distance_mpc"] * unit(galaxy["l_deg"], galaxy["b_deg"]) - origin
                distance = np.linalg.norm(offset)
                direction = offset / distance
                gm = 4.30091727003628e-9 * galaxy["mass_msun"]  # Mpc (km/s)^2
                contributions.append(gm / distance**3 * (3 * np.outer(direction, direction) - np.eye(3)))
            tensor = np.sum(contributions, axis=0)
            eigen, axes = np.linalg.eigh(tensor)
            compression = axes[:, 0]
            if compression @ SG_Z < 0:
                compression = -compression
            omit_group = [
                axis_angle_deg(weak_axis, np.linalg.eigh(tensor - part)[1][:, 0])
                for part in contributions
            ]
            omit_tracer = [
                axis_angle_deg(compression, np.linalg.eigh(moment_sum - np.outer(n, n))[1][:, 0])
                for n in directions
            ]
            measurements["point_mass_tides"][name] = {
                "eigenvalues_km2_s2_mpc2": eigen.tolist(),
                "compression_axis_galactic_l_b_deg": lonlat(compression),
                "angle_to_least_sampled_axis_deg": axis_angle_deg(compression, weak_axis),
                "angle_range_omit_one_group_deg": [min(omit_group), max(omit_group)],
                "angle_range_omit_one_tracer_deg": [min(omit_tracer), max(omit_tracer)],
            }
        report[label] = measurements
    return report


def build(cache):
    rows = parse_table6(source_text("table6", cache))
    masses = parse_suite_masses(source_text("suite_masses", cache))
    literature = [r for r in rows.values() if "mass_msun" in r and r["name"] != "M 31"]
    if len(literature) != 14:
        raise ValueError("Expected 14 external group rows")
    updated = []
    for row in literature:
        if row["name"] == "NGC 5128":
            updated.extend([row | masses["N5128"], rows["NGC 5236"] | masses["N5236"]])
        elif row["name"] == "Maffei 2":
            updated.append(row | {
                "distance_mpc": SOURCES["maffei_distance"]["distance_mpc"],
                "distance_error_mpc": SOURCES["maffei_distance"]["uncertainty_mpc"],
                "distance_source": "maffei_distance",
                "mass_msun": row["mass_msun"] - masses["IC342"]["mass_msun"],
                "mass_source": "assumed_remainder",
            })
            updated.append(rows["IC 342"] | masses["IC342"])
        else:
            updated.append(row.copy())
    variants = {"literature": literature, "updated": updated}
    m31 = rows["M 31"]
    midpoint = 0.5 * m31["distance_mpc"] * unit(m31["l_deg"], m31["b_deg"])
    return {
        "sources": SOURCES,
        "coordinate_frame": "Observer at MW. Galactic l,b and equatorial J2000 RA,Dec rotated from rounded supergalactic table positions. Distances in Mpc.",
        "mass_definition": "Group orbital mass inferred from relative motions of satellites, in solar masses. Each mass acts at the catalog central galaxy position.",
        "literature": "One source per external main-galaxy row with an orbital mass in table 6. Skips the MW/M31 system. Secondary galaxies without a separately tabulated mass in that table are included in the group template only via the main row.",
        "updated": "Sensitivity scenario. Split Cen A and M83 using individual suite masses. Split IC 342 and Maffei at their individual distances. The IC 342 mass is the 2014 suite estimate. Assign the remaining old group mass to Maffei ('assumed_remainder') without rescaling it with distance. This assumption is not a measured Maffei mass. Other centers and masses retain table 6 values.",
        "limitations": "A bright-group catalog with incomplete angular and mass coverage. It omits the diffuse density, voids, large-scale tides and evolution of external galaxies. Table 6 omits NGC 2903 and NGC 6946 for distance-quality reasons.",
        "variants": variants,
        "coverage_method": "Use all 31 angular positions and distances supplied by Wempe et al. Direction vectors run from the stated origin to each tracer. The midpoint origin is half the table 6 M31 displacement. The least-sampled axis minimizes the mean squared directional cosine. The compression axis is the most negative eigenvector of the unsmoothed point-mass gradient at that origin. This geometry uses no measured velocities. The 31 objects can overlap with other Local Group tracer lists.",
        "coverage": coverage_check(source_text("wempe_tracers", cache), variants, midpoint),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    catalog = build(args.cache)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(catalog, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
