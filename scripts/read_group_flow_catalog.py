"""Rebuild observed group-flow catalogs; pass --fetch for a fresh checkout and --check to compare."""

import argparse
import hashlib
import json
import math
import re
import tarfile
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "tmp/group_sources"
RESULTS = ROOT / "results/group_flow"
PEN = {
    "url": "https://arxiv.org/src/1405.0306v3",
    "file": "penarrubia-2014-v3.tar",
    "sha256": "c55f7a85b34a4246b5602ef8e091467763ef02761808417d0a77a1d93c88388c",
    "member": "ms.tex",
    "member_sha256": "2f4d712d1728810ccd6376307c5386bc3639c775c9857383a89c1a71d64ee768",
}
LOCAL_COLUMNS = ("name", "l_deg", "b_deg", "distance_mpc", "distance_error_mpc",
                 "vhel_kms", "vhel_error_kms", "to_ic342_mpc", "to_m81_mpc", "to_cena_mpc", "ref")
CENTERS = {"ic342": [138.17, 10.58, 3.3], "m81": [142.09, 40.90, 3.6],
           "cena": [309.52, 19.42, 3.8]}


def check_hash(data, expected):
    actual = hashlib.sha256(data).hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch: expected {expected}, received {actual}")


def cached(source, fetch):
    path = CACHE / source["file"]
    if fetch:
        with urlopen(source["url"], timeout=60) as response:
            data = response.read()
        if "sha256" in source:
            check_hash(data, source["sha256"])
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return path


def archive_text(source, fetch):
    path = cached(source, fetch)
    check_hash(path.read_bytes(), source["sha256"])
    with tarfile.open(path) as archive:
        data = archive.extractfile(source["member"]).read()
    check_hash(data, source["member_sha256"])
    return data.decode("utf-8")


def position(l_deg, b_deg, distance=1.0):
    l, b = math.radians(l_deg), math.radians(b_deg)
    return (distance * math.cos(l) * math.cos(b), distance * math.sin(l) * math.cos(b),
            distance * math.sin(b))


def local_catalog(fetch):
    article = archive_text(PEN, fetch)
    before_label = article.split(r"\label{tab:obs}", 1)[0]
    if len(re.findall(r"\\begin\{table\*?\}", before_label)) != 2:
        raise ValueError("Unexpected number for the observational table")
    table = before_label.rsplit(r"\begin{tabular}", 1)[1].split(r"\end{tabular}", 1)[0]
    rows = []
    for line in table.splitlines():
        line = line.partition("%")[0].strip()
        if not re.search(r"\(\d\)\s*\\\\$", line):
            continue
        cells = [s.strip() for s in line[:-2].split("&")]
        values = [cells[0], *(float(x) for x in cells[1:-1]), cells[-1]]
        rows.append(dict(zip(LOCAL_COLUMNS, values, strict=True)))
    if len({row["name"] for row in rows}) != 34 or len(rows) != 34:
        raise ValueError("Expected all 34 distinct, uncommented Table 2 rows")
    errors = {}
    for name, center in CENTERS.items():
        field = f"to_{name}_mpc"
        deviations = {}
        for row in rows:
            xyz = position(row["l_deg"], row["b_deg"], row["distance_mpc"])
            deviations[row["name"]] = row[field] - math.dist(xyz, position(*center))
        worst = max(deviations, key=lambda key: abs(deviations[key]))
        errors[name] = {"name": worst, "table_minus_recomputed_mpc": round(deviations[worst], 5)}
    return {
        "citation": "Peñarrubia, Ma, Walker & McConnachie (2014), MNRAS 443, 2204, Table 2",
        "doi": "https://doi.org/10.1093/mnras/stu879",
        "source": PEN,
        "printed_table": "https://arxiv.org/pdf/1405.0306v3#page=13",
        "coordinates": "Galactic longitude and latitude in degrees, heliocentric distance in Mpc, heliocentric line-of-sight velocity in km/s, and their published symmetric errors.",
        "selection": "Full printed table. Authors describe 0.8–3 Mpc from the Local Group barycenter and >1 Mpc from IC 342, M81 and Cen A. Their Section 6 fit reports a maximum sample of 30. Table 2 itself contains M31 plus 33 dwarf entries.",
        "quality": {
            "Andromeda (M31)": "Galaxy defining the Milky Way–M31 axis and barycenter.",
            "HIZSS 3[A], HIZSS 3[B]": "Identical printed distance, distance error and sky position, different measured velocities. These components share a distance measurement.",
            "WLM": "With equal masses, the rounded coordinates imply a barycentric distance of 0.7943 Mpc. Retained as printed.",
            "external_distances": "Last three numeric columns transcribe the authors' printed separations. They can differ from the distances recalculated from printed heliocentric coordinates.",
        },
        "external_centers_l_deg_b_deg_distance_mpc": CENTERS,
        "largest_absolute_external_separation_discrepancy": errors,
        "table_reference_key": {"(1)": "McConnachie (2012)", "(2)": "Karachentsev et al. (2002)",
                                "(3)": "Kirby et al. (2012)", "(4)": "Giovanelli et al. (2013)",
                                "(5)": "McQuinn et al. (2013)"},
        "rows": rows,
    }


KASH = {
    "url": "https://arxiv.org/src/1709.09420v2",
    "file": "kashibadze-2018-v2.tar",
    "sha256": "49f7304f8612517424b6960b0f38a3db4d125fa1cdeee9a1f258894c2187b3dd",
    "member": "table7.tex",
    "member_sha256": "c2cf9e9f5f276f74272b50e5e5791133e342f45be68354db63180ac4474d63b2",
}
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
LV = {
    "url": VIZIER + "-source=J%2FAJ%2F145%2F101&-out.all&-out.max=unlimited",
    "file": "karachentsev-2013.tsv", "catalog": "J/AJ/145/101",
    "fields": {"catalog": ["Name", "RAJ2000", "DEJ2000"], "table4": ["Name", "HRV", "e_HRV", "r_HRV"],
               "table6": ["Name", "DM", "e_DM", "n_DM", "r_DM"], "refs": ["Ref", "BibCode"]},
    "canonical_sha256": "65633fa057751d0522e62987d77ae034a17141565515b96790c70d81c799fb60",
}
CF3 = {
    "url": VIZIER + "-source=J%2FAJ%2F152%2F50%2Ftable3&PGC=43978,47847&-out=PGC,Name,Dist,r_Dist,DM,e_DM,RAJ2000,DEJ2000",
    "file": "cf3-extra.tsv", "catalog": "J/AJ/152/50",
    "fields": {"table3": ["PGC", "Name", "Dist", "r_Dist", "DM", "e_DM", "RAJ2000", "DEJ2000"]},
    "canonical_sha256": "f89d40ec1800c2f459a9f8f4f99628c40af148a318109b2bedacf8d2fd3d8bfa",
}


def catalog_tables(source, fetch):
    """Hash scientific values only; the live VizieR header contains the request timestamp."""
    text = cached(source, fetch).read_text()
    tables, canonical = {}, {}
    for table, keys in source["fields"].items():
        section = text.split(f"#Name: {source['catalog']}/{table}\n", 1)[1].split("#Table\t", 1)[0]
        lines = [s for s in section.splitlines() if s.strip() and not s.startswith("#")]
        header = lines[0].split("\t")
        rows = []
        for line in lines[3:]:
            fields = [s.strip() for s in line.split("\t")]
            cells = dict(zip(header, fields, strict=True))
            rows.append(tuple(cells[key] for key in keys))
        canonical[table] = sorted(rows)
        grouped = {}
        for row in rows:
            grouped.setdefault(row[0], []).append(dict(zip(keys, row, strict=True)))
        tables[table] = grouped
    payload = json.dumps(canonical, sort_keys=True, separators=(",", ":")).encode()
    check_hash(payload, source["canonical_sha256"])
    return tables


def equatorial(row):
    def degrees(s):
        a, m, sec = [float(c) for c in s.split()]
        return math.copysign(abs(a) + m / 60 + sec / 3600, a)

    return 15 * degrees(row["RAJ2000"]), degrees(row["DEJ2000"])


def galactic(row):
    # Standard J2000 to Galactic direction-cosine matrix (Hipparcos, 1997, vol. 1, sec. 1.5.3).
    matrix = ((-.0548755604, -.8734370902, -.4838350155),
              (.4941094279, -.4448296300, .7469822445),
              (-.8676661490, -.1980763734, .4559837762))
    eq = position(*equatorial(row))
    x, y, z = [sum(a*b for a, b in zip(axis, eq)) for axis in matrix]
    return round(math.degrees(math.atan2(y, x)) % 360, 6), round(math.degrees(math.asin(z)), 6)


def other_catalog(fetch):
    table = archive_text(KASH, fetch)
    records = {}
    for line in table.splitlines():
        if not line.startswith("NGC5128"):
            continue
        _, name, radius, vmi, vma, ti, md, angle = [
            s.strip().replace("$-$", "-") for s in line.strip().removesuffix(r"\\").split("&")
        ]
        records[name] = {"radius_mpc": float(radius), "minor_attractor_kms": int(vmi),
                         "major_attractor_kms": int(vma), "tidal_index": float(ti),
                         "main_disturber": md, "angle_deg": int(angle)}
    if len(records) != 12:
        raise ValueError("Expected all 12 Table 7 tracers in the NGC 5128 group")
    lv = catalog_tables(LV, fetch)
    cf3 = catalog_tables(CF3, fetch)["table3"]
    fallback_pgc = {"ESO270-017": "47847", "ESO443-009": "43978"}
    rows, centers = [], []
    for name in [*records, "NGC5128", "NGC5236"]:
        (sky,), (vel,), (dist,) = [lv[table][name] for table in ("catalog", "table4", "table6")]
        (vref,) = lv["refs"][vel["r_HRV"]]
        (dref,) = lv["refs"][dist["r_DM"]]
        method, distance_ref = dist["n_DM"], dref["BibCode"]
        original = None
        if name in fallback_pgc:
            (better,) = cf3[fallback_pgc[name]]
            if math.dist(position(*equatorial(sky)), position(*equatorial(better))) > math.radians(10/3600):
                raise ValueError(f"{name} and CF3 coordinate differ by more than 10 arcsec")
            original = {k: dist[k] for k in ["DM", "e_DM", "n_DM", "r_DM"]}
            dist = better
            method, distance_ref = better["r_Dist"], "2016AJ....152...50T"
        modulus, sigma_modulus = float(dist["DM"]), float(dist["e_DM"])
        d = 10 ** ((modulus - 25) / 5)
        l, b = galactic(sky)
        xyz = position(l, b, d)
        row = {"name": name, "l_deg": l, "b_deg": b, "distance_mpc": round(d, 6),
               "distance_error_mpc": round(d * math.log(10) / 5 * sigma_modulus, 6),
               "vhel_kms": float(vel["HRV"]), "vhel_error_kms": float(vel["e_HRV"]),
               **{f"to_{k}_mpc": round(math.dist(xyz, position(*p)), 6) for k, p in CENTERS.items()},
               "ref": f"distance {distance_ref}, velocity {vref['BibCode']}",
               "ra_j2000": sky["RAJ2000"], "dec_j2000": sky["DEJ2000"],
               "distance_modulus_mag": modulus, "distance_modulus_error_mag": sigma_modulus,
               "distance_method": method}
        if original:
            row.update({"pgc": int(fallback_pgc[name]), "original_ungc_distance": original})
        if name in records:
            row["published_group_frame"] = records[name]
            rows.append(row)
        else:
            centers.append(row)
    return {
        "group": "Centaurus A / M83 (NGC 5128 / NGC 5236)",
        "citation": "Kashibadze & Karachentsev (2018), A&A 609, A11, Table 7. Single-group subset.",
        "doi": "https://doi.org/10.1051/0004-6361/201731645", "group_membership_source": KASH,
        "heliocentric_sources": [LV, CF3],
        "heliocentric_dois": ["https://doi.org/10.1088/0004-6256/145/4/101",
                              "https://doi.org/10.3847/0004-6256/152/2/50"],
        "selection": "Every tracer whose main galaxy is NGC5128 in Table 7. Authors require good distances and velocities, separation from the main galaxy below 3.5 Mpc, negative tidal index, and viewing angle close to or beyond alignment (rounded to whole degrees in Table 7).",
        "measurement": "Exact-name join to the Updated Nearby Galaxy Catalog (2013) for J2000 positions, heliocentric velocities and errors in Table 4, and individual distance moduli and errors in Table 6. Centers are supplied in a separate list. D = 10^((DM-25)/5) Mpc. Distance errors use the first derivative of D(DM).",
        "quality": {
            "external_distances": "to_*_mpc are geometric separations from the reference centers in Peñarrubia et al. Table 2. The two local centers in this file have independently observed distances.",
            "projection": "The two velocities in published_group_frame are alternative projections of the same radial measurement, using minor and major attractor assumptions. The table quantities use that paper's barycenter and distances.",
            "distance_exceptions": "ESO443-009 lacks an error in UNGC Table 6. ESO270-017 only has an assumed group-membership distance there. Cosmicflows-3 individual-galaxy moduli cover both, respectively HST TRGB (T) and a combination of HST TRGB with optical Tully–Fisher (T,H). Each matched within 10 arcsec.",
            "angular_selection": "All 12 tracers have viewing angles of 12–45 degrees. The outer field is sampled on one side. Shared calibration errors and unknown transverse motions can correlate the data.",
        },
        "centers": centers, "rows": rows,
    }


def save_product(name, product, check):
    text = json.dumps(product, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    path = RESULTS / name
    if check:
        if path.read_text(encoding="utf-8") != text:
            raise ValueError(f"{path} differs from regenerated product")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    print(f"{path.name}: {len(product['rows'])} rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="retrieve the specified public sources")
    parser.add_argument("--check", action="store_true", help="verify existing JSON without changing it")
    parser.add_argument("--sample", choices=["both", "local", "cena"], default="both")
    args = parser.parse_args()
    if args.sample in ("both", "local"):
        save_product("galaxies.json", local_catalog(args.fetch), args.check)
    if args.sample in ("both", "cena"):
        save_product("other_group.json", other_catalog(args.fetch), args.check)


if __name__ == "__main__":
    main()
