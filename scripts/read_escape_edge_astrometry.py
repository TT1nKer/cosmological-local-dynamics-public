"""Match the 32 Local Group flow sightlines to measured systemic proper motions."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile
from urllib.request import urlopen

import numpy as np

from fit_observed_group_flow import observations
from local_group_neighbors import EQ_TO_GAL

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "tmp/escape_edge"
OUTPUT = ROOT / "results/escape_edge/astrometry.json"
SOURCES = {
    "Pace LVDB": ("lvdb", "https://raw.githubusercontent.com/apace7/local_volume_database/f0b735680c06bf25c5d2a92870f3ee545aae29ea/data/dwarf_all.csv",
                  None, "d89e05d4d996f86e3d76cb4987b96c58f2e5d1e35bd365503a1d3920052f1159"),
    "Battaglia 2022": ("2022", "https://arxiv.org/src/2106.08819", "eGDR3_ppm_arxiv.tex",
                       "5adae51294146230529310b35d677d9fe577bb5cd3180eba9dfc5e5c5cea018d"),
    "Bennet 2024": ("2024", "https://arxiv.org/src/2312.09276v1", "gaiahub_LG.tex",
                    "aac37671d84e935c862321df412a7175cf115a8d8bc9366b466e8ab1bce12afc"),
    "Bennet 2025": ("2025", "https://arxiv.org/src/2509.11299v2", "new_kids_arxiv.tex",
                    "651cf67993305e9aecad83d843d5624506f0acc718e510bf3419237c250438b1"),
    "Bennet 2026 erratum": ("errtable.gif", "https://content.cld.iop.org/journals/0004-637X/1009/1/92/revision1/apjae9d60t4_lr.gif",
                            None, "6e8a47e26b4474ecec24c7eee5d15b9e7ec830d2084f9d94125ed7324d85b452"),
}
NUMBER = r"[-+]?(?:\d+\.\d+|\d+)"


def source(key, fetch):
    filename, url, member, digest = SOURCES[key]
    path = CACHE / filename
    if fetch or not path.exists():
        with urlopen(url, timeout=90) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    if member:
        with tarfile.open(fileobj=io.BytesIO(data)) as archive:
            payload = archive.extractfile(member).read()
    else:
        payload = data
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError(f"Source checksum failed for {key}")
    if fetch or not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return payload


def equatorial_basis_galactic(ra_deg, dec_deg):
    """Rows are the sky unit vector, east (RA*) and north (Dec), in Galactic XYZ."""
    a, d = np.radians([ra_deg, dec_deg])
    sa, ca, sd, cd = np.sin(a), np.cos(a), np.sin(d), np.cos(d)
    return np.array([[ca*cd, sa*cd, sd], [-sa, ca, 0], [-ca*sd, -sa*sd, cd]]) @ EQ_TO_GAL.T


def cells(text, name, count):
    for line in text.splitlines():
        fields = [k.strip() for k in line.split("&")]
        if fields[0] == name and len(fields) == count:
            yield fields


def numbers(cell):
    return [float(v) for v in re.findall(NUMBER, cell.replace("$-$", "-"))]


def pm_row(ra_pm, dec_pm, err_ra, err_dec, rho, key):
    cov = rho * err_ra * err_dec
    return dict(pmra_masyr=ra_pm, pmdec_masyr=dec_pm, err_ra_masyr=err_ra, err_dec_masyr=err_dec,
                rho=rho, cov_masyr2=[[err_ra**2, cov], [cov, err_dec**2]], source=key)


def gaia_row(text, name):
    row, = cells(text, name, 9)
    zero, = cells(text, name, 5)
    ra, lo_a, hi_a = numbers(row[1])
    dec, lo_d, hi_d = numbers(row[2])
    stat_a, stat_d = max(-lo_a, hi_a), max(-lo_d, hi_d)
    qa, qd, systematic = map(float, zero[1:4])
    sa, sd = np.hypot(stat_a, systematic), np.hypot(stat_d, systematic)
    stat_rho, = numbers(row[4])
    rho = stat_rho * stat_a * stat_d / (sa * sd)
    data = pm_row(ra-qa, dec-qd, sa, sd, rho, "Battaglia 2022")
    data.update(raw_pm_masyr=[ra, dec], raw_stat_offsets_masyr=[[lo_a, hi_a], [lo_d, hi_d]],
                qso_zero_subtracted_masyr=[qa, qd], additional_error_per_axis_masyr=systematic,
                published_stat_rho=stat_rho, high_probability_members=int(numbers(row[-1])[0]))
    return data


def hst(text, name, key, count, col):
    row, = [line for line in cells(text, name, count) if r"\pm" in line[col] and r"\pm" in line[col+1]]
    ra, sa = numbers(row[col])
    dec, sd = numbers(row[col+1])
    return pm_row(ra, dec, sa, sd, 0., key)


def build(fetch):
    lvdb = list(csv.DictReader(io.StringIO(source("Pace LVDB", fetch).decode())))
    archive = {s: source(s, fetch).decode() for s in ("Battaglia 2022", "Bennet 2024", "Bennet 2025")}
    source("Bennet 2026 erratum", fetch)
    revised = pm_row(-.0412, -.0483, .0166, .0191, 0., "Bennet 2026 erratum")
    gaia_names = {"WLM": "WLM", "NGC 3109": "NGC3109", "Sextans A": "SextansA",
                  "Sextans B": "SextansB", "UGC 4879": "UGC4879"}
    measurements = {name:gaia_row(archive["Battaglia 2022"], tag) for name,tag in gaia_names.items()}
    measurements["Leo A"] = hst(archive["Bennet 2024"], "Leo A", "Bennet 2024", 3, 1)
    measurements["Sagittarius dIrr"] = revised
    for name, tag in (("Aquarius (DDO 210)", "Aquarius"), ("Tucana", "Tucana")):
        measurements[name] = hst(archive["Bennet 2025"], tag, "Bennet 2025", 8, 4)
    all_xyz = np.array([equatorial_basis_galactic(float(v["ra"]), float(v["dec"]))[0] for v in lvdb])
    rows, missing = [], []
    aliases = {"HIZSS 3 A+B":"HIZSS 3A", "ESO 294- G 010":"ESO 294-G010"}
    for obs in observations()[0]:
        name = obs["name"]
        l, b = np.radians([obs["l_deg"], obs["b_deg"]])
        n = np.array([np.cos(l)*np.cos(b), np.sin(l)*np.cos(b), np.sin(b)])
        dot = all_xyz @ n
        best = int(np.argmax(dot))
        separation = float(np.degrees(np.arccos(np.clip(dot[best],-1,1)))*60)
        entry = lvdb[best]
        if entry["name"] != aliases.get(name, name.split(" (")[0]) or separation > 5.:
            raise ValueError(f"Unexpected catalog association: {name} / {entry['name']} at {separation} arcmin")
        if bool(entry["pmra"]) != (name in measurements):
            raise ValueError(f"Unexpected PM coverage for {name}")
        row = {k:obs[k] for k in ("name", "l_deg", "b_deg", "distance_mpc", "distance_error_mpc", "vhel_kms", "vhel_error_kms")}
        row.update(lvdb_name=entry["name"], ra_deg=float(entry["ra"]), dec_deg=float(entry["dec"]),
                   angular_offset_arcmin=separation)
        if name in measurements:
            row.update(measurements[name])
            rows.append(row)
        else:
            missing.append(row)
    return dict(
        epoch_checked="2026-11-20", units="Heliocentric ICRS mu_alpha*cos(dec), mu_delta in mas/yr. Velocity is 4.74047 D[kpc] mu[mas/yr].",
        catalog="Position/name match of all 32 predeclared Local Group field sightlines against the Pace Local Volume Database snapshot. Use its J2000 coordinates, then return to the primary measurement papers. All distances, LOS velocities and their errors are from our original flow sample for consistent comparisons.",
        covariance="HST papers publish marginal errors, so the working bivariate Gaussian uses zero covariance. For Gaia add Table B.3's systematic variance independently to each axis. Keep Table B.2's statistical covariance and use the larger of the two statistical errors for each component in the Gaussian approximation.",
        source_selection="Multi-epoch HST relative to background galaxies for four systems, Gaia EDR3 with local quasar zero-point subtraction for five. UGC 4879 and WLM also have GaiaHub alternative estimates in Bennet (2024); they share Gaia astrometry and are not combined as independent. A blank catalog entry means no systemic PM was found in the checked sources.",
        provenance_notes=["The typeset September 2026 erratum Table 4 is verified against its image hash. The Sag DIG values in the original 2024 article and the pinned LVDB snapshot are superseded.",
                          "For Leo A the peer-reviewed 2024 Table 4 and authors' TeX give errors 0.0097 and 0.0090 mas/yr. The pinned LVDB compilation lists 0.097 and 0.090. This extraction uses the original table."],
        sources={k:dict(url=url, file_in_archive=member, sha256=digest) for k, (_,url,member,digest) in SOURCES.items()},
        journal_urls={"Bennet 2026 erratum":"https://doi.org/10.3847/1538-4357/ae9d60","Bennet 2024":"https://doi.org/10.3847/1538-4357/ad5349",
                      "Bennet 2025":"https://arxiv.org/abs/2509.11299","Battaglia 2022":"https://doi.org/10.1051/0004-6361/202141528"},
        rows=rows,unmeasured=missing)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    content = json.dumps(build(args.fetch), indent=2, ensure_ascii=False, allow_nan=False)+"\n"
    if args.check:
        if content != OUTPUT.read_text():
            raise ValueError("Astrometry extraction differs from the archived output")
    else:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_text(content)
