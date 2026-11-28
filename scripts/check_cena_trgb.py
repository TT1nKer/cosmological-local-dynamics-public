"""Project past-history responses onto the measured Faucher et al. 2026 TRGB sightlines."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile
from urllib.request import urlopen

import numpy as np

from check_cena_group_history import rms
from check_cena_group_history import directions as galactic_directions
from fit_observed_group_flow import observations
from local_group_neighbors import EQ_TO_GAL
from group_flow_orbits import G, ShellGrid, grid

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "tmp/group_neighbors/cena_trgb.tar.gz"
OUTPUT = ROOT / "results/group_flow/cena_trgb.json"
URL = "https://arxiv.org/src/2510.09190v2"
HASH = "9aba344bc7611e12c4eeb71af40ab205c0c6ad3e07797aab43d5c9e7c3e0b148"
MODES = {"minor": .83, "major": .70}
NUM = r"-?\d+(?:\.\d+)?"


def load_table(fetch):
    if fetch or not CACHE.exists():
        with urlopen(URL, timeout=60) as response:
            archive = response.read()
    else:
        archive = CACHE.read_bytes()
    with tarfile.open(fileobj=io.BytesIO(archive)) as t:
        source = t.extractfile("aanda.tex").read()
    if hashlib.sha256(source).hexdigest() != HASH:
        raise ValueError("Unexpected aanda.tex checksum")
    if fetch or not CACHE.exists():
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        CACHE.write_bytes(archive)
    table = source.decode().split(r"\begin{longtable}[h!]", 1)[1].split(r"\end{longtable}", 1)[0]
    data = []
    for line in table.splitlines():
        cols = [v.strip() for v in line.split("&")]
        if len(cols) != 10 or not re.fullmatch(NUM, cols[1]):
            continue
        distance, err_lo, err_hi = map(float, re.findall(NUM, cols[3]))
        vel, vel_err = map(float, re.findall(NUM, cols[4]))
        data.append(dict(name=cols[0], ra_deg=float(cols[1]), dec_deg=float(cols[2]),
                         distance_mpc=distance, err_minus_mpc=abs(err_lo), err_plus_mpc=err_hi,
                         v_lg_kms=vel, err_v_kms=vel_err,
                         minor=r"\checkmark" in cols[5], major=r"\checkmark" in cols[6]))
    if len(data) != 157 or len({r["name"] for r in data}) != 156:
        raise ValueError("Expected 157 rows and 156 distinct names in Appendix A")
    return data


def directions(rows):
    a, b = np.radians([[r[k] for r in rows] for k in ("ra_deg","dec_deg")])
    return np.stack((np.cos(a)*np.cos(b), np.sin(a)*np.cos(b), np.sin(b)), axis=1)


def analyze(rows, center, mass, refined):
    n = directions(rows)
    d = np.array([r["distance_mpc"] for r in rows])
    disp = np.array([(r["err_plus_mpc"]+r["err_minus_mpc"])/2 for r in rows])
    errv = np.array([r["err_v_kms"] for r in rows])
    vel = np.array([r["v_lg_kms"] for r in rows])
    pos = d[:,None]*n-center
    radius = np.linalg.norm(pos, axis=1)
    u = np.sum(pos*n, axis=1)/radius
    base = grid(0.)
    scale = (G*mass*1e12/70**2)**(1/3)
    v = base.speed(radius,mass)
    dvr = 70*(1+base.relative_momentum(radius/scale, 1))
    slope = dvr*u**2+v*(1-u**2)/radius
    measurement_noise = np.hypot(errv, disp*slope)
    # All velocities are in the published LG frame. A free group bulk motion
    # projects as a dipole; only the radial-relative part changes with history.
    bulk, _, rank, _ = np.linalg.lstsq(n, vel-v*u, rcond=None)
    if rank != 3:
        raise ValueError("Sightlines do not constrain the bulk velocity")
    reference_high = refined[0.].speed(radius,mass)
    tests = []
    for delta in (.003,.03):
        gap = (grid(delta).speed(radius,mass)-v)*u
        fine_gap = (refined[delta].speed(radius,mass)-reference_high)*u
        max_diff = float(max(abs(gap-fine_gap)))
        if max_diff > .0005:
            raise ArithmeticError(f"Unresolved history difference {max_diff} km/s")
        tests.append(dict(delta=delta, shift_los_rms_kms=rms(gap), max_abs_shift_kms=max(abs(gap)),
                          shift_los_by_row_kms=gap.tolist(), max_refinement_difference_kms=max_diff,
                          ideal_separation_velocity_errors_only=float(np.linalg.norm(gap/errv)),
                          ideal_separation_velocity_and_distance_errors=float(np.linalg.norm(gap/measurement_noise))))
    return dict(n=len(rows),mass_1e12=mass,radius_range_mpc=[radius.min(),radius.max()],
                median_spectroscopic_error_kms=float(np.median(errv)),
                median_propagated_distance_error_kms=float(np.median(abs(disp*slope))),
                fitted_group_bulk_xyz_equatorial_kms=bulk.tolist(),
                baseline_v_lg_residual_rms_kms=rms(vel-v*u-n@bulk),
                tests=tests, row_names=[r["name"] for r in rows])


def build(fetch=False):
    table = load_table(fetch)
    centers = [next(r for r in table if r["name"]==s) for s in ("NGC5128/CenA","NGC5236/M83")]
    xyz = directions(centers)*np.array([r["distance_mpc"] for r in centers])[:,None]
    selected = [r for r in table if r['minor'] or r['major']]
    common = sum(r['minor'] and r['major'] for r in selected)
    if (len(selected),common) != (51,42):
        raise ValueError("Unexpected Hubble-fit selection flags")
    double = [r for r in selected if r["name"] == "ESO269-037"]
    if len(double) != 2 or abs(double[0]["v_lg_kms"]-double[1]["v_lg_kms"]) > .01:
        raise ValueError("Expected two concordant ESO269-037 measurements")
    # The paper flags both records in both samples. Retain its more precisely
    # measured velocity and distance as a single tracer, avoiding correlated data.
    excluded = max(double, key=lambda r: r["err_v_kms"])
    selected = [r for r in selected if r is not excluded]
    # Search within two arcminutes of published catalog positions. These matches
    # document common tracers; unmatched aliases may exist outside this tolerance.
    shared = {}
    new_dirs = directions(selected) @ EQ_TO_GAL.T
    second = json.loads((OUTPUT.parent / "other_group.json").read_text())["rows"]
    for label, old in (("local_group", observations()[0]), ("cena_2018", second)):
        angular = np.degrees(np.arccos(np.clip(new_dirs @ galactic_directions(old).T, -1, 1)))*60
        matches = []
        for i, j in zip(*np.nonzero(angular < 2.), strict=True):
            matches.append(dict(new_name=selected[i]["name"], previous_name=old[j]["name"],
                                separation_arcmin=float(angular[i,j])))
        shared[label] = matches
    refined = {d:ShellGrid(d, steps=880, labels=7201) for d in (0.,.003,.03)}
    modes = {}
    for mark, fraction in MODES.items():
        center = fraction*xyz[0]+(1-fraction)*xyz[1]
        own = [r for r in selected if r[mark]]
        modes[mark] = dict(cena_fraction=fraction, computed_center_distance_mpc=np.linalg.norm(center),
                           author_flagged=[analyze(own,center,m,refined) for m in (2.6,7.3)],
                           all_unique=[analyze(selected,center,m,refined) for m in (2.6,7.3)])
    return dict(source_url=URL, doi="https://doi.org/10.1051/0004-6361/202556283",
                source_member="aanda.tex", source_member_sha256=HASH,
                sample="Appendix A Hubble-fit flags. The paper selected the tracers using distances and kinematics. "
                       "The two overlapping lists and the earlier 2018 Cen A subsample probe the same environment. "
                       "Several of the outer tracers also appear in the Local Group catalog.",
                n_appendix=len(table), n_distinct_appendix_names=156, flagged_row_counts=dict(minor=47, major=46, both=42, union=51),
                repeated_measurement_omitted=excluded, matches_within_2arcmin=shared, n_unique=len(selected), n_minor=sum(r["minor"] for r in selected),
                n_major=sum(r["major"] for r in selected), n_both=sum(r["minor"] and r["major"] for r in selected), centres=centers,
                method="Use the Section 2.2 best Cen A mass fractions in Cartesian weighted center positions. "
                       "At each final position project radial speeds onto the measured line of sight. "
                       "Change log(a) by the registered sin^4 pulse at fixed physical mass assembly. "
                       "2.6 and 7.3 trillion solar masses are assumed excess point masses scaled to the published "
                       "flow and virial mass estimates. Both central galaxies are resolved only to specify the center. "
                       "For the baseline residual fit one bulk velocity vector by unweighted least squares to actual "
                       "LG-frame measurements. This is a descriptive check conditional on the published selection. "
                       "Expected separations assume known bulk motion and center, independent measurement errors and no "
                       "intrinsic dispersion. The first uses only spectroscopic errors, the second also propagates the "
                       "mean asymmetric distance error through both radius and projection. Shared calibrations, "
                       "center uncertainty and environmental velocities are omitted. No independent group count is implied.",
                rows=selected, geometries=modes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = build(args.fetch)
    content = json.dumps(result, indent=2, allow_nan=False)+"\n"
    if args.check:
        if content != OUTPUT.read_text():
            raise ValueError("Stored result differs")
    else:
        OUTPUT.write_text(content)
    for key, result in result["geometries"].items():
        for run in result["author_flagged"]:
            print(key,run["n"],run["mass_1e12"],run["baseline_v_lg_residual_rms_kms"],
                  [test["shift_los_rms_kms"] for test in run["tests"]])
