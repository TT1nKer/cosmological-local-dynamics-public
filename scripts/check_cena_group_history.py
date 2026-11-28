"""Test the velocity scale of the predeclared expansion histories in the Cen A/M83 field."""

import json
from pathlib import Path

import numpy as np

from group_flow_orbits import G, ShellGrid, grid


RESULTS = Path(__file__).resolve().parents[1] / "results/group_flow"


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def directions(rows):
    l, b = np.radians([[r[k] for r in rows] for k in ("l_deg", "b_deg")])
    return np.column_stack((np.cos(l)*np.cos(b), np.sin(l)*np.cos(b), np.sin(b)))


def get_column(rows, key):
    return np.asarray([row[key] for row in rows])


def main():
    sample = json.loads((RESULTS / "other_group.json").read_text())
    local = json.loads((RESULTS / "galaxies.json").read_text())
    masses = json.loads((RESULTS / "neighbors.json").read_text())["variants"]["literature"]
    cen_mass, = [item["mass_msun"] / 1e12 for item in masses if item["name"] == "NGC 5128"]
    rows = sample["rows"]
    pair = sample["centers"]
    assert [r["name"] for r in pair] == ["NGC5128", "NGC5236"]
    assert not {r["name"] for r in rows} & {r["name"] for r in local["rows"]}
    cols = [r["published_group_frame"] for r in rows]
    major = get_column(cols, "major_attractor_kms")
    minor = get_column(cols, "minor_attractor_kms")
    projection_difference = major - minor
    pub_radius = get_column(cols, "radius_mpc")
    angles = get_column(cols, "angle_deg")

    # Geometric midpoint varies with the measured distances to the two central galaxies.
    # We hold both of those distances fixed when calculating optimistic sensitivity.
    n = directions(rows)
    center = (get_column(pair, "distance_mpc")[:, None] * directions(pair)).mean(axis=0)
    radial = get_column(rows, "distance_mpc")[:, None] * n - center
    radius = np.linalg.norm(radial, axis=1)
    u = np.sum(radial * n, axis=1) / radius
    dv_obs = get_column(rows, "vhel_error_kms")
    dD = get_column(rows, "distance_error_mpc")
    reference = grid(0.)
    deltas = [-.03, -.003, .003, .03]
    test_masses = [2.6, 4., cen_mass, 12.]
    responses = []
    for mass in test_masses:
        h = 70.
        scale = (G * 1e12 * mass / h**2)**(1/3)
        v = reference.speed(radius, mass)
        dvr = h * (1 + reference.relative_momentum(radius/scale, 1))
        # y(D) = v(R) (Rhat·n); dR/dD = u and du/dD = (1-u^2)/R.
        dy_dD = dvr * u**2 + v * (1 - u**2) / radius
        sigma = np.hypot(dv_obs, dy_dD * dD)
        # The shape of a first-order mass displacement, at fixed measured position.
        dvlogm = (h * scale / 3 * (reference.relative_momentum(radius/scale)
                   - radius/scale * reference.relative_momentum(radius/scale, 1))) * u
        nuisance = np.column_stack([n, dvlogm])
        for delta in deltas:
            orbit = grid(delta)
            vshift = orbit.speed(pub_radius, mass) - reference.speed(pub_radius, mass)
            shift_los = (orbit.speed(radius, mass) - v) * u
            weighted_shift = shift_los / sigma
            scaled = nuisance / sigma[:, None]
            coeff, _, rank, _ = np.linalg.lstsq(scaled, weighted_shift, rcond=None)
            if rank != 4:
                raise ValueError("Bulk velocity and mass design not full rank")
            remaining = weighted_shift - scaled @ coeff
            responses.append({
                "excess_mass_1e12_msun": mass, "delta": delta,
                "published_radii_radial_shift_rms_kms": rms(vshift),
                "published_radii_radial_shift_minmax_kms": [float(vshift.min()), float(vshift.max())],
                "midpoint_radial_shift_projected_to_sightline_rms_kms": rms(shift_los),
                "midpoint_radial_shift_projected_to_sightline_kms": shift_los.tolist(),
                "midpoint_first_order_total_errors_kms": sigma.tolist(),
                "conditional_fixed_parameters_separation_sigma": float(np.linalg.norm(weighted_shift)),
                "conditional_after_free_bulk_and_local_mass_separation_sigma": float(np.linalg.norm(remaining)),
            })

    # Check interpolation and RK accuracy on the actual radii at the mass extremes.
    resolution = []
    for delta in [0., -.03, .03]:
        refined, standard = ShellGrid(delta, steps=880, labels=7201), grid(delta)
        for m in [min(test_masses), max(test_masses)]:
            points = np.concatenate((pub_radius, radius))
            resolution.append(np.max(np.abs(refined.speed(points, m) - standard.speed(points, m))))
    max_error = float(max(resolution))
    if max_error > .005:
        raise ValueError(f"Orbit speeds not resolved to 0.005 km/s: {max_error}")
    rows_out = [{
        "name": r["name"], "published_radius_mpc": c["radius_mpc"],
        "published_angle_deg": c["angle_deg"], "published_minor_kms": c["minor_attractor_kms"],
        "published_major_kms": c["major_attractor_kms"], "major_minus_minor_kms": int(diff),
        "new_midpoint_radius_mpc": float(rr), "new_midpoint_angle_deg": float(np.degrees(np.arccos(dot))),
        } for r, c, rr, dot, diff in zip(rows, cols, radius, u, projection_difference, strict=True)]
    product = {
        "sample": "Twelve distinct Table 7 field galaxies attached to NGC 5128 in Kashibadze & Karachentsev (2018). None are Local Group test tracers. NGC 5128 and NGC 5236 are centers. Nearby groups share large-scale environment and distance calibrations.",
        "inputs": ["results/group_flow/other_group.json", "results/group_flow/neighbors.json",
                   "results/group_flow/galaxies.json"],
        "method": "First compare the two published velocities per tracer; they reconstruct the same heliocentric data using alternative transverse-motion assumptions. The published projected velocities do not supply independent likelihoods or random errors. Compare the same transient histories at the published radii. For a heliocentric sensitivity check, use the observed distance moduli and the equal-weighted NGC 5128/M83 Cartesian midpoint. Differences in midpoint radii relative to the published values reflect the independent choice of distances and center.",
        "shell_model": "Cold comoving shells at a_ref=0.1 with M_excess(t)=M0 a_ref(t), fixed-age flat reference with H0=70 km/s/Mpc. Four and twelve trillion solar masses bracket the Table 6 orbital mass 10^12.89 solar masses used solely to set a scale. These are assumed point-mass excesses above homogeneous matter, not individually measured force-law parameters.",
        "mass_scale_reference": {"citation": "Faucher, Benisty & Mota (2026), A&A 705, A112",
                                 "doi": "https://doi.org/10.1051/0004-6361/202556283",
                                 "virial_estimate_1e12_msun": [7.3, 2.0],
                                 "local_flow_estimate_1e12_msun": [2.6, 1.4],
                                 "use": "The flow estimate also motivates a 2.6-trillion-solar-mass sensitivity case. The quoted pairs give estimates and uncertainties."},
        "sensitivity": "Expected Gaussian separation between two fixed means with independent measurement errors. Derivative of heliocentric velocity with distance propagates modulus errors at first order. This calculation holds the central distances fixed and omits intrinsic scatter, calibration covariance and environmental gravity. A second number removes the best linear change in systemic space velocity and log mass. It measures possible discrimination under these choices, not a detection from the observed signs of velocities.",
        "n": len(rows),
        "viewing_geometry": {"published_angle_range_deg": [int(angles.min()), int(angles.max())],
                             "published_radius_range_mpc": [float(pub_radius.min()), float(pub_radius.max())],
                             "new_midpoint_radius_range_mpc": [float(radius.min()), float(radius.max())],
                             "new_midpoint_positive_dot_count": int((u > 0).sum())},
        "published_velocity_projection": {"median_absolute_difference_kms": float(np.median(abs(projection_difference))),
                                          "rms_difference_kms": rms(projection_difference),
                                          "signed_difference_minmax_kms": [int(projection_difference.min()), int(projection_difference.max())]},
        "numerical_audit": {"double_temporal_and_label_resolution_max_speed_difference_kms": max_error,
                            "all_speed_points_within_nonextrapolated_branch": True},
        "rows": rows_out, "history_response": responses,
    }
    (RESULTS / "cena_check.json").write_text(json.dumps(product, indent=2, allow_nan=False) + "\n")
    print(json.dumps(product["published_velocity_projection"]))
    for row in responses:
        if row["excess_mass_1e12_msun"] == cen_mass and row["delta"] > 0:
            print({k: v for k, v in row.items() if not isinstance(v, list)})


if __name__ == "__main__":
    main()
