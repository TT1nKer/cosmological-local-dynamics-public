"""Frame, differential-force, and independent likelihood checks for the galaxy fit."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from fit_observed_group_flow import DEST, Flow, Settings, observations
from group_flow_orbits import G, grid


def test_observer_projection_and_differential_neighbor_force():
    # Put the group center at x=1, neighbor at x=5 and one tracer on each
    # side of the center. The observer at x=0 sees both along positive x.
    m31 = dict(l_deg=0, b_deg=0, distance_mpc=2)
    rows = [dict(l_deg=0, b_deg=0, distance_mpc=d, distance_error_mpc=0,
                 vhel_kms=0, vhel_error_kms=1) for d in (.5, 2.)]
    source = dict(l_deg=0, b_deg=0, distance_mpc=5, mass_msun=1e12)
    model = Flow(rows, m31, {"literature": [source]}, Settings(quadrature=1))
    rhat_dot_n = np.array([-1., 1.])
    np.testing.assert_allclose(model.dot[:, 0], rhat_dot_n)
    orbit = grid(0.)
    force_relative = G * source["mass_msun"] * (1 / np.array([4.5, 3.])**2 - 1 / 4**2)
    np.testing.assert_allclose(model.field[:, 0], force_relative / 70.)
    params = np.array([np.log(2.), .25, -.07, .02, 1., np.log(30.)])
    expected = orbit.speed(np.array([.5, 1.]), 2.) * rhat_dot_n - 25. + orbit.kernel * force_relative / 70.
    np.testing.assert_allclose(model.means(0., params)[:, 0], expected)


def test_catalog_likelihood_against_independent_distance_integral():
    # Use Cartesian dot products and Legendre integration in distance, including
    # Leo P's broad uncertainty and the positive-distance normalization.
    # Cutting at six standard deviations omits under 2e-9 normal probability.
    rows, m31 = observations()
    sources = json.loads((DEST / "neighbors.json").read_text())["variants"]
    model = Flow(rows, m31, sources)
    result = model.fit(0., fixed_neighbor_scale=1.)
    p = np.array(result["params"])
    nodes, weights = np.polynomial.legendre.leggauss(100)
    orbit = grid(0.)
    def unit(loc):
        lon, lat = np.deg2rad([loc["l_deg"], loc["b_deg"]])
        return np.array([np.cos(lon)*np.cos(lat), np.sin(lon)*np.cos(lat), np.sin(lat)])
    center = .5 * m31["distance_mpc"] * unit(m31)
    logs = []
    for row in rows:
        direction = unit(row)
        distance, sd = row["distance_mpc"], row["distance_error_mpc"]
        low, high = max(-6., -distance/sd), 6.
        z = low + (nodes+1) * (high-low)/2
        xyz = (distance + sd*z)[:, None]*direction
        group = xyz - center
        radius = np.linalg.norm(group, axis=1)
        predicted = orbit.speed(radius, np.exp(p[0])) * (group @ direction) / radius
        predicted -= 100 * np.dot(p[1:4], direction)
        for neighbor in sources["literature"]:
            source = neighbor["distance_mpc"] * unit(neighbor)
            d = source - xyz
            accel = d / np.linalg.norm(d, axis=1)[:, None]**3
            accel -= (source - center) / np.linalg.norm(source-center)**3
            predicted += (G * neighbor["mass_msun"] * orbit.kernel / 70.) * (accel @ direction)
        sigma = np.hypot(row["vhel_error_kms"], np.exp(p[-1]))
        error = (row["vhel_kms"] - predicted) / sigma
        integrand = np.exp(-.5 * (z**2 + error**2)) / (2*np.pi * sigma)
        density = np.dot(weights, integrand) * (high-low)/2 / (ndtr(high)-ndtr(low))
        logs.append(np.log(density))
    np.testing.assert_allclose(result["logp"], logs, rtol=0, atol=3e-5)
    np.testing.assert_allclose(result["nll"], -sum(logs), rtol=0, atol=3e-5)
