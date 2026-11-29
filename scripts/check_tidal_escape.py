"""Check sharp tidal escape thresholds with prescribed fields and Cartesian orbits.

Run from the repository root with python3 scripts/check_tidal_escape.py.
All durations, energies and gradient integrals use r0=Omega0=1 for circular
starts. The eccentric Kepler control keeps p=h^2/mu=1.
"""

from dataclasses import dataclass
import json
from math import asin, atan2, asinh, cos, hypot, log, pi, sin, sinh, sqrt, tanh, tau
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ellipe, ellipk


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cosmolocal.model import LCDM, physical_scales

OUT = ROOT / "results" / "kepler_tidal_escape"


@dataclass(frozen=True)
class Isochrone:
    b: float

    @property
    def mu(self):
        s0 = hypot(1, self.b)
        return s0 * (s0 + self.b) ** 2

    def potential(self, r):
        return -self.mu / (hypot(r, self.b) + self.b)

    def gravity_factor(self, r):
        s = hypot(r, self.b)
        return self.mu / (s * (s + self.b) ** 2)


@dataclass(frozen=True)
class Plummer:
    b: float

    @property
    def mu(self):
        return hypot(1, self.b) ** 3

    def potential(self, r):
        return -self.mu / hypot(r, self.b)

    def gravity_factor(self, r):
        return self.mu / hypot(r, self.b) ** 3


KEPLER = Isochrone(0.0)
ISOCHRONE = Isochrone(1 / sqrt(3))
PLUMMER = Plummer(1.0)


def orbital_state(z, host):
    x, y, vx, vy = z
    r = hypot(x, y)
    return {
        "r": float(r),
        "radial_velocity": float((x * vx + y * vy) / r),
        "h": float(x * vy - y * vx),
        "energy": float((vx * vx + vy * vy) / 2 + host.potential(r)),
    }


def integrate(rhs, interval, state, tol):
    sol = solve_ivp(rhs, interval, state, method="DOP853", rtol=tol, atol=tol * 0.02)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def cartesian_rhs(state, host, tide):
    x, y, vx, vy = state
    factor = tide - host.gravity_factor(hypot(x, y))
    return np.array([vx, vy, factor * x, factor * y])


def pulse(state, host, area, width, tol):
    # Integrate in a local clock to resolve the physical pulse even on long orbits.
    def rhs(phase, z):
        dz = width * cartesian_rhs(z, host, 0.0)
        dz[2:] += area * (1 - cos(tau * phase)) * z[:2]
        return dz

    return integrate(rhs, (0, 1), state, tol)


def kepler_primitive(ecc):
    return (asin(ecc) + ecc * sqrt(1 - ecc * ecc)) / 2


def parabolic_time(u):
    return 2 * (u + u ** 3 / 3)


def parabolic_tide(t):
    u = 2 * sinh(asinh(0.75 * t) / 3)
    return 0.5 / (1 + u * u) ** 3


def kepler_arc(host, ecc, u_end, budget, tol):
    u0 = ecc / sqrt(1 - ecc * ecc)
    radius = 1 + u0 * u0
    initial = np.array([radius, 0, u0 / radius, 1 / radius])
    start, end = parabolic_time(u0), parabolic_time(u_end)

    z = integrate(lambda t, z: cartesian_rhs(z, host, parabolic_tide(t)),
                  (start, end), initial, tol)
    arc_area = quad(parabolic_tide, start, end, epsabs=1e-13)[0]
    kick = budget - arc_area
    if kick < 0:
        raise ValueError("The arc alone exceeds the specified budget")
    final = pulse(z, host, kick, 0.02, tol)
    return {"budget": budget, "arc_area": arc_area, "finishing_area": kick,
            "duration": end - start + 0.02, "at_cut": orbital_state(z, host),
            "final": orbital_state(final, host)}


def mass_threshold(host):
    # Reciprocal radius = sin(theta)^2 removes the endpoint singularities.
    def integrand(theta):
        s = sin(theta) ** 2
        r = 1 / s
        enclosed = r ** 3 * host.gravity_factor(r)
        return 4 * s * cos(theta) * sqrt(enclosed - s)

    return quad(integrand, 0, pi / 2, epsabs=2e-12, epsrel=2e-12)[0]


def energy_threshold(host):
    # Independent route: maximize |r dr/dt| at each energy directly in the
    # potential. No circular-energy radius, enclosed mass or derivative enters.
    initial_energy = 0.5 + host.potential(1)

    def work_integrand(angle):
        energy = initial_energy * cos(angle) ** 2

        def minus_work_squared(log_radius):
            r = np.exp(log_radius)
            return 1 - 2 * r * r * (energy - host.potential(r))

        peak = minimize_scalar(minus_work_squared, bounds=(0, log(-host.mu / energy)),
                               method="bounded", options={"xatol": 1e-13})
        if not peak.success or peak.fun >= 0:
            raise RuntimeError("Radial-work maximum not resolved")
        return -initial_energy * sin(2 * angle) / sqrt(-peak.fun)

    return quad(work_integrand, 0, pi / 2, epsabs=2e-10, epsrel=2e-10)[0]


def isochrone_arc(budget, tol):
    host = ISOCHRONE
    b = host.b
    s0 = hypot(1, b)
    # q=sqrt(r_ref-1) is a prescribed clock derived from the reference arc.
    # The applied gradient does not use the position of the simulated particle.
    def clock(q):
        r = 1 + q * q
        s = hypot(r, b)
        rate = host.mu * (2 + q * q) * (1 - b * b / (s0 * s)) / (s0 + s)
        return 2 * r / sqrt(rate), host.mu / (2 * s ** 3)

    def rhs(q, z):
        dt_dq, tide = clock(q)
        return dt_dq * cartesian_rhs(z, host, tide)

    end = sqrt(8)
    state = integrate(rhs, (0, end), [1, 0, 0, 1], tol)
    arc_area = quad(lambda q: np.prod(clock(q)), 0, end, epsabs=1e-13)[0]
    duration = quad(lambda q: clock(q)[0], 0, end)[0] + 0.02
    kick = budget - arc_area
    if kick < 0:
        raise ValueError("The arc alone exceeds the specified budget")
    final = pulse(state, host, kick, 0.02, tol)
    return {"budget": budget, "arc_area": arc_area, "finishing_area": kick,
            "duration": duration, "at_cut": orbital_state(state, host),
            "final": orbital_state(final, host)}


def eccentricity_after(ecc, area):
    inv_a = 1 - ecc * ecc
    return hypot(ecc * ecc, ecc * sqrt(inv_a) + area / inv_a)


def paired_area(ecc, target):
    # Upper bracket makes the first pulse alone reach the target or nearly 1.
    upper_e = min(target, 1 - 1e-10)
    inv_a = 1 - ecc * ecc
    upper = inv_a * (sqrt((upper_e - ecc * ecc) * (upper_e + ecc * ecc))
                     - ecc * sqrt(inv_a))

    def residual(area):
        mid = eccentricity_after(ecc, area)
        return eccentricity_after(mid, area) - target

    return brentq(residual, 0, upper, xtol=2e-16)


def schedule_pairs(pairs, balanced, target=1.001):
    ecc = 0.0
    time = 0.0
    mean_after = 0.0
    plan = []
    signs = (1, -1) if balanced else (-1, -1)
    for j in range(1, pairs + 1):
        end_e = j / pairs if j < pairs else target
        area = paired_area(ecc, end_e)
        for sign in signs:
            inv_a = 1 - ecc * ecc
            r = 1 / inv_a
            if plan:
                mean_target = (pi / 2 if sign == 1 else 3 * pi / 2) - sign * ecc
                time += r ** 1.5 * ((mean_target - mean_after) % tau)
            vr = sign * (ecc * sqrt(inv_a) + area * r)
            ecc = eccentricity_after(ecc, area)
            plan.append({"time": time, "area": sign * area, "e_after_ideal_pulse": ecc})
            if ecc < 1:
                a_new = 1 / (1 - ecc * ecc)
                anomaly = atan2(r * vr / sqrt(a_new), 1 - r / a_new) % tau
                mean_after = anomaly - ecc * sin(anomaly)
    return plan


def replay(plan, width, tol):
    state = np.array([1.0, 0.0, 0.0, 1.0])
    time = 0.0
    max_h_error = 0.0
    for item in plan:
        start = item["time"]
        if start < time:
            raise ValueError("Finite pulses overlap")
        if start > time:
            state = integrate(lambda t, z: cartesian_rhs(z, KEPLER, 0.0),
                              (time, start), state, tol)
        if width:
            state = pulse(state, KEPLER, item["area"], width, tol)
        else:
            state[2:] += item["area"] * state[:2]
        time = start + width
        max_h_error = max(max_h_error, abs(orbital_state(state, KEPLER)["h"] - 1))
    return {"duration": time, "max_h_error": max_h_error, "final": orbital_state(state, KEPLER)}


def coast_after_inward_escape(final, tol):
    # Spherical symmetry permits rotating the recorded state to the x axis.
    r = final["r"]
    z0 = [r, 0, final["radial_velocity"], final["h"] / r]

    def pericentre(t, z):
        return z[0] * z[2] + z[1] * z[3]

    def outer_crossing(t, z):
        return hypot(z[0], z[1]) - 100

    pericentre.direction = outer_crossing.direction = 1
    outer_crossing.terminal = True
    sol = solve_ivp(lambda t, z: cartesian_rhs(z, KEPLER, 0.0), (0, 3000), z0,
                    events=(pericentre, outer_crossing), method="DOP853",
                    rtol=tol, atol=0.02 * tol)
    result = {"solver_success": sol.success}
    for key, times, states in zip(("pericentre", "at_100"), sol.t_events, sol.y_events):
        result[key] = ({"time_after_switch_off": float(times[0]), **orbital_state(states[0], KEPLER)}
                       if len(times) else None)
    return result


def experiments(tol):
    results = {}
    for label, host, ecc, end, budgets in [
        ("circle", KEPLER, 0.0, 2, (0.78, 0.80)),
        ("eccentric", KEPLER, 0.6, 3, (0.22, 0.23)),
        ("same_field_in_isochrone", ISOCHRONE, 0.0, 2, (0.80,)),
    ]:
        results[label] = [kepler_arc(host, ecc, end, b, tol) for b in budgets]
    results["single_pulse"] = orbital_state(pulse([1, 0, 0, 1], KEPLER, 0.8, 0.02, tol), KEPLER)
    results["isochrone_escape"] = isochrone_arc(1.35, tol)
    return results


def cosmic_epoch(redshift, period_gyr=10.0):
    # Fiducial flat matter + Lambda; the same dimensional normalization is used
    # by the earlier project. Compare redshift quadrature to a time primitive.
    if redshift <= 0 or period_gyr <= 0:
        raise ValueError("Use a positive lookback redshift and orbital period")
    model = LCDM(a_initial=1 / (1 + redshift))
    omega_m = model.omega_m
    omega_l = 1 - omega_m
    h_l = 1 / physical_scales(omega_m=omega_m)["T_Gyr"]
    h0 = h_l / sqrt(omega_l)
    z_turn = (2 * omega_l / omega_m) ** (1 / 3) - 1

    def per_redshift(z):
        matter = omega_m * (1 + z) ** 3
        return h0 * abs(omega_l - matter / 2) / ((1 + z) * sqrt(omega_l + matter))

    points = [z_turn] if z_turn < redshift else []
    area = quad(per_redshift, 0, redshift, points=points, epsabs=1e-14)[0]
    etas = [model.eta0, *([asinh(1 / sqrt(2))] if points else []), LCDM().eta0]
    primitives = [2 * h_l / 3 * (eta + 0.5 / tanh(eta)) for eta in etas]
    time_integral = sum(abs(y - x) for x, y in zip(primitives, primitives[1:]))
    lookback = (etas[-1] - etas[0]) * 2 / (3 * h_l)
    orbital_rate = tau / period_gyr
    budget = area / orbital_rate
    ceiling = (brentq(lambda e: kepler_primitive(e) - budget, 0, 1)
               if budget < pi / 4 else None)

    def rhs(tau_orbit, state):
        alpha = model.alpha(tau_orbit * h_l / orbital_rate)
        return cartesian_rhs(state, KEPLER, (h_l / orbital_rate) ** 2 * alpha)

    final = integrate(rhs, (0, lookback * orbital_rate), [1, 0, 0, 1], 2e-12)
    x, y, vx, vy = final
    r = hypot(x, y)
    h = x * vy - y * vx
    return {"redshift": redshift, "lookback_gyr": float(lookback),
            "abs_gradient_per_gyr": float(area), "time_primitive_per_gyr": float(time_integral),
            "all_profile_protected_period_below_gyr": pi * pi / (2 * area),
            "example_period_gyr": period_gyr, "example_budget": budget,
            "kepler_e_ceiling_at_all_times": ceiling,
            "kepler_final_e_cartesian": hypot(h * vy - x / r, -h * vx - y / r)}


def main():
    profiles = {}
    for name, host in [("kepler", KEPLER), ("isochrone", ISOCHRONE), ("plummer", PLUMMER)]:
        profiles[name] = {"mass_integral": mass_threshold(host),
                          "energy_maximization": energy_threshold(host)}
    profiles["isochrone"]["elliptic_integrals"] = float(6 * (ellipk(0.25) - ellipe(0.25)))
    primary_tol, repeat_tol = 2e-12, 2e-11
    predictions = experiments(primary_tol)
    checks = {
        "circle_stays": predictions["circle"][0]["final"]["energy"] < 0,
        "circle_escapes": predictions["circle"][1]["final"]["energy"] > 0,
        "single_pulse_stays": predictions["single_pulse"]["energy"] < 0,
        "eccentric_stays": predictions["eccentric"][0]["final"]["energy"] < 0,
        "eccentric_escapes": predictions["eccentric"][1]["final"]["energy"] > 0,
        "same_field_in_isochrone_stays": predictions["same_field_in_isochrone"][0]["final"]["energy"] < 0,
        "isochrone_escape": predictions["isochrone_escape"]["final"]["energy"] > 0,
        "isochrone_range": 1.30 < profiles["isochrone"]["mass_integral"] < 1.32,
        "plummer_mass_and_energy_agree": abs(profiles["plummer"]["mass_integral"]
                                               - profiles["plummer"]["energy_maximization"]) < 1e-7,
        "plummer_above_kepler": profiles["plummer"]["mass_integral"] > pi / 4,
    }
    pairs_output = {}
    for name, balanced in [("compressive", False), ("balanced", True)]:
        plan = schedule_pairs(32, balanced)
        absolute = sum(abs(row["area"]) for row in plan)
        primary = replay(plan, 0.0001, primary_tol)
        checks[name + "_budget"] = absolute < 0.80
        checks[name + "_finite_width_escape"] = primary["final"]["energy"] > 0
        pairs_output[name] = {
            "plan": plan, "absolute_area": absolute, "signed_area": sum(row["area"] for row in plan),
            "finite_width": primary, "finite_width_repeat": replay(plan, 0.0001, repeat_tol),
            "impulsive": replay(plan, 0.0, primary_tol),
            "postcheck_unforced_coast": coast_after_inward_escape(primary["final"], primary_tol),
        }
    result = {
        "units": "r0=Omega0=1 for circular starts, p=mu=h=1 for eccentric Kepler start",
        "thresholds": profiles, "kepler_e0_0.6": pi / 4 - kepler_primitive(0.6),
        "kepler_e_ceiling_at_0.78": brentq(lambda e: kepler_primitive(e) - 0.78, 0, 1),
        "cartesian": predictions, "cartesian_repeat": experiments(repeat_tol),
        "solver_rtols": [primary_tol, repeat_tol], "pairs": pairs_output,
        "predictions": checks,
        "postproof_LCDM_application": [cosmic_epoch(z) for z in (1, 2)],
    }
    (OUT / "verification.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"thresholds": profiles, "predictions": checks}, indent=2))
    if not all(checks.values()):
        raise SystemExit("One or more registered predictions failed; see verification.json")


if __name__ == "__main__":
    main()
