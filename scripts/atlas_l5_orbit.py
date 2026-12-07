"""ICRS barycentric dynamics for C/2024 L5. Distances are au, clocks TDB days."""

from datetime import date, datetime, timedelta
import os
from pathlib import Path

import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq, minimize_scalar
from scipy.spatial.transform import Rotation


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/atlas_l5"
CACHE = ROOT / "tmp/comet_escape"
AU = 149597870.7
DAY = 86400.0
C = 299792.458 * DAY / AU
EPOCH = 2460504.5
ARCSEC = 180 * 3600 / np.pi
IDS = [10, 1, 2, 399, 301, 4, 5, 6, 7, 8, 9]
GM_FACTOR = DAY ** 2 / AU ** 3
# DE440 system mass parameters, JPL's Astrodynamic Parameters table, km^3/s^2.
GM = GM_FACTOR * np.array([132712440041.279419, 22031.868551, 324858.592, 398600.435507,
                          4902.800118, 42828.375816, 126712764.1, 37940584.8418,
                          5794556.4, 6836527.10058, 975.5])
SAT = IDS.index(6)
MOONS = [699, 601, 602, 603, 604, 605, 606, 607, 608]
# SAT441 moon GMs. Put the small unresolved mass at the planet so the
# resolved and unresolved system have exactly the same monopole.
MOON_GMS = np.array([2.50349, 7.21037, 41.21353, 73.11607, 153.94175,
                     8978.1371, 0.37049, 120.51511]) * GM_FACTOR
SAT_GMS = np.r_[GM[SAT] - MOON_GMS.sum(), MOON_GMS]
POLE_RA, POLE_DEC = np.deg2rad([40.589 - 0.036 * 0.22, 83.537 - 0.004 * 0.22])
POLE = np.array([np.cos(POLE_DEC) * np.cos(POLE_RA), np.cos(POLE_DEC) * np.sin(POLE_RA),
                 np.sin(POLE_DEC)])
ECLIPTIC = Rotation.from_euler("x", 84381.448 / 3600, degrees=True)


def clock(iso):
    return date.fromisoformat(iso).toordinal() + 1721424.5 - EPOCH


def utc_stamp(t):
    # TT-UTC = 69.184 s during the 2022 encounter. TDB-TT is below 2 ms.
    return (datetime(2024, 7, 13) + timedelta(days=t, seconds=-69.184)).isoformat(timespec="seconds")


class Planets:
    def __init__(self, last="2125-01-01", step=2.0):
        self.spk = SPK.open(str(CACHE / "de440s.bsp"))
        # An earlier start must lie a whole number of steps before 2015-01-01, so that the
        # interpolation nodes, and every value after that date, are unchanged.
        first = os.environ.get("COMET_EPHEMERIS_START", "2015-01-01")
        if (clock("2015-01-01") - clock(first)) % step:
            raise ValueError("The ephemeris table must start a whole number of steps before 2015-01-01")
        grid = np.arange(clock(first), clock(last) + step, step)
        states = np.array([self.direct(code, grid + EPOCH) for code in IDS])
        pos, vel = states.transpose(1, 3, 0, 2)
        self.spline = CubicHermiteSpline(grid, pos, vel, extrapolate=False)
        with np.load(DATA / "saturn_system.npz") as table:
            self.sat_dates = table["jd"] - EPOCH
            states = np.stack([table[str(i)] for i in MOONS], axis=1)
            self.satellites = CubicHermiteSpline(self.sat_dates, states[:, :, :3], states[:, :, 3:],
                                                 extrapolate=False)

    def direct(self, code, jd):
        if code in (399, 301):
            state = np.array(self.spk[0, 3].compute_and_differentiate(jd))
            state += self.spk[3, code].compute_and_differentiate(jd)
        else:
            state = np.array(self.spk[0, code].compute_and_differentiate(jd))
        return state / AU


def hyperbolic_state(planets, epoch, peri, ecc, inc, node, arg, mean):
    scale = peri / (ecc - 1)
    anomaly = brentq(lambda u: ecc * np.sinh(u) - u - mean, -3, 3)
    fac = np.sqrt(ecc * ecc - 1)
    r = scale * np.array([ecc - np.cosh(anomaly), fac * np.sinh(anomaly), 0])
    v = (np.sqrt(GM[0] / scale) / (ecc * np.cosh(anomaly) - 1)
         * np.array([-np.sinh(anomaly), fac * np.cosh(anomaly), 0]))
    frame = ECLIPTIC * Rotation.from_euler("ZXZ", [node, inc, arg], degrees=True)
    return np.r_[frame.apply(r), frame.apply(v)] + planets.direct(10, epoch).ravel()


def paper_seed(planets):
    # Heliocentric Table 1, de la Fuente Marcos et al. 2024, rounded as printed.
    return hyperbolic_state(planets, EPOCH, 3.4320, 1.0375, 166.5729, 139.166, 290.52,
                            np.deg2rad(-0.270))


def rhs(t, y, planets, ng=(), saturn=True, resolved=False):
    positions = planets.spline(t)
    dr = positions - y[:3]
    radii2 = np.einsum("ij,ij->i", dr, dr)
    terms = GM / (radii2 * np.sqrt(radii2))
    if not saturn or resolved:
        terms[SAT] = 0
    acc = terms @ dr
    if resolved and saturn:
        rel = planets.satellites(t) + dr[SAT]
        r2 = np.einsum("ij,ij->i", rel, rel)
        acc += (SAT_GMS / (r2 * np.sqrt(r2))) @ rel
        r = -rel[0]
        z = r @ POLE
        j2 = 1.5 * 0.01629085 * SAT_GMS[0] * (60330 / AU) ** 2 / r2[0] ** 2.5
        acc += j2 * ((5 * z * z / r2[0] - 1) * r - 2 * z * POLE)

    r = -dr[0]
    radius = np.sqrt(radii2[0])
    v = y[3:] - planets.spline(t, 1)[0]
    # Solar Schwarzschild correction in heliocentric relative coordinates.
    acc += GM[0] / (C * C * radius ** 3) * ((4 * GM[0] / radius - v @ v) * r + 4 * (r @ v) * v)
    if len(ng):
        radial = r / radius
        transverse = v - radial * (v @ radial)
        acc += 1e-8 / radii2[0] * (ng[0] * radial + ng[1] * transverse / np.linalg.norm(transverse))
    return np.r_[y[3:], acc]


def propagate(planets, state, start, end, *, ng=(), saturn=True, resolved=False,
              tol=2e-12, max_step=35, dense=False):
    sol = solve_ivp(rhs, (start, end), state, args=(planets, ng, saturn, resolved),
                    method="DOP853", rtol=tol, atol=tol * 0.005, max_step=max_step, dense_output=dense)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def far_energy(state):
    # Outside the planets, use the barycentric energy with the total monopole.
    return (state[3:] @ state[3:] / 2 - GM.sum() / np.linalg.norm(state[:3])) * (AU / DAY) ** 2


def heliocentric_elements(planets, t, state):
    sun = planets.direct(10, EPOCH + t)
    r, v = state[:3] - sun[0], state[3:] - sun[1]
    h = np.cross(r, v)
    evec = np.cross(v, h) / GM[0] - r / np.linalg.norm(r)
    ecc = np.linalg.norm(evec)
    incl = np.rad2deg(np.arccos(ECLIPTIC.inv().apply(h)[2] / np.linalg.norm(h)))
    return {"eccentricity": float(ecc), "inclination_deg": float(incl),
            "q_au": float(h @ h / (GM[0] * (1 + ecc)))}


def encounter(planets, state, ng=(), resolved=True, step=0.24, moon_distances=False):
    first, last = planets.sat_dates[[0, -1]]
    late = propagate(planets, state, 0, last, ng=ng).y[:, -1]
    passage = propagate(planets, late, last, first, ng=ng, resolved=resolved, max_step=step, dense=True)

    def distances(t):
        origin = planets.spline(t)[SAT]
        bodies = planets.satellites(t) + origin
        return np.linalg.norm(bodies - passage.sol(t)[:3], axis=1)

    center = clock("2022-01-24")
    closest = minimize_scalar(lambda t: distances(t)[0], bounds=(center - 2, center + 2),
                              method="bounded", options={"xatol": 1e-10})
    planet_v = planets.spline(closest.x, 1)[SAT] + planets.satellites(closest.x, 1)[0]
    relative_speed = np.linalg.norm(passage.sol(closest.x)[3:] - planet_v) * AU / DAY
    pre_date = clock("2020-01-01")
    pre = propagate(planets, passage.y[:, -1], first, pre_date, ng=ng).y[:, -1]
    row = {"utc": utc_stamp(closest.x), "t_tdb_days": float(closest.x),
           "planet_distance_au": float(closest.fun), "planet_distance_km": float(closest.fun * AU),
           "saturn_relative_speed_km_s": float(relative_speed),
           "pre_2020_state": pre.tolist(), "pre_2020_heliocentric": heliocentric_elements(planets, pre_date, pre),
           "pre_2020_barycentric_energy_km2_s2": float(far_energy(pre))}
    if moon_distances:
        grid = np.linspace(first, last, 1457)
        system = planets.satellites(grid) + planets.spline(grid)[:, SAT, None, :]
        grid_distances = np.linalg.norm(system - passage.sol(grid)[:3].T[:, None, :], axis=2)
        row["closest_moon_distances_km"] = {}
        for j, code in enumerate(MOONS[1:], 1):
            k = int(np.argmin(grid_distances[:, j]))
            if not 0 < k < len(grid) - 1:
                raise RuntimeError("Moon minimum on search boundary")
            best = minimize_scalar(lambda t: distances(t)[j], bounds=(grid[k - 1], grid[k + 1]), method="bounded")
            row["closest_moon_distances_km"][str(code)] = float(best.fun * AU)
    return row


def outbound(planets, state, ng=()):
    sol = propagate(planets, state, 0, clock("2124-01-01"), ng=ng, max_step=120, dense=True)
    rows = []
    for radius in (50, 80, 100, 120):
        stop = brentq(lambda t: np.linalg.norm(sol.sol(t)[:3]) - radius, 0, sol.t[-1])
        energy = far_energy(sol.sol(stop))
        rows.append({"r_au": radius, "energy_km2_s2": float(energy),
                     "v_excess_km_s": float(np.sqrt(2 * energy)) if energy > 0 else None})
    return rows


def remove_saturn(planets, fit, flyby, ng=()):
    start, end = clock("2020-01-01"), clock("2035-01-01")
    initial = np.array(flyby["pre_2020_state"])
    without = propagate(planets, initial, start, end, ng=ng, saturn=False)
    first, last = planets.sat_dates[[0, -1]]
    before = propagate(planets, initial, start, first, ng=ng)
    passage = propagate(planets, before.y[:, -1], first, last, ng=ng, resolved=True, max_step=0.24)
    roundtrip = propagate(planets, passage.y[:, -1], last, 0, ng=ng).y[:, -1]
    with_saturn = propagate(planets, roundtrip, 0, end, ng=ng)
    r_no = np.linalg.norm(without.y[:3, -1])
    e_no = far_energy(without.y[:, -1])
    return {"at": "2035-01-01 TDB", "full_barycentric_energy_km2_s2": float(far_energy(with_saturn.y[:, -1])),
            "roundtrip_2024_position_km": float(AU * np.linalg.norm(roundtrip[:3] - fit[:3])),
            "no_saturn_barycentric_energy_km2_s2": float(e_no),
            "no_saturn_energy_removing_its_monopole_too": float(e_no + GM[SAT] / r_no * (AU / DAY) ** 2),
            "no_saturn_r_au": float(r_no)}
