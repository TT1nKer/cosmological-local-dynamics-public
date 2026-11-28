"""Independent direct timing-orbit check at fixed present group-centric distance.

Distances are Mpc, time is H0 times cosmic time, and momentum is a² dq/dt.
This script does not read outputs from a velocity fit or use its integrator.
"""
from functools import lru_cache
from math import asinh, exp, pi, sin, sinh, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/group_flow/orbit_audit.json"
H0 = 70.0
OMEGA_M = 0.3
OMEGA_L = 1 - OMEGA_M
G = 4.30091e-9  # Mpc (km/s)^2 / nominal solar mass
B = 1.5 * sqrt(OMEGA_L)
DELTAS = (-0.03, -0.01, 0.0, 0.01, 0.03)
MASSES = (1e12, 2e12, 4e12)
RADII = (0.9, 1.5, 2.5)


def time_at_scale(a):
    return asinh(sqrt(OMEGA_L / OMEGA_M) * a**1.5) / B


T_INITIAL, T_START, T_END, TODAY = (time_at_scale(a) for a in (0.1, 0.3, 0.9, 1.0))
TIMES = (T_INITIAL, T_START, T_END, TODAY)


def reference_scale(t):
    return (sqrt(OMEGA_M / OMEGA_L) * sinh(B*t))**(2/3)


def log_offset(t, delta):
    if T_START < t < T_END:
        return delta * sin(pi*(t - T_START)/(T_END - T_START))**4
    return 0.0


@lru_cache(maxsize=None)
def linear_kernel(delta, power):
    def integrand(t):
        return reference_scale(t)**(power-1) * exp(-log_offset(t, delta))
    return sum(quad(integrand, ta, tb, epsabs=2e-14, epsrel=2e-14)[0]
               for ta, tb in zip(TIMES[:-1], TIMES[1:]))


def direct_orbit(r, mass, delta, power=1.0, strict=False):
    mu = G * mass / H0**2
    tol = 3e-13 if strict else 2e-11
    step = (TODAY-T_INITIAL)/(70 if strict else 28)

    def rhs(t, y):
        q, momentum = y
        ref = reference_scale(t)
        a = ref * exp(log_offset(t, delta))
        return [momentum/a**2, -mu*ref**power/(a*q**2)]

    def inner_cutoff(t, y):
        return y[0] - 0.5*r
    inner_cutoff.terminal = True
    inner_cutoff.direction = -1

    def propagate(y, backwards=False):
        times = TIMES[::-1] if backwards else TIMES
        for ta, tb in zip(times[:-1], times[1:]):
            sol = solve_ivp(rhs, (ta, tb), y, method="DOP853", rtol=tol, atol=tol*.02,
                            max_step=step, events=None if backwards else inner_cutoff)
            if not sol.success:
                raise ValueError(sol.message)
            y = sol.y[:, -1]
            if not backwards and len(sol.t_events[0]):
                break
        return y

    def mismatch(q_init):
        return propagate([q_init, 0.0])[0]-r

    # Cold launches remain inward in comoving radius. The q-derivative of
    # the force on each positive shell is positive, preserving shell order.
    # A trajectory reaching r/2 has negative mismatch and needs no continuation.
    upper = r + max(1.0, 2.0*mu**(1/3))
    while mismatch(upper) < 0:
        upper = r + 2.0*(upper-r)
    q_init = brentq(mismatch, r, upper, xtol=3e-13, rtol=2e-14)
    q_final, momentum = propagate([q_init, 0.0])
    back_q, back_p = propagate([r, momentum], backwards=True)
    velocity = H0*(r+momentum)
    kernel = linear_kernel(delta, power)
    linear = H0*(r-mu*kernel/r**2)
    assert abs(q_final-r) < 3e-10
    assert max(abs(back_q-q_init), abs(back_p)) < 2e-8
    return dict(mass_Msun=mass, target_r_Mpc=r, delta=delta, growth_power=power,
                q_initial_Mpc=float(q_init), final_q_error_Mpc=float(q_final-r),
                final_momentum_Mpc=float(momentum), v_kms=float(velocity), linear_v_kms=float(linear),
                backward_recovered_q_error_Mpc=float(back_q-q_init),
                backward_recovered_initial_momentum_Mpc=float(back_p))


def main():
    rows = [direct_orbit(r, m, d) for m in MASSES for r in RADII for d in DELTAS]
    by_key = {(v["mass_Msun"],v["target_r_Mpc"],v["delta"]):v for v in rows}
    for row in rows:
        baseline = by_key[row["mass_Msun"],row["target_r_Mpc"],0.]
        row["dv_vs_baseline_kms"] = row["v_kms"]-baseline["v_kms"]
        row["linear_dv_vs_baseline_kms"] = row["linear_v_kms"]-baseline["linear_v_kms"]
    refinement = []
    for m,r,d in [(1e12, 2.5, -.03), (2e12, 1.5, 0.), (4e12, .9, .03)]:
        fine = direct_orbit(r, m, d, strict=True)
        difference = fine["v_kms"]-by_key[m,r,d]["v_kms"]
        assert abs(difference) < 2e-7
        refinement.append(dict(mass_Msun=m,r_Mpc=r,delta=d,difference_kms=difference))
    # The weak-force remainder in v at fixed final radius is O(M²).
    weak = []
    for d in (-.03, 0., .03):
        subset = []
        for m in (1e8, 2e8, 4e8):
            row = direct_orbit(1.5, m, d, strict=True)
            subset.append(dict(mass_Msun=m,delta=d, residual_kms=row["v_kms"]-row["linear_v_kms"]))
        ratios = [b["residual_kms"]/a["residual_kms"] for a,b in zip(subset[:-1],subset[1:])]
        assert all(3.97 < x < 4.03 for x in ratios)
        weak.append(dict(delta=d,rows=subset,ratios_under_doubling=ratios))
    kernels = {str(d):linear_kernel(d,1.0) for d in DELTAS}
    assert abs(kernels["0.0"]-(TODAY-T_INITIAL)) < 2e-14
    result = dict(method="Piecewise DOP853 and brentq monotone forward shooting, conditioned on final position; reverse integration check.",
                  units=dict(G_Mpc_kms2_per_Msun=G,H0_kms_per_Mpc=H0,Omega_m=OMEGA_M),
                  force="Excess mass M0*a_ref(t)^p, common mass as a function of physical time; qdot=P/a_delta^2, Pdot=-G*M0*a_ref^p/(H0²*a_delta*q²).",
                  conditions="Cold comoving initial momentum at reference a=.1. Single point mass at rest in comoving coordinates; no transverse motion or environmental force.",
                  history="ln(a_delta/a_ref) = delta*sin^4(pi*(t-t_start)/(t_end-t_start)) from reference a=.3 to .9. Today's common h=1.",
                  times_H0t=list(TIMES), linear_kernel_p1=kernels, rows=rows,
                  refinement=refinement, weak_mass_limit=weak)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for m in MASSES:
        print(m, [round(by_key[m,r,.03]["dv_vs_baseline_kms"],4) for r in RADII])
    print("max |refinement| km/s", max(abs(r["difference_kms"]) for r in refinement))


if __name__ == "__main__":
    main()
