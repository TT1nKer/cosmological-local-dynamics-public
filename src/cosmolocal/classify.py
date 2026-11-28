"""Sufficient future-confinement/escape criteria for monotone LCDM tides.

Exact mathematics under model assumptions, evaluated with floating point ODEs.
The guard is a numerical margin, NOT a rigorous interval enclosure.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from .model import LCDM, J_CRIT, extrema, energy, potential, force


@dataclass
class Outcome:
    label: str
    time: float
    x: float
    v: float
    margin: float
    nfev: int
    reason: str


def frozen_bound(x, v, j, alpha):
    roots = extrema(j, alpha)
    return bool(roots and x < roots[1]
                and energy(x, v, j, alpha) < potential(roots[1], j, alpha))


def classify(x0, v0, j, bg=None, t_end=25.0, rtol=1e-10,
             atol=1e-12, max_step=0.1, method="DOP853", guard=1e-10):
    bg = bg or LCDM()
    if not isinstance(bg, LCDM) or bg.alpha(0) <= 0:
        raise ValueError("Classifier currently supports accelerating flat dust+Lambda only")
    if x0 <= 0 or j <= 0 or guard <= 0:
        raise ValueError("Require x0>0, J>0 and a positive numerical guard")
    if j > J_CRIT+guard:
        return Outcome("escape", 0, x0, v0, j-J_CRIT, 0, "no_future_well")
    if j >= J_CRIT-guard:
        return Outcome("unresolved", 0, x0, v0, 0, 0, "near_degenerate_barrier")
    xu_inf = extrema(j, 1)[1]
    barrier_inf = potential(xu_inf, j, 1)
    xu0 = extrema(j, bg.alpha(0))[1]
    gap0 = barrier_inf-energy(x0, v0, j, bg.alpha(0))
    if x0 < xu_inf and gap0 > guard:
        return Outcome("bound", 0, x0, v0, gap0, 0, "future_barrier_energy")
    if x0 > xu0+guard and v0 >= 0:
        return Outcome("escape", 0, x0, v0, x0-xu0, 0, "outward_outer_barrier")

    def rhs(t, y):
        return [y[1], force(y[0], j, bg.alpha(t))]

    def confinement(t, y):
        # Including position keeps the exterior low-energy component excluded.
        return max(energy(y[0], y[1], j, bg.alpha(t))-barrier_inf+guard,
                   y[0]-xu_inf+guard)

    def escape(t, y):
        # Both position and outward velocity required; a shrinking saddle can
        # overtake an inward-moving particle without proving escape.
        xu = extrema(j, bg.alpha(t))[1]
        return min(y[0]-xu-guard, y[1]-guard)

    confinement.direction = -1
    escape.direction = 1
    confinement.terminal = escape.terminal = True
    sol = solve_ivp(rhs, (0, t_end), [x0, v0], method=method, rtol=rtol,
                    atol=atol, max_step=max_step, events=[confinement, escape])
    if not sol.success:
        raise RuntimeError(sol.message)
    t = float(sol.t[-1]); x, v = map(float, sol.y[:, -1])
    if len(sol.t_events[0]):
        return Outcome("bound", t, x, v,
                       float(barrier_inf-energy(x, v, j, bg.alpha(t))),
                       sol.nfev, "future_barrier_energy")
    if len(sol.t_events[1]):
        return Outcome("escape", t, x, v,
                       float(x-extrema(j, bg.alpha(t))[1]),
                       sol.nfev, "outward_outer_barrier")
    return Outcome("unresolved", t, x, v, 0, sol.nfev, "finite_horizon")
