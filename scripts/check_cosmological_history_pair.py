"""Probe the original opposite-velocity pair with endpoint-matched expansion histories."""
from pathlib import Path
import json

import numpy as np
from scipy.integrate import solve_ivp

from cosmolocal.classify import classify
from cosmolocal.model import LCDM, force, physical_scales
from cosmolocal.relativity import integrate_gr, lapse, normalization

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "results/cosmological_history_pair"
X0, J, END = .49, .46, 12.
REFERENCE = LCDM()
DELTAS = (-.003, -.001, -.0003, 0., .0003, .001, .003)


class History:
    def __init__(self, delta):
        self.delta = delta

    def h(self, t):
        wave = np.pi * (np.sin(2*np.pi*t) - .5*np.sin(4*np.pi*t))
        return REFERENCE.h(t) + self.delta * np.where((t > 0) & (t < 1), wave, 0.)

    def h_prime(self, t):
        wave = 2*np.pi**2 * (np.cos(2*np.pi*t) - np.cos(4*np.pi*t))
        return REFERENCE.h_prime(t) + self.delta * np.where((t > 0) & (t < 1), wave, 0.)

    def alpha(self, t):
        return self.h_prime(t) + self.h(t)**2


def weak(history, u0, tol, step):
    def rhs(t, y):
        return [y[1], force(y[0], J, history.alpha(t))]
    sol = solve_ivp(rhs, (0., 1.), [X0,u0], method="DOP853", rtol=tol, atol=tol/100, max_step=step)
    if not sol.success:
        raise RuntimeError(sol.message)
    at_join = sol.y[:, -1]
    # Set the new launch scale factor to its value one unit later: the
    # classifier's t=0 now means the common join, with no jump in cosmic age.
    future = LCDM(a_initial=REFERENCE.scale_factor(1.))
    np.testing.assert_allclose(future.alpha(0), REFERENCE.alpha(1), atol=1e-14)
    outcome = classify(*at_join, J, bg=future, t_end=END-1, rtol=tol, atol=tol/100, max_step=step)
    return dict(label=outcome.label, witness=outcome.reason, witness_tau=1+outcome.time,
                x_at_join=at_join[0], v_at_join=at_join[1])


def reduced_geodesic(history, eps, u0, end=END):
    # Use cosmic time and enforce the metric mass-shell constraint algebraically.
    # The other integration uses proper time and evolves the lapse as an extra ODE.
    def rhs(t, y):
        x, u = y
        T = lapse(t, x, u, J, eps, history)
        f = 1 - 2*eps/x
        accel = (history.h_prime(t)*x*np.sqrt(f)*T*T + x*history.h(t)**2
                 - 1/x**2 + J/x**3*(1-3*eps/x))
        return [u/T, accel/T]
    def crossing(t, y):
        return y[0]-2
    crossing.terminal = True
    crossing.direction = 1
    solver = solve_ivp(rhs, (0,end), [X0,u0], method="DOP853", rtol=4e-13, atol=4e-15,
                       max_step=.008, events=crossing, dense_output=True)
    if not solver.success:
        raise RuntimeError(solver.message)
    return solver


def gr(history, mass, u0, end=END):
    eps = physical_scales(mass)["epsilon"]
    proper, _ = integrate_gr(X0, eps, bg=history, t_end=end, j=J, u0=u0,
                             rtol=5e-13, atol=5e-15, max_step=.01)
    reduced = reduced_geodesic(history, eps, u0, end)
    crossed = len(proper.t_events[1]) > 0
    assert crossed == bool(len(reduced.t_events[0]))
    stop = proper.y[0,-1]
    check = np.linspace(0, proper.t[-1], 501)
    t, x, u, _ = proper.sol(check)
    common = np.minimum(t, reduced.t[-1])
    dx, du = np.max(np.abs(reduced.sol(common) - np.array([x,u])), axis=1)
    norm = np.max(np.abs(normalization(proper.y, J, eps, history)+1))
    if max(dx, du) > 3e-7 or abs(stop-reduced.t[-1]) > 3e-7 or norm > 2e-10:
        raise ValueError(f"geodesic comparison failed: delta={history.delta}, mass={mass}, "
                         f"u0={u0}, dx={dx}, du={du}, stops={stop}, {reduced.t[-1]}, norm={norm}")
    return dict(mass_solar=mass, crossed_2R=crossed, stop_tau=stop, last_x=proper.y[1,-1],
                sample_max_x=max(x), last_u=proper.y[2,-1], max_normalization_residual=norm,
                max_x_disagreement=dx, max_u_disagreement=du, stop_disagreement=abs(stop-reduced.t[-1]))


def main():
    grid = np.linspace(0,1,4001)
    histories = []
    for delta in DELTAS:
        history = History(delta)
        stats = dict(delta=delta, max_abs_fractional_scale_change=abs(np.expm1(delta)),
                     max_abs_fractional_h_change=float(max(abs(history.h(grid)/REFERENCE.h(grid)-1))),
                     max_abs_alpha_change=float(max(abs(history.alpha(grid)-REFERENCE.alpha(grid)))),
                     min_h=float(min(history.h(grid))), max_hprime=float(max(history.h_prime(grid))))
        cases = []
        for u0 in (-.05,.05):
            coarse = weak(history,u0,1e-9,.06)
            fine = weak(history,u0,2e-12,.015)
            assert coarse["label"] == fine["label"] != "unresolved"
            if delta == 0:
                assert fine["label"] == ("escape" if u0<0 else "bound")
            cases.append(dict(u0=u0,weak=fine, weak_join_x_refinement=abs(fine["x_at_join"]-coarse["x_at_join"]),
                              weak_witness_tau_refinement=abs(fine["witness_tau"]-coarse["witness_tau"]),
                              gr=[gr(history,mass,u0) for mass in (1e12,1e15)]))
        histories.append(dict(background=stats, cases=cases))
        print(delta,[(r["weak"]["label"],[round(g["stop_tau"],3) for g in r["gr"]]) for r in cases],flush=True)
    # One primary high-mass trajectory reached 1.96 R at the time limit.
    # Store the preplanned result above and the later diagnostic separately.
    result=dict(x0=X0,j=J,tau_end=END, scales_1e12=physical_scales(1e12), histories=histories,
                supplementary_high_mass=dict(delta=-.003,u0=.05,tau_end=13.,
                                               gr=gr(History(-.003),1e15,.05,end=13.)))
    (DEST/"comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
