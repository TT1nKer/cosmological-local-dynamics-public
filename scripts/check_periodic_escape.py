"""Independent ODE/coordinate controls; none supplies the escape proof."""
from pathlib import Path
import csv
import hashlib
import itertools
import json
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/periodic_escape'
C = 234/625
SCALE_ENERGY = -41581/30000
AMIN = brentq(lambda r: C/(2*r*r)-1/r-r*r/2-SCALE_ENERGY, .34, .36,
               xtol=5e-15)


def potential(r, R, J):
    r, R = np.asarray(r), np.asarray(R)
    return J/(2*r*r)-r*r/2+np.where(r < R, -3/(2*R)+r*r/(2*R**3), -1/r)


def radial_run(R0=AMIN, U0=0., r0=.6, v0=-.1, J=.1, horizon=4.,
               method='DOP853', rtol=2e-11, step=.01, frozen=None):
    def rhs(t, y):
        R, U, r, v, work = y
        interior = r < R
        flow = U*1.5/R**2*(1-r*r/R**2) if interior else 0.
        return [U, C/R**3-1/R**2+R, v, J/r**3-r/max(r, R)**3+r, flow]
    if frozen is not None:
        R0, U0 = frozen, 0.
        def rhs(t, y):
            R, U, r, v, work = y
            return [0., 0., v, J/r**3-r/max(r, R)**3+r, 0.]
    def surface(t, y): return y[2]-y[0]
    def escape(t, y): return y[2]-1.1
    escape.direction = 1
    escape.terminal = True
    sol = solve_ivp(rhs, (0, horizon), [R0, U0, r0, v0, 0.], method=method,
                    rtol=rtol, atol=rtol/100, max_step=step,
                    events=[surface, escape], dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    t = np.unique(np.r_[np.linspace(0, sol.t[-1], 1501), *sol.t_events])
    R, U, r, v, work = sol.sol(t)
    E = v*v/2+potential(r, R, J)
    se = U*U/2+C/(2*R*R)-1/R-R*R/2
    crossings = []
    for tc, state in zip(sol.t_events[0], sol.y_events[0]):
        rr, uu, rtr, vtr, ww = state
        crossings.append(dict(time=float(tc), radius=float(rtr),
            source_speed=float(uu), tracer_speed=float(vtr),
            outward=bool(vtr > uu), energy=float(vtr*vtr/2+potential(rtr, rr, J))))
    summary = dict(method=method, rtol=rtol, max_step=step,
        initial=dict(R=R0, U=U0, r=r0, v=v0, J=J), frozen=frozen,
        escape_time=float(sol.t_events[1][0]) if len(sol.t_events[1]) else None,
        first_exit=next((x for x in crossings if x['outward']), None), crossings=crossings,
        energy_work_error=float(max(abs(E-E[0]-work))),
        source_energy_error=float(max(abs(se-se[0]))),
        min_radius=float(min(r)), max_radius=float(max(r)))
    return summary, np.array([t, R, U, r, v, E, work]).T


def write_csv(path, data, header):
    with path.open('w') as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(data)


def cartesian_control():
    # Separate Cartesian acceleration, no J/r^3 radial equation.
    def rhs(t, y):
        R, U, x, yy, vx, vy = y
        rad = np.hypot(x, yy)
        factor = 1-1/max(R, rad)**3
        return [U, C/R**3-1/R**2+R, vx, vy, factor*x, factor*yy]
    def surface(t, y): return np.hypot(y[2], y[3])-y[0]
    sol = solve_ivp(rhs, (0, 1.3), [AMIN, 0., .6, 0., -.1, np.sqrt(.1)/.6],
        rtol=2e-12, atol=2e-14, max_step=.003, events=surface, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    exits = []
    for t, y in zip(sol.t_events[0], sol.y_events[0]):
        R, U, x, yy, vx, vy = y
        r = np.hypot(x, yy)
        vr = (x*vx+yy*vy)/r
        if vr > U:
            exits.append(dict(time=float(t), radius=float(r), radial_velocity=float(vr),
                energy=float((vx*vx+vy*vy)/2-1/r-r*r/2)))
    z = sol.sol(np.linspace(0, 1.3, 1001))
    j = (z[2]*z[5]-z[3]*z[4])**2
    return dict(first_exit=exits[0], max_angular_momentum_square_error=float(max(abs(j-.1))))


def main():
    start = time.perf_counter()
    outputs = []
    controls = []
    for name, kw in [('main', {}), ('tight', dict(rtol=2e-13, step=.003)),
                     ('radau', dict(method='Radau', rtol=2e-11, step=.005))]:
        s, data = radial_run(**kw)
        s['name'] = name
        controls.append(s)
        path = OUT/f'{name}_trajectory.csv'
        write_csv(path, data, ['t', 'R', 'U', 'r', 'v', 'energy', 'work'])
        outputs.append(path)
        print(name, s['escape_time'], s['energy_work_error'], flush=True)
    controls.append(dict(name='cartesian', **cartesian_control()))
    frozen = []
    for R in (AMIN, .4, .48):
        s, _ = radial_run(frozen=R, horizon=8.)
        frozen.append(s)
    samples = []
    for r, v, j in itertools.product((.599, .6, .601), (-.101, -.1, -.099), (.099, .1, .101)):
        s, _ = radial_run(r0=r, v0=v, J=j)
        samples.append(s)
    # Initial phase is defined by the zero-amplitude critical orbit's
    # pericentre, independently verified in the high-precision audit.
    coefficient = json.loads((OUT/'small_amplitude_128.json').read_text())['values']
    mid = lambda k: (coefficient[k]['lower']+coefficient[k]['upper'])/2
    A, Omega, phase, barrier = map(mid, ('coefficient', 'Omega', 'initial_source_phase', 'barrier'))
    small = []
    for eps, sign in itertools.product((.01, .005, .0025, .00125, .000625), (1, -1)):
        E0 = barrier-eps*A/2
        vv = -np.sqrt(2*(E0-potential(.6, .4, .1)))
        R0 = .4+sign*eps*np.sin(phase)
        U0 = sign*eps*Omega*np.cos(phase)
        s, _ = radial_run(R0=R0, U0=U0, v0=vv, horizon=1.5, rtol=2e-13, step=.003)
        gain = s['first_exit']['energy']-E0
        small.append(s | dict(epsilon=eps, phase_sign=sign, initial_gap=barrier-E0,
            first_pass_gain=gain, gain_over_epsilon=gain/eps,
            first_exit_gap=s['first_exit']['energy']-barrier,
            linear_gain=sign*eps*A, residual_over_epsilon_squared=(gain-sign*eps*A)/eps**2))
        print('small', eps, sign, gain/eps, flush=True)
    result = dict(controls=controls, frozen_controls=frozen, box_samples=samples,
                  small_amplitude=small,
                  scope='Floating ODE controls only; a negative first-pass gap is not all-future retention.')
    path = OUT/'numerical_controls.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    outputs.append(path)
    inputs = ['scripts/check_periodic_escape.py', 'results/periodic_escape/small_amplitude_128.json']
    (OUT/'numerical_receipt.json').write_text(json.dumps(dict(
        elapsed_seconds=time.perf_counter()-start,
        input_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in inputs},
        output_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in outputs}), indent=2)+'\n')


if __name__ == '__main__':
    main()
