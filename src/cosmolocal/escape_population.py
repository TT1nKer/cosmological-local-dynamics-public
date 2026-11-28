"""Finite-pass population experiments, not interval certificates.

All launch phases at a given epsilon use one and the same exact Kurth
scale orbit. The ensemble is a distribution of incoming test particles;
it has no self-gravity and is not the source's own distribution.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gamma


RSTAR, J, R0 = .4, .1, .6
C = RSTAR - RSTAR**4
OMEGA = np.sqrt(1/RSTAR**3 - 4)


def exterior_potential(r):
    return J/(2*r*r) - 1/r - r*r/2


SADDLE = brentq(lambda r: -J/r**3 + 1/r**2 - r, .8, 1.)
BARRIER = exterior_potential(SADDLE)


def asymptotic_phase_fraction(q):
    """Uniform launch phase; positive deficit q times epsilon*A."""
    return np.arccos(np.clip(q, 0, 1))/np.pi


def positive_cosine_moment(power):
    """Mean of max(cos(phi),0)**power over a full phase period."""
    return gamma((power+1)/2)/(2*np.sqrt(np.pi)*gamma((power+2)/2))


@dataclass
class PeriodicSource:
    epsilon: float
    pericentre_time: float
    rtol: float = 2e-12
    step: float = .01

    def __post_init__(self):
        if not 0 < self.epsilon <= .02:
            raise ValueError('Experiment is restricted to 0 < epsilon <= .02')
        def rhs(t, y):
            R, U = y
            return U, C/R**3 - 1/R**2 + R
        def lower_turn(t, y):
            return y[1]
        lower_turn.direction = 1
        self.solution = solve_ivp(rhs, (0, 4), [RSTAR+self.epsilon, 0.],
            rtol=self.rtol, atol=self.rtol/100, max_step=self.step,
            method='DOP853', dense_output=True, events=lower_turn)
        if not self.solution.success or not len(self.solution.t_events[0]):
            raise RuntimeError('Source orbit failed')
        self.period = 2*self.solution.t_events[0][0]
        self.frequency = 2*np.pi/self.period
        self.rmax = RSTAR+self.epsilon
        self.energy = C/(2*self.rmax**2)-1/self.rmax-self.rmax**2/2
        self.max_speed = np.sqrt(2*(self.energy-(C/(2*RSTAR**2)-1/RSTAR-RSTAR**2/2)))
        z = self.solution.sol(np.linspace(0, self.period, 1001))
        energies = z[1]**2/2+C/(2*z[0]**2)-1/z[0]-z[0]**2/2
        self.energy_error = float(np.max(np.abs(energies-self.energy)))
        self.closure_error = float(np.max(np.abs(self.solution.sol(self.period)-[self.rmax, 0.])))

    def state(self, t, phase):
        # R = R* + epsilon*sin(Omega*(t-tp)+phase) + O(epsilon**2).
        shift = (phase-self.frequency*self.pericentre_time-np.pi/2)/self.frequency
        return self.solution.sol(np.mod(t+shift, self.period))


def first_pass(source, phase, deficit, *, rtol=2e-10, step=.015,
               method='DOP853', cartesian=False):
    """Stop at first outward source crossing; integrate work independently."""
    E0 = BARRIER-deficit
    kinetic = 2*(E0-exterior_potential(R0))
    if kinetic <= 0:
        raise ValueError('Incoming state does not exist')
    v0 = -np.sqrt(kinetic)
    if cartesian:
        y0 = [R0, 0., v0, np.sqrt(J)/R0, 0.]
        def rhs(t, y, inside):
            x, yy, vx, vy, work = y
            r = np.hypot(x, yy)
            R, U = source.state(t, phase)
            f = 1 - 1/(R if inside else r)**3
            flow = U*1.5/R**2*(1-r*r/R**2) if inside else 0.
            return vx, vy, f*x, f*yy, flow
        radius = lambda y: np.hypot(y[0], y[1])
    else:
        y0 = [R0, v0, 0.]
        def rhs(t, y, inside):
            r, v, work = y
            R, U = source.state(t, phase)
            flow = U*1.5/R**2*(1-r*r/R**2) if inside else 0.
            return v, J/r**3-r/(R if inside else r)**3+r, flow
        radius = lambda y: y[0]
    def outward(t, y):
        return radius(y)-source.state(t, phase)[0]
    outward.direction = 1
    outward.terminal = True
    def inward(t, y):
        return radius(y)-source.state(t, phase)[0]
    inward.direction = -1
    inward.terminal = True
    entry = solve_ivp(lambda t,y: rhs(t,y,False), (0, 1.6), y0,
        rtol=rtol, atol=rtol/100, max_step=step, method=method, events=inward)
    if not entry.success or len(entry.t_events[0]) != 1:
        raise RuntimeError('First inward crossing failed')
    # Separate smooth exterior/interior solves prevent a step-size error
    # estimator from overlooking the force-derivative kink at the surface.
    sol = solve_ivp(lambda t,y: rhs(t,y,True), (entry.t_events[0][0], 1.6),
                    entry.y_events[0][0], rtol=rtol, atol=rtol/100,
                    max_step=step, method=method, events=outward)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise RuntimeError('No unique first outward crossing found')
    t = sol.t_events[0][0]
    y = sol.y_events[0][0]
    r = radius(y)
    v = (y[0]*y[2]+y[1]*y[3])/r if cartesian else y[1]
    E = v*v/2+exterior_potential(r)
    angular_error = (y[0]*y[3]-y[1]*y[2])**2-J if cartesian else 0.
    speed_squared = 2*(E-exterior_potential(source.rmax))
    # Relevant only when E>B and v>0. The exterior potential increases
    # throughout [exit radius,Rmax] for these stated parameters.
    no_recapture_margin = np.sqrt(max(speed_squared, 0.))-source.max_speed
    return dict(phase=float(phase), deficit=float(deficit),
        entry_time=float(entry.t_events[0][0]),
        time=float(t), radius=float(r), radial_velocity=float(v),
        gain=float(E-E0), gap=float(E-BARRIER), work=float(y[-1]),
        work_error=float(E-E0-y[-1]), angular_error=float(angular_error),
        no_recapture_margin=float(no_recapture_margin))
