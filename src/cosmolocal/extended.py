"""Fixed finite-mass spherical excess potentials and their radial classifiers.

All quantities use the FIRST cycle's reference mass M_ref and length R_ref.
mass is M_total/M_ref: equal enclosed mass does not imply equal total mass.
These are controlled Newtonian models, not newly constructed exact GR metrics.
"""
from dataclasses import dataclass, replace
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from .model import LCDM
from .classify import Outcome


@dataclass(frozen=True)
class SphericalPotential:
    kind: str = "point"
    scale: float = 0.0
    mass: float = 1.0

    def __post_init__(self):
        if self.kind not in ("point", "plummer", "hernquist"):
            raise ValueError("Unknown profile")
        if self.mass <= 0 or self.scale < 0:
            raise ValueError("Require mass>0 and scale>=0")
        if self.kind == "point" and self.scale != 0:
            raise ValueError("Point mass requires scale=0")

    def phi(self, r):
        r = np.asarray(r)
        if self.kind == "plummer":
            return -self.mass/np.sqrt(r*r+self.scale**2)
        return -self.mass/(r+self.scale)

    def g(self, r):
        """Positive inward force magnitude dPhi/dr."""
        r = np.asarray(r)
        if self.kind == "plummer":
            return self.mass*r/(r*r+self.scale**2)**1.5
        return self.mass/(r+self.scale)**2

    def gprime(self, r):
        r = np.asarray(r)
        if self.kind == "plummer":
            return self.mass*(self.scale**2-2*r*r)/(r*r+self.scale**2)**2.5
        return -2*self.mass/(r+self.scale)**3

    def enclosed_mass(self, r):
        return np.asarray(r)**2*self.g(r)

    def matched_enclosed(self, radius, enclosed=1.0):
        if radius <= 0 or enclosed <= 0:
            raise ValueError("Matching radius and enclosed mass must be positive")
        return replace(self, mass=self.mass*enclosed/self.enclosed_mass(radius))

    def balance_radius(self, alpha):
        if alpha <= 0:
            raise ValueError("Positive tide required")
        if self.scale == 0:
            return (self.mass/alpha)**(1/3)
        if self.kind == "plummer":
            return np.sqrt(max(0, (self.mass/alpha)**(2/3)-self.scale**2))
        return brentq(lambda r: alpha*r*(r+self.scale)**2-self.mass,
                      0, (self.mass/alpha)**(1/3), xtol=4e-15)

    def fold(self, alpha):
        balance = self.balance_radius(alpha)
        if balance == 0:
            return 0.0, 0.0
        if self.kind == "plummer":
            equation = lambda r: self.mass*(r*r+4*self.scale**2)/(r*r+self.scale**2)**2.5-4*alpha
        else:
            equation = lambda r: self.mass*(r+3*self.scale)/(r*(r+self.scale)**3)-4*alpha
        radius = brentq(equation, max(1e-12, balance*1e-10), balance, xtol=4e-15)
        return radius, self.circular_j(radius, alpha)

    def circular_j(self, r, alpha):
        if self.scale == 0:
            return self.mass*np.asarray(r)-alpha*np.asarray(r)**4
        return r**3*self.g(r)-alpha*r**4

    def extrema(self, j, alpha):
        fold, critical = self.fold(alpha)
        if j <= 0:
            raise ValueError("Require J>0 for radial barrier classification")
        if j >= critical:
            return None
        p = lambda r: self.circular_j(r, alpha)-j
        return (brentq(p, 0, fold, xtol=5e-15),
                brentq(p, fold, self.balance_radius(alpha), xtol=5e-15))

    def effective(self, r, j, alpha):
        return self.phi(r)+j/(2*np.asarray(r)**2)-alpha*np.asarray(r)**2/2


def classify_spherical(x0, v0, j, potential, bg=None, t_end=30,
                       rtol=1e-10, atol=1e-12, max_step=.1, guard=1e-10):
    bg = bg or LCDM()
    if not isinstance(bg, LCDM) or bg.alpha(0) <= 0 or j <= 0 or x0 <= 0:
        raise ValueError("Require accelerating LCDM, x0>0 and J>0")
    crit = potential.fold(1)[1]
    if j > crit+guard:
        return Outcome("escape", 0, x0, v0, j-crit, 0, "no_future_well")
    if j >= crit-guard:
        return Outcome("unresolved", 0, x0, v0, 0, 0, "degenerate_barrier")
    b = potential.extrema(j, 1)[1]
    B = potential.effective(b, j, 1)
    E = lambda t,y: .5*y[1]**2+potential.effective(y[0], j, bg.alpha(t))
    bound_margin = lambda t,y: min(B-E(t,y), b-y[0])-guard
    escape_margin = lambda t,y: min(y[0]-potential.extrema(j,bg.alpha(t))[1], y[1])-guard
    y0=[x0,v0]
    if bound_margin(0,y0)>0:
        return Outcome("bound",0,x0,v0,float(B-E(0,y0)),0,"future_barrier_energy")
    if escape_margin(0,y0)>0:
        return Outcome("escape",0,x0,v0,float(escape_margin(0,y0)),0,"outward_outer_barrier")
    def rhs(t,y):
        return [y[1],j/y[0]**3-potential.g(y[0])+bg.alpha(t)*y[0]]
    bound_margin.terminal=escape_margin.terminal=True
    bound_margin.direction=escape_margin.direction=1
    sol=solve_ivp(rhs,(0,t_end),y0,method="DOP853",rtol=rtol,atol=atol,
                  max_step=max_step,events=[bound_margin,escape_margin])
    if not sol.success:raise RuntimeError(sol.message)
    label="bound" if len(sol.t_events[0]) else "escape" if len(sol.t_events[1]) else "unresolved"
    return Outcome(label,float(sol.t[-1]),float(sol.y[0,-1]),float(sol.y[1,-1]),
                   float(B-E(sol.t[-1],sol.y[:,-1])),sol.nfev,
                   "future_barrier_energy" if label=="bound" else "outward_outer_barrier" if label=="escape" else "finite_horizon")
