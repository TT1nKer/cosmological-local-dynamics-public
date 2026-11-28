"""Units: R=(GM/H_Lambda**2)**(1/3), tau=H_Lambda*(t-t_initial).

J is squared specific angular momentum divided by GM*R, NOT angular momentum.
The mass is the fixed central mass excess in the weak-field McVittie model.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

X_FOLD = 4.0 ** (-1.0 / 3.0)
J_CRIT = 0.75 * X_FOLD


@dataclass(frozen=True)
class LCDM:
    omega_m: float = 0.315
    a_initial: float = 1.0

    def __post_init__(self):
        if not 0 < self.omega_m < 1 or self.a_initial <= 0:
            raise ValueError("Require 0 < omega_m < 1 and a_initial > 0")

    @property
    def eta0(self):
        return np.arcsinh(np.sqrt((1-self.omega_m)/self.omega_m)
                          * self.a_initial**1.5)

    def eta(self, t):
        return self.eta0 + 1.5*np.asarray(t)

    def matter_ratio(self, t):
        # csch(eta)^2 evaluated without overflow at late times.
        z = np.exp(-2*self.eta(t))
        return 4*z/(1-z)**2

    def h(self, t):
        return 1/np.tanh(self.eta(t))

    def h_prime(self, t):
        return -1.5*self.matter_ratio(t)

    def alpha(self, t):
        return 1-0.5*self.matter_ratio(t)

    def alpha_prime(self, t):
        return 1.5*self.matter_ratio(t)*self.h(t)

    def scale_factor(self, t):
        return self.a_initial*(np.sinh(self.eta(t))/np.sinh(self.eta0))**(2/3)


@dataclass(frozen=True)
class ConstantTide:
    value: float = 1.0

    def alpha(self, t):
        return np.zeros_like(np.asarray(t), dtype=float)+self.value

    def alpha_prime(self, t):
        return np.zeros_like(np.asarray(t), dtype=float)


def potential(x, j, alpha):
    return j/(2*np.asarray(x)**2)-1/np.asarray(x)-alpha*np.asarray(x)**2/2


def energy(x, v, j, alpha):
    return 0.5*np.asarray(v)**2+potential(x, j, alpha)


def force(x, j, alpha):
    return j/np.asarray(x)**3-1/np.asarray(x)**2+alpha*np.asarray(x)


def extrema(j, alpha=1.0):
    """Stable and unstable positive radii for a positive tide and J>0.

    Near a double root, explicitly report the lack of two distinct roots.
    """
    if j <= 0 or alpha <= 0:
        raise ValueError("This outer-barrier routine requires J>0, alpha>0")
    fold = (1/(4*alpha))**(1/3)
    if j >= 0.75*fold:
        return None
    p = lambda x: x-alpha*x**4-j
    inner = brentq(p, 0, fold, xtol=5e-15)
    outer = brentq(p, fold, alpha**(-1/3), xtol=5e-15)
    return inner, outer


def circular_j(x, alpha):
    return x-alpha*x**4


def integrate(x0, v0, j, background=None, t_end=20.0,
              rtol=1e-10, atol=1e-12, method="DOP853", max_step=0.08,
              escape_radius=2.0, dense_output=True):
    """Integrate radial motion plus the exact nonautonomous energy work.

    x=escape_radius is a trajectory plotting stop, not a binding definition.
    """
    bg = background or LCDM()
    if x0 <= 0 or j <= 0:
        raise ValueError("Require x0>0, J>0")

    def rhs(t, y):
        x, v, work = y
        return [v, force(x, j, bg.alpha(t)), -0.5*bg.alpha_prime(t)*x*x]

    def outward_stop(t, y):
        return y[0]-escape_radius

    outward_stop.terminal = True
    outward_stop.direction = 1
    sol = solve_ivp(rhs, (0, t_end), [x0, v0, 0.0], rtol=rtol, atol=atol,
                    method=method, max_step=max_step, dense_output=dense_output,
                    events=outward_stop)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def integrate_comoving(x0, v0, j, bg=None, t_end=8.0, rtol=1e-11, atol=1e-13):
    """Independent coordinate formulation q=x/a, w=dq/dtau.

    q''+2h q'=J/(a**4 q**3)-1/(a**3 q**2).
    """
    bg = bg or LCDM()
    a0 = bg.scale_factor(0)

    def rhs(t, y):
        q, w = y
        a = bg.scale_factor(t)
        return [w, -2*bg.h(t)*w+j/(a**4*q**3)-1/(a**3*q**2)]

    sol = solve_ivp(rhs, (0, t_end), [x0/a0, (v0-bg.h(0)*x0)/a0],
                    method="DOP853", rtol=rtol, atol=atol,
                    max_step=0.025, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def physical_scales(mass_msun=1e12, h0_km_s_mpc=67.4, omega_m=0.315):
    # IAU 2015 nominal solar mass parameter (exact nominal conversion).
    gm_sun = 1.3271244e20
    mpc_m = 3.085677581491367e22
    c = 299792458.0
    gyr_s = 365.25*86400*1e9
    h_lambda = h0_km_s_mpc*1000/mpc_m*np.sqrt(1-omega_m)
    radius = (gm_sun*mass_msun/h_lambda**2)**(1/3)
    return {"R_Mpc": radius/mpc_m, "T_Gyr": 1/h_lambda/gyr_s,
            "V_km_s": h_lambda*radius/1000,
            "epsilon": (h_lambda*radius/c)**2}
