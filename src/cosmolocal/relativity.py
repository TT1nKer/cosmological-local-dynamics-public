"""Independent exact timelike McVittie geodesics, Nolan (2014), Eqs 13-15.

sigma = H_Lambda * proper time; state=(tau,x,u=dx/dsigma,T=dtau/dsigma).
epsilon=GM/(c**2 R). j=L**2/(GM R), with L defined using proper time.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from .model import LCDM


def lapse(t, x, u, j, eps, bg):
    f = 1-2*eps/x
    chi = f-eps*bg.h(t)**2*x*x
    beta = eps*x*bg.h(t)/np.sqrt(f)
    if f <= 0 or chi <= 0:
        raise ValueError("This implementation requires the regular chi>0 region")
    return (-beta*u+np.sqrt(beta**2*u*u+chi*(1+eps*u*u/f+eps*j/x**2)))/chi


def circular_j_gr(x, eps, bg=None):
    bg = bg or LCDM()
    f = 1-2*eps/x
    chi = f-eps*bg.h(0)**2*x*x
    # Initial u=0 and du/dsigma=0, including the normalization T**2.
    const = x*np.sqrt(f)*bg.h_prime(0)/chi-1/x**2+x*bg.h(0)**2
    coeff = (1-3*eps/x)/x**3+eps*np.sqrt(f)*bg.h_prime(0)/(chi*x)
    return -const/coeff


def normalization(y, j, eps, bg):
    t, x, u, T = y
    f = 1-2*eps/x
    chi = f-eps*bg.h(t)**2*x*x
    return -chi*T*T-2*eps*x*bg.h(t)/np.sqrt(f)*T*u+eps*u*u/f+eps*j/x**2


def integrate_gr(x0, eps, bg=None, t_end=8.0, rtol=2e-11, atol=2e-13,
                 j=None, u0=0.0, max_step=0.025):
    """Use proper radial velocity u0 and, if j is omitted, the resting circular launch's j."""
    bg = bg or LCDM()
    j = circular_j_gr(x0, eps, bg) if j is None else j
    T0 = lapse(0, x0, u0, j, eps, bg)

    def rhs(sigma, y):
        t, x, u, T = y
        f = 1-2*eps/x; h = bg.h(t)
        du = x*np.sqrt(f)*bg.h_prime(t)*T*T+(1-3*eps/x)*j/x**3-1/x**2+x*h*h
        # Algebraically rearranged to reduce cancellation for eps << 1.
        dT = h/np.sqrt(f)*(1-T*T+3*eps/x*T*T)-2*eps/(x*x*f)*T*u
        return [T, u, du, dT]

    def end_time(sigma, y):
        return y[0]-t_end

    def end_radius(sigma, y):
        return y[1]-2.0

    end_time.terminal = end_radius.terminal = True
    end_time.direction = end_radius.direction = 1
    sol = solve_ivp(rhs, (0, t_end*1.2), [0, x0, u0, T0], method="DOP853",
                    rtol=rtol, atol=atol, max_step=max_step,
                    events=[end_time, end_radius], dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol, j
