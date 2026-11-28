"""Exact radial Kottler geodesics and their infinitesimal tidal tensor.

rho=H_Lambda*R/c, eta=G*M*H_Lambda/c^3, tau=H_Lambda*proper_time.
This is a one-centre GR calculation. It does not insert a self-gravitating
finite-size halo into that spacetime or certify the previous tracer population.
"""
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq


def cosmological_horizon(eta):
    if not 0<eta<1/np.sqrt(27):raise ValueError('Require two nondegenerate Kottler horizons')
    return brentq(lambda r:1-2*eta/r-r*r,eta**(1/3),1,xtol=5e-15)


def outgoing_tide(eta,rho0,horizon=12,rtol=2e-12,atol=2e-14):
    """Hubble-rate outward initial data, with regular outgoing null coordinate.

    log-radius and radial logarithmic rate avoid exponentially large states.
    The exact initial energy is E^2=1-2*eta/rho0; initial rho'=rho0.
    """
    if not 0<eta<1/np.sqrt(27):raise ValueError('Require a subextremal positive mass')
    kappa=eta/rho0**3
    if not 0<kappa<1 or rho0>=cosmological_horizon(eta) or 2*eta>=rho0:
        raise ValueError('Require an initially outward-accelerating orbit in the static region')
    E=np.sqrt(1-2*eta/rho0);gamma=np.sqrt(1-kappa)
    def rhs(t,y):
        z,w,Q,U=y;rho=rho0*np.exp(z);k=kappa*np.exp(-3*z)
        return [w,1-k-w*w,2*k,1/(E+rho*w)]
    rh=cosmological_horizon(eta)
    def crossing(t,y):return rho0*np.exp(y[0])-rh
    crossing.direction=1
    sol=solve_ivp(rhs,(0,horizon),[0,1,0,0],method='DOP853',rtol=rtol,atol=atol,
                  max_step=.05,events=crossing,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    # Independent all-future quadrature in inverse radius, including the tail.
    exact_integral,error=quad(lambda u:2*kappa*u*u/np.sqrt(1-2*kappa*u*u+2*kappa*u**3),0,1,
                              epsabs=2e-14,epsrel=2e-13)
    z,w=sol.y[:2];rho=rho0*np.exp(z)
    scaled_residual=w*w-1-2*kappa*np.exp(-3*z)+2*kappa*np.exp(-2*z)
    final_tail_upper=2*kappa*np.exp(-3*z[-1])/(3*np.sqrt(1-kappa*np.exp(-3*z[-1])))
    return dict(solution=sol,eta=eta,rho_initial=rho0,kappa_initial=kappa,
        cosmological_horizon=rh,horizon_crossing_tau=float(sol.t_events[0][0]) if len(sol.t_events[0]) else None,
        initial_energy=E,recession_rate_lower=gamma,
        weyl_integral_quadrature=float(exact_integral),quadrature_error_estimate=float(error),
        weyl_integral_analytical_upper=2*kappa/(3*gamma),
        integrated_to_end=float(sol.y[2,-1]),remaining_integral_upper=float(final_tail_upper),
        scaled_energy_residual=float(np.max(abs(scaled_residual))),
        minimum_exponential_radius_ratio=float(np.min(np.exp(z-gamma*sol.t))),
        outgoing_coordinate_rate_at_horizon=1/(2*E),
        weyl_norm_at_horizon=2*eta/rh**3,
        curvature_scalar_at_horizon=24+48*eta*eta/rh**6,
        final_radius=float(rho[-1]))
