"""Conditional all-future confinement under exponentially receding companions.

Distance condition: |R(t_*+u)| >= d exp(gamma*u), gamma>0, for every u>=0.
Orientation is arbitrary. This premise is not inferred from present distance.
"""
import numpy as np
from scipy.integrate import solve_ivp
from .model import LCDM
from .robust import certify


def companion_integral_upper(b,mass,distance,rate=1.0,terms=32):
    """Positive-series upper bound on the all-future sharp-force integral.

    I=mass/(rate*d^3) sum_{n>=0} [(n+2)/(n+3)] (b/d)^n.
    The tail is <= x^terms/(1-x). Floating search needs independent Arb checking.
    """
    b=np.asarray(b,dtype=float);x=b/distance
    if mass<0 or rate<=0 or distance<=0 or np.any((b<=0)|(b>=distance)):
        raise ValueError('Require nonnegative mass, positive recession rate, and 0<b<distance')
    if not isinstance(terms,int) or terms<1:raise ValueError('Require a positive term count')
    total=np.zeros_like(x)
    for n in range(terms):total+=(n+2)/(n+3)*x**n
    return mass/(rate*distance**3)*(total+x**terms/(1-x))


def certify_receding(y,scale,budget,companion_mass,distance_lower,rate_lower=1.0,**kwargs):
    """All-future result conditional on recession and global mass/state budgets."""
    mu,d,gamma=companion_mass,distance_lower,rate_lower
    envelope=lambda b:mu*(2*d-b)/(d*d*(d-b)**2)
    integral=lambda b:companion_integral_upper(b,mu,d,gamma)
    return certify(y,scale,np.zeros((3,3)),budget,route='coupled_barrier',full_angular=True,
                   forcing_bound=envelope,force_integral=integral,all_future=True,**kwargs)


def recession_rate_lower(host_mass_upper,companion_mass,distance,bg=None):
    """Candidate rate for a reciprocal softened two-centre model.

    Requires initial radial separation speed >= rate*distance. The strict
    inequality rate^2 < alpha(0)-(M+mu)/distance^3 is checked separately in Arb.
    No positive value means this particular comparison is unavailable.
    """
    bg=bg or LCDM()
    squared=float(bg.alpha(0))-(host_mass_upper+companion_mass)/distance**3
    if squared<=0:return None
    return np.sqrt(squared)*(1-1e-12)


def integrate_pair(R0,V0,total_mass,scale=.05,bg=None,horizon=20,**options):
    """Reciprocal Plummer-softened pair separation, plus homogeneous cosmology.

    This is a closed Newtonian two-centre surrogate. Centres gravitate mutually;
    profiles remain rigid and tracer feedback is neglected. It is not a halo
    deformation, collisionless N-body, or exact-GR calculation.
    """
    bg=bg or LCDM()
    def rhs(t,y):
        R=y[:3];return np.r_[y[3:],-total_mass*R/(R@R+scale*scale)**1.5+bg.alpha(t)*R]
    return solve_ivp(rhs,(0,horizon),np.r_[R0,V0],method='DOP853',dense_output=True,
                     rtol=options.get('rtol',2e-12),atol=options.get('atol',2e-14),
                     max_step=options.get('max_step',.05))


def softened_companion_force(q,R,mass,scale=.05):
    separation=R-q
    return mass*(separation/(separation@separation+scale*scale)**1.5-
                 R/(R@R+scale*scale)**1.5)
