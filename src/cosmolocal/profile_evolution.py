"""Spherical profile evolution: enclosed-mass erosion, not just total mass loss.

See docs/profile_evolution.md for the profile-independent proof. The concrete
search below specializes it to Plummer profiles with declared expansion legs.
Legs bound ALL positive scale variation, including repeated excursions. They
are assumptions about the complete time interval, not inferred from endpoints.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from .model import LCDM, ConstantTide


def depth(r, b, scale):
    """Unit-mass potential depth Phi(b)-Phi(r), stable for nearby radii."""
    r=np.asarray(r);b=np.asarray(b)
    x=np.sqrt(r*r+scale*scale);z=np.sqrt(b*b+scale*scale)
    return (b*b-r*r)/(x*z*(x+z))


@dataclass(frozen=True)
class ShapeBudget:
    initial_scale: float
    minimum_scale: float
    maximum_scale: float
    expansion_legs: tuple = ()

    def __post_init__(self):
        values=[self.initial_scale,self.minimum_scale,self.maximum_scale]
        if not all(np.isfinite(x) and x>0 for x in values):
            raise ValueError('Require finite positive core scales')
        if not self.minimum_scale<=self.initial_scale<=self.maximum_scale:
            raise ValueError('Initial scale must lie in its declared interval')
        for lo,hi in self.expansion_legs:
            if not self.minimum_scale<=lo<hi<=self.maximum_scale:
                raise ValueError('Expansion legs must be ordered inside the scale interval')

    def expansion_work(self,a,b,mass_upper):
        return mass_upper*sum((depth(a,b,lo)-depth(a,b,hi)
                               for lo,hi in self.expansion_legs),
                              np.zeros(np.broadcast_shapes(np.shape(a),np.shape(b))))


def background_caps(bg,tau,horizon,all_future):
    if isinstance(bg,LCDM):
        a0=float(bg.alpha(tau));cap=1. if all_future else float(bg.alpha(tau+horizon))
    elif isinstance(bg,ConstantTide):a0=cap=float(bg.value)
    else:raise ValueError('Require LCDM or a positive constant background tide')
    if not np.isfinite(a0+cap) or not 0<a0<=cap:
        raise ValueError('Require a positive, nondecreasing background tide')
    return a0,cap


def certify_profile(y,budget,shape,bg=None,tau=0.,outer_radii=None,
                    inner_radii=None,forcing_integral=0.,all_future=True,guard=1e-9):
    """Conditional confinement, including cumulative internal redistribution.

    forcing_integral is an explicitly supplied bound on integral epsilon(t) dt,
    with |f(t,q,v)|<=epsilon(t)|q| throughout the candidate ball. It is not
    numerically estimated here. All budgets must apply for the stated duration.
    """
    y=np.asarray(y,dtype=float);bg=bg or LCDM()
    if y.shape!=(6,) or not np.all(np.isfinite(y)):
        raise ValueError('Require a finite Cartesian six-state')
    if not np.isfinite(forcing_integral) or forcing_integral<0 or not np.isfinite(guard) or guard<=0:
        raise ValueError('Invalid force integral or strictness guard')
    if budget.tide_amplitude!=0 or budget.tide_variation!=0:
        raise ValueError('Specify external forcing only through forcing_integral')
    a0,cap=background_caps(bg,tau,budget.horizon,all_future)
    q,v=y[:3],y[3:];r=np.linalg.norm(q);speed=np.linalg.norm(v)
    dq,dv=budget.position_error,budget.velocity_error
    rlo=max(0,r-dq);rhi=r+dq
    b=np.asarray(outer_radii if outer_radii is not None else
                 np.geomspace(max(1e-8,rhi*(1+1e-8)),max(1.2,2*rhi),192),dtype=float)
    b=b[np.isfinite(b)&(b>rhi)]
    if not b.size:raise ValueError('No enclosing outer radius')
    if inner_radii is None:
        inner_radii=np.r_[0,np.geomspace(min(.01*shape.minimum_scale,.01*rlo),rlo*(1-1e-8),64)] if rlo>0 else [0.]
    a=np.asarray(inner_radii,dtype=float)
    a=a[np.isfinite(a)&(a>=0)&((a<rlo)|(a==0))]
    if not a.size:raise ValueError('No admissible inner radius')
    a=a[:,None];b=b[None,:];safe_a=np.where(a>0,a,shape.minimum_scale)
    L0=np.linalg.norm(np.cross(q,v));dL=r*dv+speed*dq+dq*dv
    Li=max(0,L0-dL);Lf=np.maximum(0,Li-forcing_integral*b*b)
    M=budget.mass_upper
    initial=(.5*(speed+dv)**2-.5*a0*rlo*rlo
             -budget.mass_initial_min*depth(rhi,b,shape.initial_scale)
             +.5*cap*b*b-Li*Li/(2*b*b))
    inner=(-M*depth(safe_a,b,shape.minimum_scale)+.5*cap*(b*b-safe_a*safe_a)
           +.5*Lf*Lf*(1/(safe_a*safe_a)-1/(b*b)))
    B=np.where(a>0,np.minimum(0,inner),0.)
    mass_work=budget.mass_loss*depth(a,b,shape.minimum_scale)
    shape_work=shape.expansion_work(a,b,M)
    x0=initial+mass_work+shape_work
    # Enclosed mass <= M gives D(r,b)<=M*(1/r-1/b), irrespective of profile.
    A=M/b
    power=np.maximum(A-x0,0)**1.5-3*M*forcing_integral/(2*np.sqrt(2))
    upper=A-np.cbrt(np.maximum(power,0))**2
    # A failed initial comparison must never become a positive candidate.
    upper=np.where(x0<B,upper,x0+forcing_integral*M/np.sqrt(2*(A-B)))
    margins=B-upper
    ia,ib=np.unravel_index(np.argmax(margins),margins.shape)
    def at(x):return float(np.broadcast_to(x,margins.shape)[ia,ib])
    return dict(certified=bool(margins[ia,ib]>guard),margin=at(margins),
                inner_radius=float(a[ia,0]),outer_radius=float(b[0,ib]),
                initial_upper=at(initial),mass_work=at(mass_work),shape_work=at(shape_work),
                future_upper=at(upper),boundary_lower=at(B),
                angular_initial_lower=float(Li),angular_future_lower=at(Lf),
                forcing_integral=float(forcing_integral),alpha_ceiling=cap,
                horizon=None if all_future else budget.horizon,all_future=bool(all_future))


def smooth_step(t,start,duration):
    """C2 transition from 0 to 1 and its first derivative."""
    x=float(np.clip((t-start)/duration,0,1))
    return x**3*(10+x*(-15+6*x)),30*x*x*(1-x)**2/duration


def integrate_profile(y0,mass,mass_prime,scale,scale_prime,bg=None,horizon=8.,
                      boundary=2.,reference_radius=1.,forcing=None,
                      rtol=2e-11,atol=2e-13,max_step=.02,method='DOP853'):
    """Cartesian challenge with independent absolute and relative work ledgers.

    Crossings of boundary only indicate that region's exit. A later escape
    conclusion requires a separate analytical tail argument.
    """
    bg=bg or LCDM();y0=np.asarray(y0,dtype=float);b=reference_radius
    if y0.shape!=(6,) or not np.all(np.isfinite(y0)) or b<=np.linalg.norm(y0[:3]) or boundary<=np.linalg.norm(y0[:3]) or horizon<=0:
        raise ValueError('Require a finite six-state, enclosing radii and positive horizon')
    def rhs(t,y):
        q=y[:3];v=y[3:6];r2=q@q;m=mass(t);dm=mass_prime(t);s=scale(t);ds=scale_prime(t)
        f=np.zeros(3) if forcing is None else forcing(t,q,v)
        h=1/np.sqrt(r2+s*s);hb=1/np.sqrt(b*b+s*s)
        w=v-np.cross(np.cross(q,v),q)/(b*b)
        return np.r_[v,-m*q*h**3+bg.alpha(t)*q+f,
                     -dm*h,m*s*ds*h**3,-.5*bg.alpha_prime(t)*r2,v@f,
                     -dm*(h-hb),m*s*ds*(h**3-hb**3),w@f]
    def stop(t,y):return np.linalg.norm(y[:3])-boundary
    stop.terminal=True;stop.direction=1
    def turn(t,y):return np.dot(y[:3],y[3:6])
    sol=solve_ivp(rhs,(0,horizon),np.r_[y0,np.zeros(7)],method=method,
                  rtol=rtol,atol=atol,max_step=max_step,events=[stop,turn],dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    ts=np.unique(np.r_[sol.t,sol.t_events[1]]);ys=sol.sol(ts)
    radii=np.linalg.norm(ys[:3],axis=0);L=np.cross(ys[:3].T,ys[3:6].T)
    energies=np.array([.5*ys[3:6,i]@ys[3:6,i]-mass(t)/np.sqrt(radii[i]**2+scale(t)**2)
                       -.5*bg.alpha(t)*radii[i]**2 for i,t in enumerate(ts)])
    G=energies-np.sum(L*L,axis=1)/(2*b*b)+np.array([mass(t)/np.sqrt(b*b+scale(t)**2) for t in ts])
    energy_error=np.max(abs(energies-energies[0]-np.sum(ys[6:10],axis=0)))
    relative_error=np.max(abs(G-G[0]-np.sum(ys[[8,10,11,12]],axis=0)))
    return dict(exited=bool(len(sol.t_events[0])),end_time=float(sol.t[-1]),
                min_radius=float(radii.min()),max_radius=float(radii.max()),
                energy_work_error=float(energy_error),relative_work_error=float(relative_error),
                angular_vector_change=float(np.max(np.linalg.norm(L-L[0],axis=1))),solution=sol)
