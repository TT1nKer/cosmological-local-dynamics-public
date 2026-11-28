"""Finite-time radial confinement with uncertain state, mass and driven tides.

Model: smooth fixed-scale Plummer excess mass m(t), fixed axial K0, bounded
symmetric D(t), monotone accelerating LCDM. These are analytical sufficient
conditions evaluated in floating point, not interval-certified numerics.
"""
from dataclasses import dataclass
from typing import Callable
import numpy as np
from scipy.integrate import solve_ivp
from .model import LCDM


@dataclass(frozen=True)
class Budget:
    horizon: float
    mass_initial_min: float
    mass_upper: float
    mass_loss: float = 0.0  # total negative variation, not merely net change
    position_error: float = 0.0  # Euclidean ball about nominal q
    velocity_error: float = 0.0  # independent Euclidean ball about nominal v
    tide_amplitude: float = 0.0  # sup ||D(t)||_2
    tide_variation: float = 0.0  # integral ||D'(t)||_2, for variation route only

    def __post_init__(self):
        values=np.array(list(self.__dict__.values()),dtype=float)
        if not np.all(np.isfinite(values)) or np.any(values<0):
            raise ValueError("All budget entries must be finite and nonnegative")
        if self.mass_initial_min<=self.mass_loss or self.mass_upper<self.mass_initial_min:
            raise ValueError("Require positive mass after worst loss and upper>=initial minimum")


def angular_envelope(r,l,kt,kz):
    """Vectorized minimum angular energy on a sphere for |Lz|>=l>=0."""
    r=np.asarray(r);l=np.asarray(l)
    if kz<=kt:return -.5*kt*r*r+.5*l*l/(r*r)
    d=kz-kt
    return np.where(l<=np.sqrt(d)*r*r,
                    -.5*kz*r*r+np.sqrt(d)*l,
                    -.5*kt*r*r+.5*l*l/(r*r))


def certify(y, scale, K0, budget, bg=None, tau=0.0, outer_radii=None,
            inner_radii=None, annulus=True, route="variation", guard=1e-9,
            full_angular=False, forcing_bound=None, force_integral=None,
            all_future=False):
    """Sufficient retention inside an outer sphere over a specified horizon.

    variation: actual energy + bounded tensor variation; mass growth cancels.
    amplitude: nominal energy + bounded forcing; requires no D' bound.
    coupled: energy minus L^2/(2b^2); retains correlated work and torque.
    coupled_barrier: also retains the radial dependence of the force bound.
    coupled_bihari: integrates that scalar work bound before taking its ceiling.
    separate: deliberately conservative absolute-energy comparison baseline.

    For the last two routes, force_integral(b) can bound integral epsilon_b dt.
    all_future uses alpha_cap=1 and requires such an all-future force integral;
    mass bounds and total negative variation then also apply for all future time.
    """
    y=np.asarray(y,dtype=float);K0=np.asarray(K0,dtype=float);bg=bg or LCDM()
    if y.shape!=(6,) or K0.shape!=(3,3) or not np.all(np.isfinite(y)):
        raise ValueError("Require finite six-state and 3x3 nominal tensor")
    if not np.array_equal(K0,np.diag([K0[0,0],K0[0,0],K0[2,2]])):
        raise ValueError("Nominal tensor must be exactly z-axisymmetric")
    if scale<=0 or guard<=0 or not isinstance(bg,LCDM) or bg.alpha(tau)<=0:
        raise ValueError("Require smooth Plummer core and accelerating LCDM")
    if route not in ("variation","amplitude","separate","coupled","coupled_barrier","coupled_bihari"):raise ValueError("Unknown route")
    if route.startswith('coupled') and (not full_angular or np.any(K0!=0)):
        raise ValueError("Coupled angular-energy comparison currently requires K0=0 and full L")
    if full_angular and not np.array_equal(K0,np.eye(3)*K0[0,0]):
        raise ValueError("Full angular momentum requires an isotropic nominal tensor")
    if forcing_bound is not None and route not in ('amplitude','coupled','coupled_barrier','coupled_bihari'):
        raise ValueError("A nonlinear force envelope requires amplitude or coupled comparison")
    if (force_integral is not None or all_future) and route not in ('coupled_barrier','coupled_bihari'):
        raise ValueError('Integrated forcing requires a radial-work comparison route')
    if all_future and force_integral is None:
        raise ValueError('An all-future result requires a finite all-future force integral')
    q,v=y[:3],y[3:];r=float(np.linalg.norm(q));speed=float(np.linalg.norm(v))
    dq,dv=budget.position_error,budget.velocity_error
    rlo=max(0,r-dq);rhi=r+dq
    if outer_radii is None:
        outer_radii=np.geomspace(max(1e-8,rhi*(1+1e-8)),max(1.2,2*rhi),256)
    b=np.asarray(outer_radii,dtype=float)
    b=b[np.isfinite(b)&(b>rhi)]
    if len(b)==0:raise ValueError("No outer sphere encloses the full position ball")
    if inner_radii is None:
        amin=min(scale*.01,rlo*.01)
        inner_radii=np.r_[0,np.geomspace(amin,rlo*(1-1e-8),64)] if rlo>0 else np.array([0.])
    a=np.asarray(inner_radii,dtype=float)
    a=a[np.isfinite(a)&(a>=0)&((a<rlo)|(a==0))]
    if not annulus or route=="separate":a=np.array([0.])
    if len(a)==0:raise ValueError("No admissible inner sphere")
    a=a[:,None];b=b[None,:]
    h=lambda radius:1/np.sqrt(radius*radius+scale*scale)
    alpha0=float(bg.alpha(tau));cap=1.0 if all_future else float(bg.alpha(tau+budget.horizon))
    kt,kz=K0[0,0],K0[2,2]
    l0=float(np.linalg.norm(np.cross(q,v))) if full_angular else abs(float(np.cross(q,v)[2]))
    lerr=float(r*dv+speed*dq+dq*dv) if full_angular else float(np.linalg.norm(q[:2])*dv+np.linalg.norm(v[:2])*dq+dq*dv)
    eps=budget.tide_amplitude if forcing_bound is None else np.asarray(forcing_bound(b))
    if np.any(~np.isfinite(eps)) or np.any(np.asarray(eps)<0):raise ValueError("Invalid forcing envelope")
    impulse=eps*budget.horizon if force_integral is None else np.asarray(force_integral(b))
    if np.any(~np.isfinite(impulse)) or np.any(np.asarray(impulse)<0):raise ValueError('Invalid integrated force envelope')
    lmin=np.maximum(0,l0-lerr-impulse*b*b)
    nominal_quad=-.5*float(q@K0@q)
    quad_error=float(np.linalg.norm(K0,ord=2))*(r*dq+.5*dq*dq)
    common=.5*(speed+dv)**2-.5*alpha0*rlo*rlo+nominal_quad+quad_error
    initial=common-budget.mass_initial_min*(h(rhi)-h(b))+.5*cap*b*b
    outer=angular_envelope(b,lmin,kt,kz)
    safe_a=np.where(a>0,a,scale)
    inner=(-budget.mass_upper*(h(safe_a)-h(b))+.5*cap*(b*b-safe_a*safe_a)
           +angular_envelope(safe_a,lmin,kt,kz))
    inner=np.where(a>0,inner,np.inf)
    loss_work=budget.mass_loss*(h(a)-h(b))
    if route=="variation":
        initial=initial+.5*budget.tide_amplitude*rhi*rhi
        tensor_work=.5*b*b*budget.tide_variation
        outer=outer-.5*budget.tide_amplitude*b*b
        inner=np.where(a>0,inner-.5*budget.tide_amplitude*a*a,np.inf)
        upper=initial+loss_work+tensor_work
    elif route in ("amplitude","coupled","coupled_barrier","coupled_bihari"):
        if route.startswith('coupled'):
            initial=initial-max(0,l0-lerr)**2/(2*b*b)
            outer=np.zeros_like(b)
            inner=(-budget.mass_upper*(h(safe_a)-h(b))+.5*cap*(b*b-safe_a*safe_a)
                   +.5*lmin*lmin*(1/(safe_a*safe_a)-1/(b*b)))
            inner=np.where(a>0,inner,np.inf)
        # Let C bound negative nominal potential relative to the outer sphere.
        # With remaining loss budget included, sqrt(F+C+remaining) grows no
        # faster than epsilon*b/sqrt(2), independently of forcing frequency.
        if route in ('coupled_barrier','coupled_bihari'):
            # Before G reaches B<=0, r^2 K_weighted <= m*r-(m*h(b)-B)*r^2
            # <= m^2/[4*(m*h(b)-B)]. This pairs large central speeds with
            # the correspondingly small force rather than using eps*b there.
            threshold=np.minimum(outer,inner)
            work=impulse*budget.mass_upper/np.sqrt(2*(budget.mass_upper*h(b)-threshold))
            upper=initial+loss_work+work
            if route=='coupled_bihari':
                # Classical nonlinear scalar comparison: X=G+remaining loss,
                # X' <= eps*M/sqrt(2*(A-X)). Integrate before replacing X by B.
                # Outside X0<B the condition cannot succeed; retain the old
                # nonpositive margin without evaluating an invalid power.
                A=budget.mass_upper*h(b);x0=initial+loss_work
                gap=np.maximum(A-x0,0)
                power=gap*np.sqrt(gap)-3*budget.mass_upper*impulse/(2*np.sqrt(2))
                refined=A-np.cbrt(np.maximum(power,0))**2
                upper=np.where(x0<threshold,refined,upper)
        else:
            C=budget.mass_upper*(h(a)-h(b))+.5*max(0,kt,kz)*b*b
            z0=initial+C+loss_work
            if np.min(z0)<-1e-10:raise RuntimeError("Inconsistent kinetic upper bound")
            upper=(np.sqrt(np.maximum(0,z0))+eps*b*budget.horizon/np.sqrt(2))**2-C
        tensor_work=upper-initial-loss_work
    else:
        # Absolute energy and boundary are bounded separately. Correlated mass
        # growth is lost; included only to quantify this avoidable conservatism.
        initial=common-budget.mass_initial_min*h(rhi)+.5*budget.tide_amplitude*rhi*rhi
        outer=(-budget.mass_upper*h(b)-.5*cap*b*b+outer
               -.5*budget.tide_amplitude*b*b)
        inner=np.full_like(outer,np.inf)
        loss_work=np.full_like(b,budget.mass_loss/scale)
        tensor_work=.5*b*b*budget.tide_variation
        upper=initial+loss_work+tensor_work
    margin=np.minimum(outer,inner)-upper
    ia,ib=np.unravel_index(np.argmax(margin),margin.shape)
    def at(value):return float(np.broadcast_to(value,margin.shape)[ia,ib])
    return dict(certified=bool(margin[ia,ib]>guard),margin=float(margin[ia,ib]),
                inner_radius=float(a[ia,0]),outer_radius=float(b[0,ib]),route=route,
                horizon=None if all_future else budget.horizon,initial_upper=at(initial),future_upper=at(upper),
                loss_work=at(loss_work),tensor_work=at(tensor_work),
                boundary_lower=at(np.minimum(outer,inner)),lz_initial_lower=max(0,l0-lerr),
                lz_future_lower=float(lmin[0,ib]),alpha_ceiling=cap,
                angular_mode='full_L' if full_angular else 'axial_Lz',
                forcing_amplitude=at(eps),forcing_integral=at(impulse),all_future=bool(all_future),
                integrated_forcing=force_integral is not None)


@dataclass
class History:
    mass: Callable
    mass_prime: Callable
    tensor: Callable
    tensor_prime: Callable


def driven_energy(y,scale,bg,history,t):
    q=y[:3];v=y[3:6];r2=np.dot(q,q)
    return (.5*np.dot(v,v)-history.mass(t)/np.sqrt(r2+scale*scale)
            -.5*bg.alpha(t)*r2-.5*q@history.tensor(t)@q)


def integrate_driven(y0,scale,history,bg=None,horizon=2,boundary=1,
                     rtol=2e-10,atol=2e-12,max_step=.025,method="DOP853"):
    """Integrate actual dynamics, three work terms, and integrated axial torque.

    A boundary event means leaving this specified sphere, not asymptotic escape.
    Turning-point events are used to inspect radial extrema, not coarse samples.
    """
    bg=bg or LCDM();y0=np.asarray(y0,dtype=float)
    if scale<=0 or boundary<=np.linalg.norm(y0[:3]) or horizon<=0:
        raise ValueError("Require smooth core and positive horizon/enclosing boundary")
    def rhs(t,y):
        q=y[:3];v=y[3:6];r2=np.dot(q,q);K=history.tensor(t)
        acc=-history.mass(t)*q/(r2+scale*scale)**1.5+bg.alpha(t)*q+K@q
        wm=-history.mass_prime(t)/np.sqrt(r2+scale*scale)
        wc=-.5*bg.alpha_prime(t)*r2
        wt=-.5*q@history.tensor_prime(t)@q
        return np.r_[v,acc,wm,wc,wt,np.cross(q,K@q)[2]]
    def exit_sphere(t,y):return np.linalg.norm(y[:3])-boundary
    def turn(t,y):return np.dot(y[:3],y[3:6])
    exit_sphere.direction=1;exit_sphere.terminal=True
    sol=solve_ivp(rhs,(0,horizon),np.r_[y0,np.zeros(4)],method=method,
                  rtol=rtol,atol=atol,max_step=max_step,events=[exit_sphere,turn],dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    energy=np.array([driven_energy(sol.y[:,i],scale,bg,history,t) for i,t in enumerate(sol.t)])
    workerr=float(np.max(abs(energy-energy[0]-np.sum(sol.y[6:9],axis=0))))
    lz=np.cross(sol.y[:3].T,sol.y[3:6].T)[:,2]
    torqueerr=float(np.max(abs(lz-lz[0]-sol.y[9])))
    times=np.unique(np.r_[sol.t,sol.t_events[1]])
    radii=np.linalg.norm(sol.sol(times)[:3],axis=0)
    return dict(exited=bool(len(sol.t_events[0])),end_time=float(sol.t[-1]),
                min_radius=float(radii.min()),max_radius=float(radii.max()),
                energy_work_error=workerr,torque_error=torqueerr,solution=sol)


def sample_plummer_shell(n,scale=.05,mass=1,rmin=.25,rmax=.8,seed=20261107):
    """Conditional isolated Plummer DF. It is not an equilibrium in added tides."""
    if not (n>0 and scale>0 and mass>0 and 0<rmin<rmax):raise ValueError("Invalid sampler inputs")
    rng=np.random.default_rng(seed)
    F=lambda r:r**3/(r*r+scale*scale)**1.5
    u=rng.uniform(F(rmin),F(rmax),n)
    r=scale/np.sqrt(u**(-2/3)-1)
    direction=rng.normal(size=(n,3));direction/=np.linalg.norm(direction,axis=1)[:,None]
    vdir=rng.normal(size=(n,3));vdir/=np.linalg.norm(vdir,axis=1)[:,None]
    x=rng.beta(1.5,4.5,n)  # x=(v/v_escape)^2; p(x) proportional x^.5 (1-x)^3.5
    speed=np.sqrt(2*mass/np.sqrt(r*r+scale*scale)*x)
    return np.c_[r[:,None]*direction,speed[:,None]*vdir]


def pumping_tensor(q,v,amplitude):
    """Trace-free symmetric bounded disturbance injecting positive nominal work.

    It is a mathematical stress test, not a model of an independent neighbour.
    Along its resulting trajectory it defines one admissible time history.
    """
    r=np.linalg.norm(q);speed=np.linalg.norm(v)
    if r==0 or speed==0:return np.zeros((3,3))
    u=q/r;w=v/speed;c=float(u@w)
    S=np.outer(u,w)+np.outer(w,u)-(2*c/3)*np.eye(3)
    return amplitude*S/(1+abs(c)/3)


def integrate_forced(y0,scale,K0,mass,mass_prime,forcing,bg=None,horizon=1,
                     boundary=1,rtol=2e-10,atol=2e-12,max_step=.025,method="DOP853"):
    """Independent nominal-energy integration, including state-dependent forcing.

    Unlike integrate_driven, this records v.D.q work and needs no D' expression.
    """
    bg=bg or LCDM();y0=np.asarray(y0,dtype=float)
    def rhs(t,y):
        q=y[:3];v=y[3:6];r2=q@q;disturbance=np.asarray(forcing(t,q,v))
        force=disturbance@q if disturbance.shape==(3,3) else disturbance
        if force.shape!=(3,):raise ValueError('Forcing must return a vector or tensor')
        acceleration=-mass(t)*q/(r2+scale*scale)**1.5+bg.alpha(t)*q+K0@q+force
        return np.r_[v,acceleration,-mass_prime(t)/np.sqrt(r2+scale*scale),
                      -.5*bg.alpha_prime(t)*r2,v@force,np.cross(q,K0@q+force)[2]]
    def boundary_event(t,y):return np.linalg.norm(y[:3])-boundary
    def turn(t,y):return np.dot(y[:3],y[3:6])
    boundary_event.terminal=True;boundary_event.direction=1
    sol=solve_ivp(rhs,(0,horizon),np.r_[y0,np.zeros(4)],method=method,
                  rtol=rtol,atol=atol,max_step=max_step,events=[boundary_event,turn],dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    def energy(t,y):
        q=y[:3];v=y[3:6];r2=q@q
        return .5*v@v-mass(t)/np.sqrt(r2+scale*scale)-.5*bg.alpha(t)*r2-.5*q@K0@q
    en=np.array([energy(t,sol.y[:,i]) for i,t in enumerate(sol.t)])
    lz=np.cross(sol.y[:3].T,sol.y[3:6].T)[:,2]
    times=np.unique(np.r_[sol.t,sol.t_events[1]])
    radii=np.linalg.norm(sol.sol(times)[:3],axis=0)
    return dict(exited=bool(len(sol.t_events[0])),end_time=float(sol.t[-1]),
                min_radius=float(radii.min()),max_radius=float(radii.max()),
                energy_work_error=float(np.max(abs(en-en[0]-np.sum(sol.y[6:9],axis=0)))),
                torque_error=float(np.max(abs(lz-lz[0]-sol.y[9]))),
                forcing_work=float(sol.y[8,-1]),solution=sol)
