"""3D fixed-halo + constant symmetric tide + monotone LCDM acceleration.

K is the external acceleration tensor in units H_Lambda**2, in a fixed inertial
frame. No rotating-frame/Coriolis terms. The tensor approximation is a controlled
local model, not a globally self-consistent nearby-halo evolution.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from .model import LCDM
from .extended import SphericalPotential


def energy3(y, alpha, profile, K):
    y=np.asarray(y);rvec=y[:3];vel=y[3:6]
    r=np.linalg.norm(rvec,axis=0)
    return .5*np.sum(vel*vel,axis=0)+profile.phi(r)-.5*alpha*r*r-.5*np.einsum('i...,ij,j...->...',rvec,K,rvec)


def angular_momentum(y):
    y=np.asarray(y)
    return np.cross(y[:3],y[3:6],axisa=0,axisb=0,axisc=0)


def axis_envelope(radius, lz, transverse, axial):
    """Minimum angular/centrifugal potential on a sphere at fixed Lz.

    Returns min_s [-.5*k_z*r^2+.5*(k_z-k_t)*r^2*s+Lz^2/(2*r^2*s)],
    0<=s=sin(theta)^2<=1. The alpha and halo terms are not included.
    """
    radius=np.asarray(radius)
    delta=axial-transverse
    if delta<=0:
        return -.5*transverse*radius**2+lz*lz/(2*radius**2)
    if lz==0:
        return -.5*axial*radius**2
    sstar=np.minimum(1.0,abs(lz)/(np.sqrt(delta)*radius**2))
    return -.5*axial*radius**2+.5*delta*radius**2*sstar+lz*lz/(2*radius**2*sstar)


def barrier_candidates(profile, K, y0, symmetry=True):
    """Finite forbidden spheres, independent of simulation horizon.

    Any returned sphere gives a sufficient condition; finding every maximum
    is unnecessary for validity. Missing one only reduces coverage.
    """
    eigen=np.linalg.eigvalsh(K);lz=float(angular_momentum(y0)[2])
    exact_axis=np.array_equal(K,np.diag([K[0,0],K[0,0],K[2,2]]))
    exact_isotropic=np.array_equal(K,np.eye(3)*K[0,0])
    if symmetry and exact_isotropic:
        j=float(np.sum(angular_momentum(y0)**2))
        if j>0:
            roots=profile.extrema(j,1+K[0,0])
            if roots:
                b=roots[1]
                return [(b,float(profile.effective(b,j,1+K[0,0])))],"full_L"
            return [],"full_L"
    if symmetry and exact_axis:
        envelope=lambda r:profile.phi(r)-.5*r*r+axis_envelope(r,lz,K[0,0],K[2,2])
        mode="axial_Lz"
    else:
        envelope=lambda r:profile.phi(r)-.5*(1+eigen[-1])*r*r
        mode="energy_only"
    # All chosen models have a decaying force/r. The upper endpoint is beyond
    # their force-balance radius for the least outward limiting eigenvalue.
    upper=3*(profile.mass/(1+eigen[0]))**(1/3)
    grid=np.geomspace(1e-5*min(1,profile.mass**(1/3)),upper,360)
    values=envelope(grid);candidates=[]
    for i in range(1,len(grid)-1):
        if values[i]>=values[i-1] and values[i]>=values[i+1]:
            opt=minimize_scalar(lambda r:-envelope(r),bounds=(grid[i-1],grid[i+1]),
                                method="bounded",options={"xatol":1e-12})
            b=float(opt.x);candidates.append((b,float(envelope(b))))
    return candidates,mode


@dataclass
class TideRun:
    outcome: str
    reason: str
    time: float
    mode: str
    initial_energy: float
    final_energy: float
    work_error: float
    lz_error: float
    nfev: int
    barrier_radius: float | None
    barrier_energy: float | None
    solution: object


def integrate_tides(y0, profile=None, K=None, bg=None, t_end=30,
                    rtol=2e-10, atol=2e-12, max_step=.1,
                    symmetry=True, stop_on_certificate=True, guard=1e-9,
                    plotting_radius=2.5):
    profile=profile or SphericalPotential("plummer",.05)
    bg=bg or LCDM();K=np.zeros((3,3)) if K is None else np.asarray(K,dtype=float)
    y0=np.asarray(y0,dtype=float)
    if y0.shape!=(6,) or K.shape!=(3,3) or not np.array_equal(K,K.T):
        raise ValueError("Require six-dimensional state and exactly symmetric 3x3 K")
    if not isinstance(bg,LCDM) or bg.alpha(0)<=0 or np.linalg.eigvalsh(K)[0]<=-1:
        raise ValueError("Require accelerating LCDM and late outward acceleration in every eigen-direction")
    if np.linalg.norm(y0[:3])==0 or guard<=0:
        raise ValueError("Initial radius and guard must be positive")
    barriers,mode=barrier_candidates(profile,K,y0,symmetry)
    # A forbidden outer sphere alone cannot exclude collision with a singular
    # centre. Demand a smooth core or an exactly conserved centrifugal barrier.
    L0=angular_momentum(y0)
    regular_interior=(profile.kind=="plummer" and profile.scale>0) or (
        mode=="full_L" and np.dot(L0,L0)>0) or (mode=="axial_Lz" and L0[2]!=0)
    kmin=float(np.linalg.eigvalsh(K)[0])
    e0=float(energy3(y0,bg.alpha(0),profile,K))

    def bound(t,y):
        if not barriers or not regular_interior:return -1.0
        e=energy3(y,bg.alpha(t),profile,K);r=np.linalg.norm(y[:3])
        return max(min(b-r,B-e) for b,B in barriers)-guard

    def escape(t,y):
        r=np.linalg.norm(y[:3]);vr=np.dot(y[:3],y[3:6])/r
        beta=float(bg.alpha(t))+kmin
        # g(r)/r is strictly decreasing for the supported profiles.
        return min(beta,beta*r-profile.g(r),vr)-guard

    def rhs(t,y):
        p=y[:3];v=y[3:6];r=np.linalg.norm(p)
        if r==0:
            if profile.kind!="plummer" or profile.scale==0:raise ValueError("Singular centre")
            gravity=np.zeros(3)
        else:gravity=-profile.g(r)*p/r
        acc=gravity+bg.alpha(t)*p+K@p
        return np.r_[v,acc,-.5*bg.alpha_prime(t)*r*r]

    def outer_stop(t,y):return np.linalg.norm(y[:3])-plotting_radius
    def central_stop(t,y):return np.linalg.norm(y[:3])-1e-5
    outer_stop.direction=1;central_stop.direction=-1
    outer_stop.terminal=central_stop.terminal=True
    bound.direction=escape.direction=1
    bound.terminal=escape.terminal=stop_on_certificate

    initial="bound" if bound(0,y0)>0 else "escape" if escape(0,y0)>0 else None
    if initial and stop_on_certificate:
        return TideRun(initial,"initial_sufficient_condition",0,mode,e0,e0,0,0,0,
                       barriers[0][0] if barriers else None,
                       barriers[0][1] if barriers else None,None)
    events=[bound,escape,outer_stop]
    # A smooth Plummer core needs no artificial close-approach interruption.
    use_central=profile.kind!="plummer" or profile.scale==0
    if use_central:events.append(central_stop)
    sol=solve_ivp(rhs,(0,t_end),np.r_[y0,0],method="DOP853",rtol=rtol,atol=atol,
                  max_step=max_step,events=events,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    t=float(sol.t[-1]);energy=energy3(sol.y,bg.alpha(sol.t),profile,K)
    if (initial=="bound" or len(sol.t_events[0])) and (initial=="escape" or len(sol.t_events[1])):
        raise RuntimeError("Incompatible confinement and escape conditions: investigate numerical error")
    if len(sol.t_events[0]) or initial=="bound":outcome="bound";reason="forbidden_sphere"
    elif len(sol.t_events[1]) or initial=="escape":outcome="escape";reason="outward_radial_comparison"
    elif bound(t,sol.y[:,-1])>0:outcome="bound";reason="final_forbidden_sphere"
    elif escape(t,sol.y[:,-1])>0:outcome="escape";reason="final_outward_comparison"
    elif use_central and len(sol.t_events[3]):outcome="unresolved";reason="singular_close_approach"
    else:outcome="unresolved";reason="finite_horizon"
    lz=angular_momentum(sol.y)[2]
    return TideRun(outcome,reason,t,mode,e0,float(energy[-1]),
                   float(np.max(np.abs(energy-e0-sol.y[6]))),float(np.max(np.abs(lz-lz[0]))),
                   sol.nfev,barriers[0][0] if barriers else None,
                   barriers[0][1] if barriers else None,sol)


def initial_state(radius=.49, radial_speed=.05, j=.46, inclination=0.0, azimuth=0.0):
    """Launch from z=0, tilt tangential velocity out of the equatorial plane."""
    er=np.array([np.cos(azimuth),np.sin(azimuth),0.])
    et=np.array([-np.sin(azimuth)*np.cos(inclination),
                 np.cos(azimuth)*np.cos(inclination),np.sin(inclination)])
    return np.r_[radius*er,radial_speed*er+np.sqrt(j)/radius*et]


def finite_horizon_certificate(y, profile, nominal_K, uncertainty, horizon,
                               bg=None, tau=0.0, guard=1e-9, radii=None):
    """Confinement for every CONSTANT K=nominal_K+D with ||D||_2<=uncertainty.

    Conditional on the supplied current state, not on a guessed shared past.
    The nominal tensor must be exactly z-axisymmetric. A smooth Plummer core
    ensures continuation; the return is an ordinary floating-point evaluation
    of a mathematically sufficient comparison, not validated interval numerics.
    """
    y=np.asarray(y,dtype=float);nominal_K=np.asarray(nominal_K,dtype=float)
    bg=bg or LCDM()
    if (y.shape!=(6,) or nominal_K.shape!=(3,3) or
        not np.array_equal(nominal_K,np.diag([nominal_K[0,0],nominal_K[0,0],nominal_K[2,2]]))):
        raise ValueError("Require six-dimensional state and exactly axial nominal K")
    if (profile.kind!="plummer" or profile.scale<=0 or uncertainty<0 or
        horizon<0 or guard<=0 or not isinstance(bg,LCDM) or bg.alpha(tau)<=0):
        raise ValueError("Require smooth Plummer core, nonnegative uncertainty/horizon, accelerating LCDM")
    r=float(np.linalg.norm(y[:3]));lz=abs(float(angular_momentum(y)[2]))
    if r<=0:raise ValueError("Require positive initial radius")
    if radii is None:
        # Search quality controls coverage only. Every individual sphere is valid.
        radii=np.geomspace(r*(1+1e-8),max(3*profile.mass**(1/3),2*r),512)
    radii=np.asarray(radii,dtype=float)
    radii=radii[np.isfinite(radii)&(radii>r)]
    if len(radii)==0:raise ValueError("Need at least one sphere outside the state")
    energy_upper=float(energy3(y,bg.alpha(tau),profile,nominal_K)+.5*uncertainty*r*r)
    lmin=np.maximum(0,lz-uncertainty*radii*radii*horizon)
    barrier=profile.phi(radii)-.5*(1+uncertainty)*radii*radii+np.array([
        axis_envelope(b,l,nominal_K[0,0],nominal_K[2,2]) for b,l in zip(radii,lmin)])
    index=int(np.argmax(barrier-energy_upper));margin=float(barrier[index]-energy_upper)
    return dict(certified=bool(margin>guard),margin=margin,radius=float(radii[index]),
                barrier=float(barrier[index]),energy_upper=energy_upper,
                angular_momentum_lower_bound=float(lmin[index]),horizon=float(horizon),
                uncertainty=float(uncertainty))
