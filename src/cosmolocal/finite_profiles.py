"""Finite transport-energy diagnostics for a truncated homologous Plummer law.

This profile satisfies mass continuity and its own instantaneous Poisson
equation. A prescribed scale history need not satisfy the collisionless
momentum equation: passing an energy floor is necessary, not sufficient.
"""
from dataclasses import dataclass
from functools import cached_property
from types import SimpleNamespace
import numpy as np
from scipy.integrate import quad,solve_ivp
from .model import LCDM


def plummer_inertia_integral(kappa):
    """Integral_0^kappa x^4/(1+x^2)^(5/2) dx; diverges logarithmically."""
    if not np.isfinite(kappa) or kappa<=0:raise ValueError('Require finite positive cutoff')
    z=kappa/np.sqrt(1+kappa*kappa)
    return np.arcsinh(kappa)-z-z**3/3


@dataclass(frozen=True)
class TruncatedPlummer:
    amplitude: float = 1.
    cutoff_ratio: float = 20.

    def __post_init__(self):
        if not all(np.isfinite(x) and x>0 for x in (self.amplitude,self.cutoff_ratio)):
            raise ValueError('Require finite positive amplitude and cutoff')

    @property
    def total_mass(self):
        k=self.cutoff_ratio
        return self.amplitude*(k/np.sqrt(1+k*k))**3

    @cached_property
    def inertia_coefficient(self):
        return 3*self.amplitude*plummer_inertia_integral(self.cutoff_ratio)

    @cached_property
    def gravity_coefficient(self):
        value=quad(lambda x:x**4/(1+x*x)**4,0,self.cutoff_ratio,epsabs=2e-14,epsrel=2e-14)[0]
        return 3*self.amplitude**2*value

    def enclosed_mass(self,r,scale):
        r=np.asarray(r)
        return np.minimum(self.total_mass,self.amplitude*r**3/(r*r+scale*scale)**1.5)

    def potential(self,r,scale):
        r=np.asarray(r);inside=r<=self.cutoff_ratio*scale
        central=-self.amplitude/np.sqrt(r*r+scale*scale)+self.amplitude/(scale*(1+self.cutoff_ratio**2)**1.5)
        return np.where(inside,central,-self.total_mass/np.maximum(r,np.finfo(float).tiny))

    def scale_derivative(self,r,scale):
        r=np.asarray(r)
        inside=self.amplitude*scale/(r*r+scale*scale)**1.5-self.amplitude/(scale*scale*(1+self.cutoff_ratio**2)**1.5)
        return np.where(r<self.cutoff_ratio*scale,inside,0.)

    def inertia(self,scale):return self.inertia_coefficient*scale*scale
    def gravitational_energy(self,scale):return -self.gravity_coefficient/scale
    def bulk_kinetic_floor(self,scale_rate):return .5*self.inertia_coefficient*scale_rate*scale_rate

    def minimum_quintic_duration(self,initial_scale,final_scale,energy_fraction):
        if not 0<initial_scale<final_scale or not np.isfinite(energy_fraction) or energy_fraction<=0:
            raise ValueError('Require expansion and positive energy fraction')
        # max S'(u)=15/8 for S(u)=10u^3-15u^4+6u^5.
        return (15/8)*(final_scale-initial_scale)*np.sqrt(
            .5*self.inertia_coefficient/(energy_fraction*abs(self.gravitational_energy(initial_scale))))


def integrate_truncated(r0,vr0,j,profile,scale_history,bg=None,horizon=8.,
                        method='DOP853',rtol=2e-11,atol=2e-13,max_step=.02,breakpoints=()):
    """Radial characteristic plus independently accumulated potential work."""
    if r0<=0 or j<=0 or horizon<=0:raise ValueError('Require positive radius, L squared, and duration')
    bg=bg or LCDM()
    def rhs(t,z):
        r,v=z[:2];s,ds=scale_history(t)
        return [v,j/r**3-profile.enclosed_mass(r,s)/r**2+bg.alpha(t)*r,
                profile.scale_derivative(r,s)*ds,-.5*bg.alpha_prime(t)*r*r]
    def stop(t,z):return z[0]-2.
    stop.terminal=True;stop.direction=1
    # Explicit ramp boundaries prevent a short episode from falling between
    # adaptive-step samples. Each declared segment gets at least 12 steps.
    edges=sorted(set([0.,horizon]+[float(t) for t in breakpoints if 0<t<horizon]))
    parts=[];initial=[r0,vr0,0.,0.]
    for left,right in zip(edges[:-1],edges[1:]):
        part=solve_ivp(rhs,(left,right),initial,method=method,rtol=rtol,atol=atol,
                       max_step=min(max_step,(right-left)/12),events=stop,dense_output=True)
        if not part.success:raise RuntimeError(part.message)
        parts.append(part);initial=part.y[:,-1]
        if len(part.t_events[0]):break
    def dense(ts):
        ts=np.asarray(ts);flat=ts.reshape(-1);out=np.empty((4,len(flat)))
        indices=np.searchsorted([p.t[-1] for p in parts],flat,side='left')
        for k,p in enumerate(parts):
            mask=indices==k
            if np.any(mask):out[:,mask]=p.sol(flat[mask])
        if np.any(indices>=len(parts)):raise ValueError('Requested time after integration end')
        return out.reshape((4,)+ts.shape)
    sol=SimpleNamespace(t=np.concatenate([p.t if k==0 else p.t[1:] for k,p in enumerate(parts)]),
                        y=np.concatenate([p.y if k==0 else p.y[:,1:] for k,p in enumerate(parts)],axis=1),
                        t_events=[np.concatenate([p.t_events[0] for p in parts])],sol=dense)
    energy=np.array([.5*sol.y[1,k]**2+j/(2*sol.y[0,k]**2)+profile.potential(sol.y[0,k],scale_history(t)[0])
                     -.5*bg.alpha(t)*sol.y[0,k]**2 for k,t in enumerate(sol.t)])
    residual=np.max(abs(energy-energy[0]-np.sum(sol.y[2:4],axis=0)))
    return dict(exited=bool(len(sol.t_events[0])),end_time=float(sol.t[-1]),
                energy_work_error=float(residual),solution=sol)
