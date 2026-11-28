"""Independent spherical mean-field particle experiment (not interval validated).

Represent each particle by a planar characteristic; its mass represents the
uniform angular shell. Radial mass deposition, self-gravity, and trajectories
are recomputed together. A mesh source uses nonnegative constant-density
radial cells; the alternative rank source is a discrete spherical-shell model.
"""
from dataclasses import dataclass
import numpy as np
from scipy.special import betaincinv
from scipy.stats import qmc
from .model import ConstantTide


def kurth_radial_sample(power,seed=7103,R0=.4,U0=0.,C=.3744,kick=0.):
    """Sobol quadrature of the exact reduced Kurth probability measure.

    The nonhomologous kick is a canonical radial velocity translation.
    Its continuum first-order contribution to <q.v> vanishes because
    <X^4>-(5/7)<X^2>=3/7-(5/7)(3/5)=0.
    """
    u=qmc.Sobol(3,scramble=True,seed=seed).random_base2(power)
    x=np.cbrt(u[:,0]);w=np.sqrt(betaincinv(1.5,.5,u[:,1]));mu=2*u[:,2]-1
    vr=w*mu*np.sqrt(1-x*x);vt=w*np.sqrt(1-mu*mu)
    vr+=kick*x*(x*x-5/7)
    q=np.column_stack((R0*x,np.zeros(len(x))))
    v=np.column_stack((U0*x+np.sqrt(C)/R0*vr,np.sqrt(C)/R0*vt))
    return q,v,np.full(len(x),1/len(x))


def ranked_enclosed_mass(r,weights):
    order=np.argsort(r);rs=r[order];ws=weights[order]
    mid=np.cumsum(ws)-.5*ws
    # Coincident shells share the same average interior/exterior field.
    if np.any(np.diff(rs)==0):
        _,first,counts=np.unique(rs,return_index=True,return_counts=True)
        group=np.add.reduceat(ws,first);mid=np.repeat(np.cumsum(group)-.5*group,counts)
    out=np.empty_like(r);out[order]=mid
    return out


@dataclass
class RadialMassMesh:
    dr: float
    cells: np.ndarray

    @classmethod
    def deposit(cls,r,weights,dr):
        if dr<=0 or np.any(r<0) or np.any(weights<0):raise ValueError('Invalid radial mass data')
        # CIC mass deposition to cell centres; centre reflection conserves mass.
        location=np.maximum(r/dr-.5,0);left=np.floor(location).astype(int);fraction=location-left
        n=int(left.max())+2
        mass=np.bincount(left,weights=weights*(1-fraction),minlength=n)
        mass+=np.bincount(left+1,weights=weights*fraction,minlength=n)
        return cls(dr,mass)

    def enclosed(self,r):
        r=np.asarray(r);cell=np.floor(r/self.dr).astype(int);valid=cell<len(self.cells)
        cell=np.minimum(cell,len(self.cells)-1);before=np.r_[0,np.cumsum(self.cells)]
        lo=cell*self.dr;hi=lo+self.dr
        fraction=np.clip((r**3-lo**3)/(hi**3-lo**3),0,1)
        return np.where(valid,before[cell]+self.cells[cell]*fraction,before[-1])

    def gravitational_energy(self):
        # Exact integral -int M(r)/r dM(r) for this constant-density cell field.
        lo=np.arange(len(self.cells))*self.dr;hi=lo+self.dr
        B=self.cells/(hi**3-lo**3);A=np.r_[0,np.cumsum(self.cells)[:-1]]-B*lo**3
        return float(-np.sum(1.5*A*B*(hi**2-lo**2)+.6*B*B*(hi**5-lo**5)))

    def potential(self,r):
        """Shell-theorem potential with zero at infinity, including r=0."""
        r=np.asarray(r);lo=np.arange(len(self.cells))*self.dr;hi=lo+self.dr
        B=self.cells/(hi**3-lo**3);shell=1.5*B*(hi**2-lo**2)
        outside=np.r_[np.cumsum(shell[::-1])[::-1],0]
        idx=np.minimum(np.floor(r/self.dr).astype(int),len(self.cells)-1)
        central=-self.enclosed(r)/np.maximum(r,1e-300)-1.5*B[idx]*(hi[idx]**2-r*r)-outside[idx+1]
        return np.where(r<hi[-1],central,-self.cells.sum()/np.maximum(r,1e-300))


def field_acceleration(q,weights,alpha,dr=None):
    r=np.linalg.norm(q,axis=1)
    if np.any(r==0):raise ValueError('Exactly central particle requires an explicit regular limit')
    source=RadialMassMesh.deposit(r,weights,dr) if dr is not None else None
    enclosed=source.enclosed(r) if source is not None else ranked_enclosed_mass(r,weights)
    return (alpha-enclosed/r**3)[:,None]*q,source


def evolve_spherical(q0,v0,weights,horizon,dt,bg=None,dr=.002,sample_every=20,reference=None,observer=None):
    """Kick-drift-kick evolution with fresh self-gravity at each force call.

    Reference, if supplied, maps time to (R,Rdot,C) and is diagnostic only.
    No analytic Kurth density or scale is used to compute the evolving force.
    """
    bg=bg or ConstantTide(1);q=np.array(q0,copy=True);v=np.array(v0,copy=True)
    weights=np.asarray(weights);M=weights.sum();j0=q[:,0]*v[:,1]-q[:,1]*v[:,0]
    steps=int(np.ceil(horizon/dt));dt=horizon/steps
    a,source=field_acceleration(q,weights,bg.alpha(0),dr);history=[];work=0.
    Iprevious=np.sum(weights*np.sum(q*q,axis=1));fprevious=-.5*bg.alpha_prime(0)*Iprevious
    def record(t):
        r2=np.sum(q*q,axis=1);r=np.sqrt(r2);v2=np.sum(v*v,axis=1);qv=np.sum(q*v,axis=1)
        I=float(weights@r2);RI=np.sqrt(5*I/(3*M));UI=5*(weights@qv)/(3*M*RI)
        W=source.gravitational_energy() if source is not None else -np.sum(weights*ranked_enclosed_mass(r,weights)/r)
        E=.5*(weights@v2)+W-.5*bg.alpha(t)*I
        order=np.argsort(r);cum=np.cumsum(weights[order])/M
        quantiles=np.interp([.5,.9,.99,.999],cum,r[order])
        row=dict(time=float(t),moment_scale=float(RI),moment_rate=float(UI),inertia=I,
                 gravitational_energy=float(W),total_energy=float(E),external_work=float(work),
                 max_radius=float(r.max()),r50=float(quantiles[0]),r90=float(quantiles[1]),
                 r99=float(quantiles[2]),r999=float(quantiles[3]),mass_outside_2=float(weights[r>2].sum()),
                 max_angular_momentum_error=float(np.max(abs(q[:,0]*v[:,1]-q[:,1]*v[:,0]-j0))))
        if reference is not None:
            R,U,C=reference(t);S=r2/R**2+(R*R*v2-2*R*U*qv+U*U*r2)/C;ln=j0*j0/C
            amp2=.5*(S+np.sqrt(np.maximum(S*S-4*ln,0)))
            target=np.minimum((r[order]/R)**3,1)
            discrepancy=max(np.max(abs(cum-target)),np.max(abs(cum-weights[order]/M-target)))
            row.update(reference_scale=float(R),scale_error=float(RI-R),cdf_error=float(discrepancy),
                       support_outside_reference=float(weights[r>R].sum()),
                       scaled_invariant_violation_mass=float(weights[amp2>=1].sum()),
                       scaled_invariant_mean=float(weights@S),scaled_invariant_max=float(S.max()))
        history.append(row)
    record(0.)
    if observer is not None:observer(0.,q,v,source)
    for k in range(steps):
        t=(k+1)*dt
        v+=.5*dt*a;q+=dt*v
        a,source=field_acceleration(q,weights,bg.alpha(t),dr);v+=.5*dt*a
        Icur=np.sum(weights*np.sum(q*q,axis=1));fcur=-.5*bg.alpha_prime(t)*Icur
        work+=.5*dt*(fprevious+fcur);fprevious=fcur
        if observer is not None:observer(t,q,v,source)
        if (k+1)%sample_every==0 or k+1==steps:record(t)
    E0=history[0]['total_energy']
    summary=dict(particles=len(q),steps=steps,dt=dt,dr=dr,mass=float(M),horizon=horizon,
                 max_energy_work_error=max(abs(x['total_energy']-E0-x['external_work']) for x in history),
                 max_angular_momentum_error=max(x['max_angular_momentum_error'] for x in history),
                 largest_radius=max(x['max_radius'] for x in history),final=history[-1])
    if reference is not None:summary.update(max_scale_error=max(abs(x['scale_error']) for x in history),
                                            max_cdf_error=max(x['cdf_error'] for x in history))
    return dict(q=q,v=v,weights=weights,history=history,summary=summary)
