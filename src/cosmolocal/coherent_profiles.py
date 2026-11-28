"""Conditional phase-amplitude bounds and sampled kinetic-field diagnostics.

For exact continuous envelopes the comparison is a rigorous finite/all-future
theorem as appropriate to the envelope's domain. Budgets estimated from this
module's finite-step source samples are diagnostics, not continuum certificates.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid


def normalized_amplitude(q,v,R,U,C):
    X=q/R;V=(R*v-U*q)/np.sqrt(C)
    S=np.sum(X*X+V*V,axis=1)
    # Gram determinant works in either a plane or 3D.
    l2=np.maximum(np.sum(X*X,axis=1)*np.sum(V*V,axis=1)-np.sum(X*V,axis=1)**2,0.)
    amp=np.sqrt(.5*(S+np.sqrt(np.maximum(S*S-4*l2,0))))
    return amp,np.sqrt(l2)


def radial_residual_supremum(mesh,R,C,inner_normalized,mass=1.):
    """Exact-in-space mesh-force residual suprema on aR <= r <= R.

    Inside a constant-density cell, M(r)/r^3=A/r^3+B is monotone. Thus all
    extrema of its deviation from M/R^3 occur at cell or annulus endpoints.
    Floating arithmetic is not interval enclosed here.
    """
    inners=np.asarray(inner_normalized)
    if np.any(inners<=0) or np.any(inners>=1):raise ValueError('Require 0<a<1')
    edges=np.arange(1,len(mesh.cells)+1)*mesh.dr
    nodes=np.unique(np.r_[inners*R,edges[(edges>inners.min()*R)&(edges<R)],R])
    residual=np.abs(mesh.enclosed(nodes)/nodes**3-mass/R**3)*R*R/np.sqrt(C)
    suffix=np.maximum.accumulate(residual[::-1])[::-1]
    return suffix[np.searchsorted(nodes,inners*R)]


class KineticBudgetDiagnostic:
    """Compare two information abstractions of the same sampled source field.

    Records a time-integrated residual around a coherent reference and the
    old negative mass-variation budget for a fixed physical outer radius.
    No interpolation or finite sampling is silently promoted to an all-time
    field bound. Candidate outcomes must be labelled sampled diagnostics.
    """
    def __init__(self,q0,v0,weights,reference,outer_radius=.6,radial_step=.001,constant_alpha=1.):
        self.reference=reference;self.weights=weights;self.M=float(np.sum(weights));self.b=outer_radius
        self.alpha=constant_alpha
        self.ag=np.linspace(.025,.975,77)
        R,U,C=reference(0);self.amp,self.ell=normalized_amplitude(q0,v0,R,U,C)
        self.r0=np.linalg.norm(q0,axis=1);self.v20=np.sum(v0*v0,axis=1)
        self.j=(q0[:,0]*v0[:,1]-q0[:,1]*v0[:,0])**2
        self.rgrid=np.linspace(0,self.b,int(np.ceil(self.b/radial_step))+1)
        self.fixed_a=np.r_[0,np.linspace(.005,min(.395,self.b*.95),79)]
        self.B=np.zeros(len(self.ag));self.loss=np.zeros(len(self.rgrid));self.Dmax=np.zeros(len(self.fixed_a))
        self.tprev=None;self.snapshots=[];self.max_amplitude_seen=self.amp.copy()
        self.max_radius_seen=self.r0.copy()

    def __call__(self,t,q,v,mesh):
        if mesh is None:raise ValueError('Diagnostic requires the positive mass mesh')
        R,U,C=self.reference(t);sigma=radial_residual_supremum(mesh,R,C,self.ag,self.M)
        mass=mesh.enclosed(self.rgrid)
        D=mesh.potential(self.b)-mesh.potential(self.fixed_a)
        self.Dmax=np.maximum(self.Dmax,D)
        if self.tprev is None:
            self.G0=.5*self.v20-self.j/(2*self.b**2)-(mesh.potential(self.b)-mesh.potential(self.r0))-.5*self.alpha*self.r0**2+.5*self.alpha*self.b**2
        else:
            self.B+=.5*(t-self.tprev)*(self.sprev+sigma)
            self.loss+=np.maximum(self.mprev-mass,0)
        amp,_=normalized_amplitude(q,v,R,U,C);self.max_amplitude_seen=np.maximum(self.max_amplitude_seen,amp)
        self.max_radius_seen=np.maximum(self.max_radius_seen,np.linalg.norm(q,axis=1))
        self.tprev=t;self.sprev=sigma;self.mprev=mass

    def evaluate(self):
        # Largest admissible inner radius gives the smallest residual bound.
        idx=np.searchsorted(self.ag,self.ell,side='right')-1
        coherent=(idx>=0)&(self.amp>0)
        coherent &= np.log(np.maximum(self.amp,1e-300))+.5*self.B[np.maximum(idx,0)]<0
        measured_violation=coherent&(self.max_amplitude_seen>=1)
        # Negative mass variation integrated in physical radius; near r=0 the
        # positive finite-density mesh makes the integrand vanish linearly.
        integrand=np.divide(self.loss,self.rgrid**2,out=np.zeros_like(self.loss),where=self.rgrid>0)
        cumulative=cumulative_trapezoid(integrand,self.rgrid,initial=0)
        erosion=cumulative[-1]-np.interp(self.fixed_a,self.rgrid,cumulative)
        old=np.zeros(len(self.r0),dtype=bool)
        for a,W,D in zip(self.fixed_a,erosion,self.Dmax):
            boundary=np.minimum(0,-D+.5*self.alpha*(self.b**2-a*a)+.5*self.j*(1/(a*a)-1/self.b**2)) if a>0 else 0.
            old|=(self.r0>a)&(self.r0<self.b)&(self.G0+W<boundary)
        row=dict(time=float(self.tprev),coherent_candidate_mass=float(self.weights[coherent].sum()),
                 variation_candidate_mass=float(self.weights[old].sum()),
                 coherent_candidate_count=int(coherent.sum()),variation_candidate_count=int(old.sum()),
                 coherent_observed_violation_count=int(measured_violation.sum()),
                 variation_observed_violation_count=int(np.sum(old&(self.max_radius_seen>=self.b))),
                 erosion_from_origin=float(erosion[0]),max_residual_integral=float(self.B.max()),
                 min_residual_integral=float(self.B.min()),
                 scope='Finite-step source diagnostic; neither a validated continuum certificate nor an all-future classification.')
        self.coherent_mask=coherent;self.variation_mask=old
        self.snapshots.append(row)
        return row
