"""Classical effective-potential reference for a fixed Plummer halo and tide.

This is a literature-method benchmark, not a new confinement criterion.
Strict labels exclude separatrices and degenerate circular orbits.
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class StaticPlummer:
    mass: float = 1.0
    scale: float = .05
    alpha: float = 1.0

    def __post_init__(self):
        if not all(np.isfinite(x) and x > 0 for x in (self.mass,self.scale,self.alpha)):
            raise ValueError('Require finite positive mass, scale and tide')
        if self.mass <= self.alpha*self.scale**3:
            raise ValueError('This benchmark requires an attractive central well')

    @property
    def tidal_radius(self):
        return np.sqrt((self.mass/self.alpha)**(2/3)-self.scale**2)

    def potential(self,r):
        return -self.mass/np.sqrt(np.asarray(r)**2+self.scale**2)-.5*self.alpha*np.asarray(r)**2

    def effective(self,r,j):
        return self.potential(r)+j/(2*np.asarray(r)**2)

    def circular_j(self,r):
        return r**4*(self.mass/(r*r+self.scale**2)**1.5-self.alpha)

    @property
    def fold_radius(self):
        s2=self.scale**2
        return brentq(lambda r:self.mass*(r*r+4*s2)/(r*r+s2)**2.5-4*self.alpha,
                      0,self.tidal_radius,xtol=5e-15)

    def outer_barrier(self,j):
        if not np.isfinite(j) or j<0:raise ValueError('Require nonnegative finite L squared')
        if j==0:return self.tidal_radius
        fold=self.fold_radius
        if j>=self.circular_j(fold):return None
        return brentq(lambda r:self.circular_j(r)-j,fold,self.tidal_radius,xtol=5e-15)

    def classify(self,y,guard=1e-10):
        y=np.asarray(y,dtype=float)
        if y.shape!=(6,) or not np.all(np.isfinite(y)) or guard<=0:
            raise ValueError('Require a finite Cartesian six-state and positive guard')
        q,v=y[:3],y[3:];r=float(np.linalg.norm(q))
        if r==0:raise ValueError('Reference chart requires nonzero initial radius')
        j=float(np.dot(np.cross(q,v),np.cross(q,v)))
        energy=float(.5*v@v+self.potential(r))
        barrier=self.outer_barrier(j)
        gap=-np.inf if barrier is None else float(self.effective(barrier,j)-energy)
        inner=barrier is not None and r<barrier
        return dict(bound=bool(inner and gap>guard),energy=energy,j=j,
                    radius=r,barrier_radius=barrier,barrier_gap=gap,
                    inner_component=bool(inner),
                    energy_only=bool(r<self.tidal_radius and
                                     energy<self.potential(self.tidal_radius)-guard))

    def turning_radii_polynomial(self,energy,j):
        """Independent algebraic root check, with squared-equation roots filtered.

        z=r^2; (E*z+alpha*z^2/2-j/2)^2*(z+s^2)-m^2*z^2=0.
        This is floating-point polynomial arithmetic, not an interval solver.
        """
        from numpy.polynomial import Polynomial as P
        z=P([0,1]);a=energy*z+.5*self.alpha*z*z-.5*j
        roots=(a*a*(z+self.scale**2)-self.mass**2*z*z).roots()
        radii=[]
        for root in roots:
            if abs(root.imag)>1e-8*max(1,abs(root.real)) or root.real<=0:continue
            r=float(np.sqrt(root.real))
            if energy+.5*self.alpha*r*r-j/(2*r*r)>=0:continue
            if abs(self.effective(r,j)-energy)<1e-7*max(1,abs(energy)):
                radii.append(r)
        return sorted(radii)


def joint_static_value(y,b,model):
    """Evaluate the project's zero-forcing G directly in Cartesian variables."""
    q,v=np.asarray(y)[:3],np.asarray(y)[3:]
    r2=q@q;L=np.cross(q,v)
    return (.5*(v@v-L@L/(b*b))
            -model.mass*(1/np.sqrt(r2+model.scale**2)-1/np.sqrt(b*b+model.scale**2))
            +.5*model.alpha*(b*b-r2))
