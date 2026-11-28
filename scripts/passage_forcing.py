"""Projected lower bounds on the differential force required for a past halo passage.

Lookback time s is measured in kpc/(km/s). The co-moving canonical momentum
is a**2 dy/ds. Coordinates in the input catalogs are proper distances today.
"""
from functools import lru_cache
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.special import ndtri

from audit_expansion_history import Background, OUT as PRIOR
from tucana_extended_halo import NFW
from tucana_passage import G, K, KPC_OVER_KMS_GYR, OUT as MEASUREMENTS, basis, obs_values, quasi_normals

OUT = MEASUREMENTS.parent/"tucana_forcing"
H0 = .070
AMP = json.loads((PRIOR/"background.json").read_text())["control_amplitude"]
CASES = ("static", "rolling_minus", "rolling_plus")
LCDM = {"lcdm70":(.070,.30),"lcdm674":(.0674,.315)}


class FlatLCDM:
    def __init__(self,h0,omega):
        self.h0=h0
        self.omega=omega
        self.rate=1.5*h0*np.sqrt(1-omega)
        self.phase=np.arcsinh(np.sqrt((1-omega)/omega))
        self.age=self.phase/self.rate

    def lookback(self,a):
        return (self.phase-np.arcsinh(np.sqrt((1-self.omega)/self.omega)*a**1.5))/self.rate

    def at(self,t):
        a=(np.sqrt(self.omega/(1-self.omega))*np.sinh(self.phase-self.rate*t))**(2/3)
        h=self.h0*np.sqrt(self.omega/a**3+(1-self.omega))
        k=self.h0**2*(1-self.omega-.5*self.omega/a**3)
        return a,h,k


class Expansion:
    def __init__(self, name):
        self.name = name
        if name=="static":
            self.age = np.inf
            return
        delta = {"rolling_minus":-AMP, "rolling_plus":AMP, "rolling_mean":0.}[name]
        bg = Background(rolling=.02)
        self.age = float(bg.clock(1.))/H0
        scale = np.linspace(1.,.01,8193)
        time = (bg.clock(1.)-bg.clock(scale))/H0
        a,h,hd,_,_ = bg.quantities(scale,delta)
        self.fields = CubicSpline(time,np.stack((a,H0*h,H0**2*(h*h+hd)),axis=1),extrapolate=False)

    def at(self,s):
        if self.name=="static":
            shape = np.shape(s)
            return np.ones(shape), np.zeros(shape), np.zeros(shape)
        return np.moveaxis(self.fields(s),-1,0)


@lru_cache
def expansion(name):
    if name in LCDM:
        return FlatLCDM(*LCDM[name])
    return Expansion(name)


class Halo:
    """Upper inward radial acceleration in (km/s)^2/kpc, monotone for r>0."""
    def __init__(self,name):
        self.name = name
        self.nfw = NFW(3e12,.074 if name=="nfw_strong" else .070) if name.startswith("nfw") else None
        if self.nfw is None and name not in ("point4","empty"):
            raise ValueError(name)

    def gravity(self,r):
        if self.nfw is not None:
            return G*self.nfw.enclosed(r)/r**2
        if self.name=="empty":
            return 0.*np.asarray(r)
        return G*4e12/r**2


def observation(row,host,values):
    """X increases towards the observer along the axis through M31. B is its backward speed."""
    d,me,mn,los,h,hlos = values
    c,east,north = basis(row["center_deg"]) @ basis(host["center_deg"])[0]
    return h-d*c, c*los+K*d*(east*me+north*mn)-hlos


def scalar_path(x,w,s0,s1,b,model,sky,acceleration=0.,stop=True):
    """Exact projected extremal model in the scaled coordinate and lookback momentum."""
    a0,h0,_ = sky.at(s0)
    def rhs(s,z):
        a,_,_ = sky.at(s)
        # A monotone extension below the aperture avoids a singularity in trial steps.
        return [z[1]/a**2,-a*(model.gravity(max(float(a*z[0]), b*.9))+acceleration)]
    def crossing(s,z):
        return sky.at(s)[0]*z[0]-b
    crossing.terminal = True
    crossing.direction = -1
    sol = solve_ivp(rhs,(s0,s1),[x/a0,a0*(w+h0*x)],method="DOP853",
                    events=crossing if stop else None,rtol=4e-11,atol=3e-10,max_step=(s1-s0)/14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    end = sol.t[-1]
    a,h,_ = sky.at(end)
    position = a*sol.y[0,-1]
    speed = sol.y[1,-1]/a-h*position
    return float(position),float(speed),float(end)


def boundary_speed(x,s0,s1,b,model,sky):
    """Largest initial backward speed that reaches the separating plane by s1."""
    if not x>b or not s0<s1<sky.age:
        raise ValueError("The observed state must lie beyond the plane and within the background age")
    def gap(w):
        position,_,finish = scalar_path(x,w,s0,s1,b,model,sky)
        return position-b if finish>=s1 else -100*(s1-finish)
    lower,upper = -100.,100.
    while gap(lower)>0:
        lower *= 2
    while gap(upper)<0:
        upper *= 2
    return brentq(gap,lower,upper,xtol=4e-8)


def budget(x,w,s0,s1,b,model,sky):
    if x<=b:
        return 0.
    if s0>0:
        x,w,finish = scalar_path(x,w,0.,s0,b,model,sky)
        if finish<s0 or x<=b:
            return 0.
    return max(0.,w-boundary_speed(x,s0,s1,b,model,sky))


def boundary_table(s0,s1,b,model,sky,steps=640,launches=2401):
    """Integrate a family launched outward at the plane forward to epoch s0.

    At zero radial speed the acceleration at the plane is inward throughout
    the interval. A first grazing minimum there is impossible. The critical
    path for reaching by s1 therefore reaches precisely at s1.
    """
    y0 = np.linspace(0.,1200.,launches)
    age = np.linspace(s1,s0,2*steps+1)
    scale,hubble,kappa = sky.at(age)
    if np.max(kappa)*b>=model.gravity(b):
        raise ValueError("Need first-contact search if outward background acceleration dominates at b")
    q = np.full_like(y0,b/scale[0])
    v = scale[0]*(y0-hubble[0]*b)  # forward momentum
    dt = (s1-s0)/steps
    for i in range(0,len(age)-1,2):
        a,mid,end = scale[i:i+3]
        def force(y,sf):
            return -sf*model.gravity(np.maximum(sf*y,b*.9))
        k1q,k1v = v/a**2,force(q,a)
        k2q,k2v = (v+.5*dt*k1v)/mid**2,force(q+.5*dt*k1q,mid)
        k3q,k3v = (v+.5*dt*k2v)/mid**2,force(q+.5*dt*k2q,mid)
        k4q,k4v = (v+dt*k3v)/end**2,force(q+dt*k3q,end)
        q += (dt/6)*(k1q+2*k2q+2*k3q+k4q)
        v += (dt/6)*(k1v+2*k2v+2*k3v+k4v)
    x = q*scale[-1]
    w = -v/scale[-1]-hubble[-1]*x
    # The monotone extension makes the map globally ordered. A trajectory
    # ending above b cannot have re-entered it, since the boundary accelerates inward.
    assert np.all(np.diff(x)>0)
    first = max(0,np.searchsorted(x,b)-2)
    return PchipInterpolator(x[first:],w[first:],extrapolate=False)


def confidence_box(row,host,curve,b):
    """Distance cells retain the correlation between the geometry and the observed w."""
    mean,err = obs_values(row,host)
    z = ndtri(1-.05/12)
    c,e,n = basis(row["center_deg"]) @ basis(host["center_deg"])[0]
    edges = np.linspace(mean[0]-z*err[0],mean[0]+z*err[0],257)
    hmin = mean[4]-z*err[4]
    xmin = hmin-np.maximum(c*edges[:-1],c*edges[1:])
    if np.min(xmin)<=b:
        return 0.
    mu = e*mean[1]+n*mean[2]-z*(abs(e)*err[1]+abs(n)*err[2])
    wmin = c*mean[3]-mean[5]-z*(abs(c)*err[3]+err[5])+K*np.minimum(mu*edges[:-1],mu*edges[1:])
    # At fixed starting speed, increasing the present distance increases both
    # initial comoving position and momentum. The limiting speed therefore falls
    # with X. A knot strictly to the left upper-bounds it on the whole cell.
    left = np.searchsorted(curve.x,xmin,side="right")-1
    if min(left)<0 or max(xmin)>curve.x[-1]:
        raise ValueError("Boundary table does not cover the error box")
    return max(0.,float(np.min(wmin-curve(curve.x[left]))))


def primary():
    data = json.loads((MEASUREMENTS/"measurements.json").read_text())
    host,t = data["M31"],data["galaxies"]["Tucana"]
    X,w = observation(t,host,obs_values(t,host)[0])
    b=275.
    delay,deadline=np.array([2.3,8.5])/KPC_OVER_KMS_GYR
    h,c=Halo("nfw_strong"),expansion("rolling_plus")
    x,v,_=scalar_path(X,w,0.,delay,b,h,c)
    threshold=budget(X,w,delay,deadline,b,h,c)
    prediction=dict(aperture_kpc=b,deadline_gyr=8.5,quiet_recent_gyr=2.3,halo=h.name,background=c.name,
                    sign="In forward physical time the helpful velocity kick points along the M31 sightline.",
                    initial_projection_kpc=X,initial_backward_speed_kms=w,
                    at_first_allowed_kick_kpc=x,at_first_allowed_kick_backward_speed_kms=v,
                    ideal_projected_transition_kms=threshold,
                    test_kicks_kms=[threshold-1.5,threshold+1.5],
                    predicted_hits=[False,True],
                    scope="Scalar projected extremal orbit, using an instantaneous kick. An arbitrarily oriented 3D orbit can require more.")
    (OUT/"blind_prediction.json").write_text(json.dumps(prediction,indent=2,allow_nan=False)+"\n")
    print("Projected held-out threshold", threshold)


if __name__=="__main__":
    primary()
