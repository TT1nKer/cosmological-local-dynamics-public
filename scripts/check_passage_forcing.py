"""Physical-coordinate challenges of the projected comparison and its frozen prediction."""
import json

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from audit_expansion_history import Background
from passage_forcing import (AMP, G, H0, KPC_OVER_KMS_GYR, LCDM, OUT, Halo, boundary_speed,
                             expansion)


def independent_tide(name,end):
    """Integrate the reference scale in lookback time; then evaluate the physical tide."""
    if name=="static":
        return lambda s: 0.*np.asarray(s)
    if name in LCDM:
        rate,omega=LCDM[name]
        def scale_rhs(s,a):
            return -rate*a*np.sqrt(omega/a**3+1-omega)
        times=np.linspace(0.,end,4097)
        sol=solve_ivp(scale_rhs,(0.,end),[1.],t_eval=times,method="DOP853",rtol=3e-13,atol=2e-14)
        return CubicSpline(times,rate**2*(1-omega-.5*omega/sol.y[0]**3))
    bg=Background(rolling=.02)
    def rhs(s,y):
        return -H0*y*bg.reference(y)[0]
    times=np.linspace(0.,end,4097)
    sol=solve_ivp(rhs,(0.,end),[1.],t_eval=times,method="DOP853",rtol=3e-13,atol=2e-14)
    delta={"rolling_plus":AMP,"rolling_minus":-AMP}[name]
    _,h,hd,_,_=bg.quantities(sol.y[0],delta)
    return CubicSpline(times,H0**2*(h*h+hd))


def cartesian_segment(state,start,end,gravity,tide,b=0.,sense=-1):
    dimension=len(state)//2
    def rhs(s,z):
        q,v=z[:dimension],z[dimension:]
        r=np.linalg.norm(q)
        return np.r_[v,(tide(s)-gravity(max(r,1.))/max(r,1.))*q]
    def cross(s,z):
        return np.linalg.norm(z[:dimension])-b
    cross.terminal=True
    cross.direction=sense
    sol=solve_ivp(rhs,(start,end),state,method="DOP853",rtol=3e-12,atol=2e-10,
                  events=cross if b>0 else None,dense_output=True,max_step=abs(end-start)/18)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def blind():
    spec=json.loads((OUT/"blind_prediction.json").read_text())
    end=spec["deadline_gyr"]/KPC_OVER_KMS_GYR
    delay=spec["quiet_recent_gyr"]/KPC_OVER_KMS_GYR
    tide=independent_tide(spec["background"],end)
    # Evaluate the NFW force explicitly in the independent physical integrator.
    c=7.8
    m=3e12
    rs=(G*m/(100*.074**2))**(1/3)/c
    def gravity(r):
        f=lambda z:np.log1p(z)-z/(1+z)
        return G*m*f(r/rs)/(r**2*f(c))
    b=spec["aperture_kpc"]
    init=[spec["initial_projection_kpc"],0.,0.,spec["initial_backward_speed_kms"],0.,0.]
    middle=cartesian_segment(init,0.,delay,gravity,tide).y[:,-1]
    def run(kick,stop=True):
        state=middle.copy()
        state[3]-=kick
        return cartesian_segment(state,delay,end,gravity,tide,b if stop else 0.)
    def residual(kick):
        z=run(kick)
        return z.y[0,-1]-b if z.t[-1]>=end else -100*(end-z.t[-1])
    threshold=brentq(residual,*spec["test_kicks_kms"],xtol=2e-9)
    tests=[]
    for kick,expected in zip(spec["test_kicks_kms"],spec["predicted_hits"],strict=True):
        sol=run(kick)
        hit=bool(sol.t_events[0].size)
        assert hit==expected
        tests.append(dict(kick_kms=kick,entered=hit,last_radius_kpc=sol.y[0,-1],
                          final_or_hit_lookback_gyr=sol.t[-1]*KPC_OVER_KMS_GYR))
    error=threshold-spec["ideal_projected_transition_kms"]
    assert abs(error)<2e-5
    return dict(prediction_commit="e2b7f9b",observed_threshold_kms=threshold,
                observed_minus_predicted_kms=error,trials=tests)


def exact_baselines():
    x,b,t=1100.,300.,8.
    sky=expansion("static")
    free=boundary_speed(x,0.,t,b,Halo("empty"),sky)
    analytic=(b-x)/t
    mass=4e12
    # Start from a known outer turning point with zero radial speed and evaluate
    # the exact point-mass free-fall time to the plane at b.
    ratio=b/x
    flight=np.sqrt(x**3/(2*G*mass))*(np.arccos(np.sqrt(ratio))+np.sqrt(ratio*(1-ratio)))
    kepler=boundary_speed(x,0.,flight,b,Halo("point4"),sky)
    assert abs(free-analytic)<2e-7 and abs(kepler)<2e-7
    return dict(free_error_kms=free-analytic,kepler_zero_apocenter_speed_kms=kepler)


def cancellation():
    # A pair of opposite impulses already sums to zero at the first crossing.
    # Reverse their order and the passage disappears.
    def path(sign):
        x,v=1000.,-40.
        positions=[x]
        for interval,jump in ((1.,-sign*170.),(3.,sign*170.),(2.,0.)):
            x+=interval*v
            v+=jump
            positions.append(x)
        return positions
    useful,reverse=path(1),path(-1)
    first=4+(useful[2]-300.)/40.
    assert 4<first<6 and min(reverse)>300.
    return dict(units="time in kpc/(km/s), distance in kpc",required_kms=700/6-40.,
                signed_unweighted_net_kms=0.,first_crossing_useful_order=first,
                positions_useful_order_kpc=useful,positions_reversed_order_kpc=reverse,
                maximum_weighted_kms=170*(1-1/4))


def manufactured_paths(count=64):
    """Different twice differentiable 3D force histories, with designed close passages."""
    rng=np.random.default_rng(152903)
    tmax=11/KPC_OVER_KMS_GYR
    time=np.linspace(0.,tmax,4097)
    u=time/tmax
    halo,sky=Halo("nfw"),expansion("rolling_plus")
    tide=independent_tide("rolling_plus",tmax)(time)
    a=sky.at(time)[0]
    lam=cumulative_trapezoid(a**-2,time,initial=0.)
    d0=np.array([1045.,811.,0.])
    speed=181.65
    threshold=speed-boundary_speed(d0[0],0.,tmax,300.,halo,sky)
    margins=[]
    reversals=[]
    for _ in range(count):
        v0=np.r_[speed,rng.uniform(-300,300,2)]
        dest=rng.normal(size=3)
        dest*=rng.uniform(120,280)/np.linalg.norm(dest)
        terminal=rng.normal(0,130,3)
        c2=3*(dest-d0)-tmax*(2*v0+terminal)
        c3=2*(d0-dest)+tmax*(v0+terminal)
        pos=d0+u[:,None]*tmax*v0+u[:,None]**2*c2+u[:,None]**3*c3
        vel=v0+(2*u[:,None]*c2+3*u[:,None]**2*c3)/tmax
        acc=(2*c2+6*u[:,None]*c3)/tmax**2
        # sin^2 perturbations leave both end positions and velocities unchanged.
        n=rng.integers(2,6)
        coeff=rng.normal(0,380,3)
        phase=n*np.pi*u
        pos+=np.sin(phase)[:,None]**2*coeff
        vel+=(n*np.pi/tmax)*np.sin(2*phase)[:,None]*coeff
        acc+=2*(n*np.pi/tmax)**2*np.cos(2*phase)[:,None]*coeff
        r=np.linalg.norm(pos,axis=1)
        j=np.flatnonzero(r<=300.)[0]
        # -x acceleration is helpful. Use a physical trajectory, independently
        # take its second derivative, and subtract central and homogeneous terms.
        helpful=-(acc[:,0]+(halo.gravity(r)/r-tide)*pos[:,0])
        q=cumulative_trapezoid(a*helpful,time,initial=0.)
        lag=cumulative_trapezoid(q/a**2,time,initial=0.)
        effective=np.max(lag[1:j+1]/lam[1:j+1])
        radial=np.einsum("ij,ij->i",pos[:j+1],vel[:j+1])
        reversals.append(int(np.count_nonzero(radial[1:]*radial[:-1]<0)))
        margins.append(effective-threshold)
    assert min(margins)>0 and max(reversals)>=3
    return dict(paths=count,smallest_margin_kms=min(margins),
                largest_number_of_radial_reversals=max(reversals),
                paths_with_at_least_three_reversals=int(sum(n>=3 for n in reversals)))


def main():
    result=dict(blind=blind(),analytic=exact_baselines(),cancellation=cancellation(),
                arbitrary_3d=manufactured_paths())
    (OUT/"validation.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result)


if __name__=="__main__":
    main()
