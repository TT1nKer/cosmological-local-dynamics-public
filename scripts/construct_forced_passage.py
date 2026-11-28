"""Construct genuine 3D-compatible passages with a smooth external force."""
import json

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, root

from check_passage_forcing import independent_tide
from passage_forcing import KPC_OVER_KMS_GYR, MEASUREMENTS, OUT, Halo, expansion


def scan(end,halo,tide,target_radius,eta,sine):
    vt=np.linspace(8.,540.,68)
    vr=np.linspace(0.,480.,121)
    vtan,vrad=np.meshgrid(vt,vr,indexing="ij")
    x=np.zeros((*vtan.shape,2))
    x[:,:,0]=299.
    v=np.stack([vrad,vtan],axis=-1)
    steps=480
    time=np.linspace(end,0.,steps+1)
    tidal=tide(time)
    dt=end/steps
    def field(y,k):
        r=np.maximum(1.,np.linalg.norm(y,axis=-1))
        return y*(k-halo.gravity(r)/r)[:,:,None]
    acc=field(x,tidal[0])
    for k in tidal[1:]:
        v+=.5*dt*acc
        x+=dt*v
        acc=field(x,k)
        v+=.5*dt*acc
    r=np.linalg.norm(x,axis=-1)
    u=np.sum(x*v,axis=-1)/r
    component=eta*u+sine*299.*vtan/r
    left,right=r[:,:-1]-target_radius,r[:,1:]-target_radius
    i,j=np.where(left*right<=0.)
    fraction=-left[i,j]/(right[i,j]-left[i,j])
    estimate=component[i,j]+fraction*(component[i,j+1]-component[i,j])
    best=np.argmax(estimate)
    a,k=i[best],j[best]
    return vt[a],vr[k],vr[k+1],estimate[best]


def propagate(initial,start,end,halo,tide,epoch,pulse=None):
    def rhs(t,z):
        q=z[:2]
        r=np.linalg.norm(q)
        accel=(tide(epoch-t)-halo.gravity(r)/r)*q
        if pulse is not None:
            impulse,axis=pulse
            phase=np.pi*(t-start)/(end-start)
            accel=accel+(impulse*np.pi/(2*(end-start))*np.sin(phase))*axis
        return np.r_[z[2:],accel]
    sol=solve_ivp(rhs,(start,end),initial,method="DOP853",rtol=1e-11,atol=3e-10,
                  max_step=(end-start)/18,dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def construct(name,years,observed):
    eta,sine=observed["eta"],observed["sin_angle"]
    radius,B=observed["R_kpc"],observed["B_kms"]
    # Axes now point from M31 to Tucana and towards the tangent component of
    # the M31 sightline. A rotation embeds this plane in the observed 3D sky.
    axis=np.array([eta,sine])
    halo=Halo("nfw")
    duration=years/KPC_OVER_KMS_GYR
    tide=independent_tide(name,duration)
    candidates=[]
    for age in (.8*duration,duration):
        vt,lo,hi,est=scan(age,halo,tide,radius,eta,sine)
        candidates.append((est,age,vt,lo,hi))
    _,age,vt,lo,hi=max(candidates)
    def free(vr):
        return propagate([299.,0.,vr,vt],0.,age,halo,tide,age).y[:,-1]
    def radius_error(vr):
        return np.linalg.norm(free(vr)[:2])-radius
    if radius_error(lo)*radius_error(hi)>0:
        lo,hi=lo-2.,hi+2.
    vr=brentq(radius_error,lo,hi)
    final=free(vr)
    radial=final[:2] @ final[2:]/radius
    vt_now=299.*vt/radius
    ideal=B-eta*radial-sine*vt_now
    angle=-np.arctan2(final[1],final[0])
    width=.05/KPC_OVER_KMS_GYR  # smooth force over the most recent 50 Myr
    def fly(params):
        direction,speed,kick=params
        co,si=np.cos(direction),np.sin(direction)
        initial=np.array([299.*co,299.*si,co*speed-si*vt,si*speed+co*vt])
        first=propagate(initial,0.,age-width,halo,tide,age)
        second=propagate(first.y[:,-1],age-width,age,halo,tide,age,(kick,axis))
        return initial,first,second
    def match(params):
        state=fly(params)[-1].y[:,-1]
        return np.r_[(state[:2]-[radius,0.])/10.,axis @ state[2:]-B]
    fit=root(match,[angle,vr,ideal],tol=2e-10)
    if not fit.success or np.max(abs(match(fit.x)))>3e-6:
        raise ArithmeticError(f"Failed to construct an on-sky passage: {fit.message}")
    initial,first,second=fly(fit.x)
    state=second.y[:,-1]
    # Starting inside and finishing outside guarantees at least one crossing.
    hit=brentq(lambda t:np.linalg.norm(first.sol(t)[:2])-300.,0.,age-width)
    amplitude=fit.x[2]
    if amplitude<0:
        raise ArithmeticError("Constructed kick has the adverse sign")
    sky=expansion(name)
    weighted=quad(lambda s:float(sky.at(s)[0])*amplitude*np.pi/(2*width)*np.sin(np.pi*s/width),
                  0.,width)[0]
    return dict(background=name,halo="nfw",deadline_gyr=years,launch_lookback_gyr=age*KPC_OVER_KMS_GYR,
                impulse_limit_terminal_kick_kms=ideal,smooth_impulse_kms=amplitude,
                weighted_positive_impulse_kms=weighted,force_duration_gyr=.05,
                peak_kms_per_gyr=amplitude*np.pi/(2*.05),aperture_crossing_lookback_gyr=(age-hit)*KPC_OVER_KMS_GYR,
                launch_xy_vxy=initial.tolist(),present_xy_vxy=state.tolist(),host_sightline_xy=axis.tolist(),
                positional_error_kpc=np.linalg.norm(state[:2]-[radius,0.]),sightline_error_kms=axis@state[2:]-B)


def main():
    data=json.loads((MEASUREMENTS/"bounds.json").read_text())
    observed=data["scenarios"]["HST"]["nominal"]
    results=[]
    for name in ("static","rolling_minus","rolling_plus","lcdm70","lcdm674"):
        for years in (6.,11.):
            row=construct(name,years,observed)
            results.append(row)
            print(name,years,row["smooth_impulse_kms"],flush=True)
    (OUT/"passage_witnesses.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
