"""Bounds using two observed M31 proper motions and all three velocity components."""
import json

import numpy as np
from scipy.optimize import minimize_scalar, root

from check_passage_forcing import independent_tide
from construct_forced_passage import propagate
from passage_forcing import (KPC_OVER_KMS_GYR,MEASUREMENTS,OUT,Halo,boundary_speed,boundary_table,expansion)
from tucana_moving_hosts import M31_PM,phases


def best_projection(radius,vr,vt,curve):
    """Maximize over plane normals in the plane of present position and velocity."""
    def score(x):
        B=-vr*(x/radius)+vt*np.sqrt(max(0.,1.-(x/radius)**2))
        return B-float(curve(x))
    grid=np.linspace(300.00001,radius,1025)
    values=np.array([score(x) for x in grid])
    i=np.argmax(values)
    fit=minimize_scalar(lambda x:-score(x),bounds=(grid[max(0,i-1)],grid[min(len(grid)-1,i+1)]),
                        method="bounded")
    x=max((fit.x,grid[i]),key=score)
    return x,score(x)


def full_witness(witness,vr,vt,radius):
    halo=Halo("nfw")
    age=witness["launch_lookback_gyr"]/KPC_OVER_KMS_GYR
    width=witness["force_duration_gyr"]/KPC_OVER_KMS_GYR
    tide=independent_tide(witness["background"],age)
    init=np.array(witness["launch_xy_vxy"])
    vtan=np.linalg.det(np.array([init[:2],init[2:]]))/299.
    sail=np.array(witness["host_sightline_xy"])*witness["smooth_impulse_kms"]
    target=np.array([radius,0,vr,vt])
    params=np.r_[np.arctan2(init[1],init[0]),init[:2]@init[2:]/299.,
                 sail+target[2:]-np.array(witness["present_xy_vxy"])[2:]]
    def fly(p):
        co,si=np.cos(p[0]),np.sin(p[0])
        initial=np.array([299*co,299*si,co*p[1]-si*vtan,si*p[1]+co*vtan])
        start=propagate(initial,0.,age-width,halo,tide,age)
        end=propagate(start.y[:,-1],age-width,age,halo,tide,age,(1.,p[2:]))
        return initial,end.y[:,-1]
    def difference(p):
        return (fly(p)[1]-target)/np.array([10.,10.,1.,1.])
    fit=root(difference,params,tol=2e-10)
    start,final=fly(fit.x)
    if not fit.success or max(abs(final-target))>1e-5:
        raise ArithmeticError("Full measured velocity shooting failed")
    return dict(smooth_upper_kms=float(np.linalg.norm(fit.x[2:])),impulse_rt_kms=fit.x[2:].tolist(),
                launch_state=start.tolist(),present_state=final.tolist(),
                position_error_kpc=np.linalg.norm(final[:2]-target[:2]),velocity_error_kms=np.linalg.norm(final[2:]-target[2:]))


def main():
    info=json.loads((MEASUREMENTS/"measurements.json").read_text())
    witnesses=json.loads((OUT/"passage_witnesses.json").read_text())
    sky,halo=expansion("rolling_plus"),Halo("nfw")
    results=[]
    for years in (6.,11.):
        T=years/KPC_OVER_KMS_GYR
        w=next(r for r in witnesses if r["background"]=="rolling_plus" and r["deadline_gyr"]==years)
        curve=boundary_table(0.,T,300.,halo,sky,launches=8001)
        for name in M31_PM:
            x,v=phases(info,np.zeros((1,11)),"HST",name,True)
            dr=(x[-1]-x[1])[0]
            dv=(v[-1]-v[1])[0]
            R=np.linalg.norm(dr)
            vr=dv@dr/R
            vt=np.linalg.norm(dv-vr*dr/R)
            X,table=best_projection(R,vr,vt,curve)
            B=-vr*X/R+vt*np.sqrt(1-(X/R)**2)
            direct=B-boundary_speed(X,0.,T,300.,halo,sky)
            if abs(direct-table)>1e-3:
                raise ArithmeticError("Plane projection threshold mismatch")
            rec=full_witness(w,vr,vt,R)
            if direct>rec["smooth_upper_kms"]:
                raise ArithmeticError("Lower bound exceeds the constructed upper bound")
            results.append(dict(host_PM=name,deadline_gyr=years,radial_speed=vr,tangential_speed=vt,
                optimized_projected_distance=X,optimized_projected_speed=B,norm_lower_kms=direct,**rec))
            print(name,years,direct,rec["smooth_upper_kms"],flush=True)
    (OUT/"full_velocity.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
