"""Disentangle direct tidal and worldline-mediated effects on every surviving old passage."""
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

from check_tucana_m33_proximity import (G,MEASUREMENTS,OUT,SKY,UNIT,absolute_solution,adaptive,
                                       integrate,m33_phases,potential,quasi_normals)

SOURCES={"MW":0,"M33":2,"LMC":3}


def closest(path,left=8.,right=11.):
    times=np.linspace(left/UNIT,right/UNIT,1601)
    r=np.linalg.norm(path(times),axis=0)
    j=int(np.argmin(r))
    if j==0 or j==len(r)-1:
        return dict(minimum_kpc=float(r[j]),lookback_gyr=float(times[j]*UNIT))
    opt=minimize_scalar(lambda t:np.linalg.norm(path(t)),method="bounded",
                        bounds=(times[j-1],times[j+1]),options=dict(xatol=1e-11))
    return dict(minimum_kpc=float(opt.fun),lookback_gyr=float(opt.x*UNIT))


def frozen_trajectory(orbit,pos,vel,mass,core,active):
    n=len(mass)
    xy=pos[4]-pos[1]
    vv=vel[4]-vel[1]
    def rhs(t,y):
        r=y[:3]
        loc=orbit.sol(t)[:3*n].reshape(n,3)
        g=SKY.at(t)[2]*r-G*mass[1]*r/(r@r+core[1]**2+core[4]**2)**1.5
        for j in active:
            p=loc[j]-loc[1]
            d=p-r
            g+=G*mass[j]*(d/(d@d+core[j]**2+core[4]**2)**1.5-p/(p@p+core[j]**2+core[1]**2)**1.5)
        return np.r_[y[3:],g]
    traj=solve_ivp(rhs,(0.,11./UNIT),np.r_[xy,-vv],method="DOP853",rtol=1e-11,atol=2e-9,
                   max_step=.04,dense_output=True)
    if not traj.success:raise ArithmeticError(traj.message)
    return lambda t:traj.sol(t)[:3]


def relative_path(absolute):
    return lambda t:absolute.sol(t)[12:15]-absolute.sol(t)[3:6]


def main():
    obs=json.loads((MEASUREMENTS/"measurements.json").read_text())
    z=np.vstack((np.zeros(12),quasi_normals(10,12,193003)))
    pos,vel,dd=m33_phases(obs,z,"Santos2023")
    m,c=potential(2.,4.,True);m[2]=3e11
    d,_=integrate(pos,vel,m,c,0.,3520)
    selected=np.flatnonzero(d[0,1:]<300.)+1
    if len(selected)!=2:raise ArithmeticError("Preselected orbit count changed")
    out=[]
    for i in selected:
        p,v=pos[:,i],vel[:,i]
        absolute=absolute_solution(p,v,m,c,0.)
        rel=relative_path(absolute)
        baseline=closest(rel)
        details=adaptive(p,v,m,c,0.,details=True)
        keep={"all":tuple(SOURCES.values()),"without_MW":(2,3),"without_M33":(0,3),
              "without_LMC":(0,2),"M33_only":(2,),"no_external":()}
        fixed={}
        for key,included in keep.items():
            test=frozen_trajectory(absolute,p,v,m,c,included)
            fixed[key]=dict(ancient=closest(test),whole=closest(test,0.,11.))
            if key=="all":
                times=np.linspace(0,11./UNIT,701)
                err=np.linalg.norm(test(times)-rel(times),axis=0).max()
                if err>1e-4:raise ArithmeticError(("Frame or source mismatch",err))
        live={}
        for name,j in SOURCES.items():
            altered=m.copy();altered[j]=0.
            test=relative_path(absolute_solution(p,v,altered,c,0.))
            live["without_"+name]=dict(ancient=closest(test),whole=closest(test,0.,11.))
        tuc=obs["galaxies"]["Tucana"]
        inputs={key:tuc[key][0]+tuc[key][1]*z[i,k] for k,key in enumerate(("D_kpc","pm_east_masyr","pm_north_masyr","vlos_kms"))}
        out.append(dict(index=int(i),sobol_z=z[i].tolist(),tucana_measurements=inputs,
                        m33_distance_kpc=dd[i],baseline=baseline,baseline_details=details,
                        all_sources_max_trajectory_error_kpc=float(err),fixed_worldlines=fixed,recomputed_worldlines=live))
        print(i,baseline,[(k,round(vv["ancient"]["minimum_kpc"],2)) for k,vv in fixed.items()],
              [(k,round(vv["ancient"]["minimum_kpc"],2)) for k,vv in live.items()],flush=True)
    mw=all(r["fixed_worldlines"]["without_MW"]["ancient"]["minimum_kpc"]>=300. for r in out)
    m33=any(r["fixed_worldlines"]["without_M33"]["ancient"]["minimum_kpc"]<300. for r in out)
    (OUT/"m33_force_removal.json").write_text(json.dumps(dict(protocol="256b777",candidate_count=len(out),
        mw_removal_eliminates_both=bool(mw),m33_removal_preserves_at_least_one=bool(m33),candidates=out),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
