"""Prospective independent draw set for the source-removal results in heavy static halos."""
import json
import numpy as np
from check_tucana_m33_proximity import adaptive

from check_m33_force_removal import (MEASUREMENTS,OUT,absolute_solution,closest,frozen_trajectory,
                                    integrate,m33_phases,potential,quasi_normals,relative_path)

N = 8192
SEED = 760315


def consider(job):
    index,p,v,m,c,screen=job
    orbit=absolute_solution(p,v,m,c,0.)
    baseline=closest(relative_path(orbit))
    answer=dict(index_zero_based=index,screen_kpc=screen,baseline=baseline,
                passes=baseline["minimum_kpc"]<300.)
    if not answer["passes"]:
        return answer
    fixed={}
    for case,active in (("without_MW",(2,3)),("without_M33",(0,3)),("M33_only",(2,)),("all",(0,2,3))):
        fixed[case]=closest(frozen_trajectory(orbit,p,v,m,c,active))
    if abs(fixed["all"]["minimum_kpc"]-baseline["minimum_kpc"])>1e-5:
        raise ArithmeticError("Measured and reconstituted trajectories disagree")
    live={}
    for name,j in (("without_MW",0),("without_M33",2)):
        changed=m.copy()
        changed[j]=0
        live[name]=closest(relative_path(absolute_solution(p,v,changed,c,0.)))
    answer.update(fixed=fixed,live=live)
    return answer


def score(candidates):
    n=len(candidates)
    mw=sum(c["fixed"]["without_MW"]["minimum_kpc"]>=300 and c["live"]["without_MW"]["minimum_kpc"]>=300 for c in candidates)
    m33=np.zeros((2,2),dtype=int)
    for c in candidates:
        keep1=int(c["fixed"]["without_M33"]["minimum_kpc"]<300)
        keep2=int(c["live"]["without_M33"]["minimum_kpc"]<300)
        m33[keep1,keep2]+=1
    return dict(candidates=n,mw_removal_loses_both=mw,m33_matrix_fixed_live_retained=m33.tolist(),
                m33_only_passes=sum(c["fixed"]["M33_only"]["minimum_kpc"]<300 for c in candidates),
                mw_forecast=(5*mw>=4*n) if n>=8 else None,
                m33_reversal_forecast=bool(2*m33[0,1]>=n) if n>=8 else None)


def physical_details(out,obs):
    mass,cores=potential(2.,4.,True)
    mass[2]=3e11
    for report in out["models"]:
        for row in report["checked"]:
            if not row["passes"]:
                continue
            z=np.array(row["gaussian_input"]).reshape(1,-1)
            p,v,_=m33_phases(obs,z,report["pm_pair"])
            baseline=adaptive(p[:,0],v[:,0],mass,cores,0.,details=True)
            if abs(baseline["old_minimum_kpc"][0]-row["baseline"]["minimum_kpc"])>.05:
                raise ArithmeticError("Stored candidate disagrees with the independent orbit")
            pm=obs["galaxies"]["Tucana"]["pm_north_masyr"]
            row["tucana_north_pm_masyr"]=pm[0]+pm[1]*z[0,2]
            row["original_orbit_forces"]=baseline


def main():
    obs=json.loads((MEASUREMENTS/"measurements.json").read_text())
    z=quasi_normals(13,12,SEED)
    mass,cores=potential(2.,4.,True)
    mass[2]=3e11
    reports=[]
    for pm in ("Santos2023","supergiants2025"):
        pos,vel,_=m33_phases(obs,z,pm)
        screen=np.empty(N)
        for idx in np.array_split(np.arange(N),8):
            d,_=integrate(pos[:,idx],vel[:,idx],mass,cores,0.,1760)
            screen[idx]=d[0]
        # Independent solver covers every screened hit and both sides of the boundary.
        chosen=np.flatnonzero(screen<=310.)
        print(pm,"independent checks",len(chosen),flush=True)
        checked=[consider((int(i),pos[:,i],vel[:,i],mass,cores,float(screen[i]))) for i in chosen]
        passed=[p for p in checked if p["passes"]]
        for row in passed:
            row["gaussian_input"]=z[row["index_zero_based"]].tolist()
        err=max((abs(c["baseline"]["minimum_kpc"]-c["screen_kpc"]) for c in checked),default=None)
        if err is not None and err>=2.:
            raise ArithmeticError(("Screening threshold needs a wider independent check",pm,err))
        reports.append(dict(pm_pair=pm,adaptive_checked=len(checked),max_checked_distance_difference_kpc=err,
                            checked=checked,smallest_screened_kpc=float(screen.min()),score=score(passed)))
        print(pm,len(checked),score(passed),flush=True)
    out=dict(protocol="a056a4e",seed=SEED,draws_per_pm=N,models=reports)
    physical_details(out,obs)
    (OUT/"m33_replication.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
