"""Independent scalar integration, finite-difference refits and descriptive checks on individual cases."""

from datetime import date
import numpy as np
from scipy.optimize import least_squares

from atlas_l5_orbit import ARCSEC, C, EPOCH, Planets, propagate
from comet_cohort_data import OUT, key, load, namefile, save
from fit_atlas_l5 import Astrometry, group_means


def offsets(planets,obs,epoch,state):
    t=obs.t
    spans={}
    for before,bound in [(True,min(t)-1),(False,max(t)+.01)]:
        if (bound<epoch)==before:
            spans[before]=propagate(planets,state,epoch,bound,max_step=10,tol=4e-13,dense=True).sol
    t1=t.copy()
    for _ in range(5):
        pos=np.empty_like(obs.observers)
        for before,sol in spans.items():
            mask=(t1<epoch) if before else (t1>=epoch)
            if any(mask):
                pos[mask]=sol(t1[mask])[:3].T
        rel=pos-obs.observers
        t1=t-np.linalg.norm(rel,axis=1)/C
    xyz=np.stack([np.sum(rel*v,axis=1) for v in (obs.east,obs.north,obs.observed)],axis=1)
    return np.arctan2(xyz[:,:2],xyz[:,2:])*ARCSEC


def run_case(planets, des, early, future, stations, roster):
    fn=namefile(des)+".json.gz"
    f=load(OUT/"fits"/fn)["primary"]
    sci=load(OUT/"scores"/fn)["primary"]["estimators"]
    epoch=f["epoch_jd_tdb"]-EPOCH
    obs=Astrometry(planets,[r for _,r in early],stations)
    late=Astrometry(planets,[r for _,r in future],stations)
    ind={line:i for i,(line,_) in enumerate(early)}
    indices=[ind[a["mpc_line"]] for a in f["ranked"]]
    scale=np.array([1.,1.,1.,50.,50.,50.])
    scores={}
    for label,changed in (("ordinary",[]),("downweight",indices),("control_0",[ind[i] for i in f["controls"][0]["mpc_lines"]])):
        w=np.ones(len(early))
        w[changed]=np.sqrt(.1)
        def objective(x):
            return (w[:,None]*offsets(planets,obs,epoch,x/scale)).ravel()
        start=np.array(f["states"]["ordinary"])*scale
        sol=least_squares(objective,start,jac="3-point",x_scale="jac",ftol=1e-11,xtol=1e-12,max_nfev=30)
        if not sol.success:
            raise RuntimeError(sol.message)
        residual=offsets(planets,late,epoch,sol.x/scale)
        value=float(np.median(np.linalg.norm(group_means(late.groups,residual)[1],axis=1)))
        scores[label]={"refit_median_arcsec":value,"primary_median_arcsec":sci[label]["median"],
                       "difference_arcsec":value-sci[label]["median"]}
    pilot=offsets(planets,obs,epoch,np.array(f["states"]["soft_night"]))
    labels,means=group_means(obs.groups,pilot)
    to_day=lambda lab:date.fromisoformat(lab[:10]).toordinal()
    records=[]
    for rk in f["ranked"]:
        ii=ind[rk["mpc_line"]]
        peers=[(tag,m) for tag,m in zip(labels,means) if tag[-3:]!=obs.stations[ii] and abs(to_day(tag)-to_day(obs.groups[ii]))<=3]
        unit=pilot[ii]/np.linalg.norm(pilot[ii])
        records.append({"mpc_line":rk["mpc_line"],"station_night":str(obs.groups[ii]),"residual_arcsec":float(np.linalg.norm(pilot[ii])),
                        "independent_station_nights_within_3d":len(peers),
                        "median_peer_offset_projected_on_this_residual_arcsec":float(np.median([m@unit for _,m in peers])) if peers else None})
    return {"estimator_crosscheck":scores,"nearby_stations_for_selected_rows":records}


def main():
    s=load(OUT/"summary.json")
    ordered=sorted(s["comets"],key=lambda r:r["ratio"])
    extremes=[ordered[0]["designation"],ordered[-1]["designation"]]
    names=extremes+[min((r["designation"] for r in ordered if r["era"]==era),key=key) for era in ("2018–2020","2021–2023")]
    early,future,sites,roster=[load(OUT/name) for name in ("training.json.gz","holdout.json.gz","stations.json","roster.json")]
    p=Planets(last="2026-12-01",step=.5)
    report={}
    for des in dict.fromkeys(names):
        report[des]=run_case(p,des,early[des],future[des],sites,roster)
    save(OUT/"numerical_audit.json",report)


if __name__=="__main__":
    main()
