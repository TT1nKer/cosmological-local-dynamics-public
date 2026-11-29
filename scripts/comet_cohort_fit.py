"""Fit exclusively the training file. Freeze these forecasts before scoring any later data."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import date
from multiprocessing import get_context
import hashlib
import traceback

import numpy as np

from atlas_l5_orbit import ARCSEC, C, DAY, EPOCH, Planets
from comet_cohort_data import OUT, coverage, enough, load, namefile, save
from comet_cohort_orbit import Arc, SCALE, Trajectories, evaluate, initial_fit
from fit_atlas_l5 import Astrometry


def control_sets(des, n, k):
    seed = int(hashlib.sha256(("control|" + des).encode()).hexdigest()[:16], 16)
    rng = np.random.Generator(np.random.PCG64(seed))
    result = []
    while len(result) < 39:
        subset = tuple(sorted(rng.choice(n, k, replace=False).tolist()))
        if subset not in result:
            result.append(subset)
    return np.array(result)


def correction(r, j, w):
    a = (j*np.sqrt(w)[:,None,None]).reshape(-1,6)/SCALE
    b = (r*np.sqrt(w)[:,None]).ravel()
    return np.linalg.lstsq(a,-b,rcond=None)[0]/SCALE


def controls(arc, base, r0, j0, draws):
    weights=np.ones((len(draws),len(r0)))
    weights[np.arange(len(draws))[:,None],draws]=.1
    solutions=[]
    worst=0.
    for start in range(0,len(draws),13):
        chunk=weights[start:start+13]
        states=np.array([base+correction(r0,j0,w) for w in chunk])
        for iteration in range(4):
            residual,jac=evaluate(arc.planets,arc.obs,arc.indices,arc.epoch,states,jac=True)
            change=np.array([correction(r,j,w) for r,j,w in zip(residual,jac,chunk)])
            step=np.max(np.abs(change*SCALE),axis=1)
            states+=change
            if max(step)<8e-11:
                break
        for i in np.flatnonzero(step>=8e-11):
            states[i]=arc.fit(states[i],weights=chunk[i])
        worst=max(worst,float(max(step)))
        solutions.extend(states.tolist())
    return solutions,worst


def arc_fit(planets, obs, ix, lines, des, primary=False):
    times=obs.t[ix]
    epoch=times[np.argmin(abs(times-(max(times)+min(times))/2))]
    arc=Arc(planets,obs,ix,epoch)
    base,init=initial_fit(arc)
    r0,j0=arc.ordinary_data(base)
    pilot=arc.fit(base,group=True,robust=True)
    pres,_=arc.ordinary_data(pilot,False)
    pn=np.linalg.norm(pres,axis=1)
    k=min(5,max(1,len(ix)//20))
    order=np.lexsort((lines[ix],-pn))[:k]
    w=np.ones(len(ix))
    w[order]=.1
    reduced=arc.fit(base,weights=w)
    states={"ordinary":base.tolist(),"downweight":reduced.tolist()}
    qmat,tri=np.linalg.qr(j0.reshape(-1,6)/SCALE,mode="reduced")
    if np.linalg.matrix_rank(tri)<6:
        raise RuntimeError("Rank deficient early design matrix")
    h=(qmat**2).sum(axis=1).reshape(-1,2).sum(axis=1)
    ranks=[]
    for i in order:
        ii=ix[i]
        ranks.append({"mpc_line":int(lines[ii]),"station_night":str(obs.groups[ii]),
                      "offset_east_north_arcsec":pres[i].tolist(),"residual_arcsec":float(pn[i]),
                      "relative_leverage":float(h[i]*len(ix)/6),
                      "days_to_nearest_arc_end":float(min(times[i]-min(times), max(times)-times[i]))})
    out={"epoch_jd_tdb":float(epoch+EPOCH),"n":len(ix),"groups":len(arc.labels),"k":k,"ranked":ranks,
         "top_median_residual_arcsec":float(np.median(pn[order])),
         "top_mean_relative_leverage":float(np.mean(h[order])*len(ix)/6),
         "top_distinct_station_nights":len(set(obs.groups[ix[order]])),
         "top_within_three_days_of_either_end":int(sum(r["days_to_nearest_arc_end"]<=3 for r in ranks)),
         "training_ordinary_rms_per_axis_arcsec":float(np.sqrt(np.mean(r0**2))),
         "training_ordinary_median_exposure_arcsec":float(np.median(np.linalg.norm(r0,axis=1))),
         "scaled_design_condition_number":float(np.linalg.cond(tri)),"angles_only_initialization":init,"states":states}
    if primary:
        w[order]=0.
        states.update(delete=arc.fit(reduced,weights=w).tolist(),soft_exposure=arc.fit(base,robust=True).tolist(),
                      ordinary_night=arc.fit(base,group=True).tolist(),soft_night=pilot.tolist())
        draws=control_sets(des,len(ix),k)
        values,worst=controls(arc,base,r0,j0,draws)
        out["controls"]=[{"mpc_lines":lines[ix[row]].tolist(),"state":state} for row,state in zip(draws,values)]
        out["max_last_control_correction_in_scaled_units"]=worst
    return out


def init_worker(refit=False):
    global PLANETS, EARLY, STATIONS, ROSTER, REFIT
    REFIT=refit
    PLANETS=Planets(last="2026-12-01")
    EARLY=load(OUT/"training.json.gz")
    STATIONS=load(OUT/"stations.json")
    ROSTER=load(OUT/"roster.json")["candidates"]


def forecast_agreement(planets, primary, anchor):
    utc = anchor.toordinal()+1721424.5+365.5
    tt = utc+69.184/DAY
    g = np.deg2rad(357.53+.9856003*(tt-2451545))
    tdb = tt+(.001657*np.sin(g)+.000022*np.sin(2*g))/DAY
    t = np.array([tdb-EPOCH])
    earth=planets.direct(399,tdb)[0]
    states=[primary["states"][key] for key in ("ordinary","downweight","soft_night")]
    tr=Trajectories(planets,primary["epoch_jd_tdb"]-EPOCH,states,t)
    directions=[]
    for j in range(3):
        emit=t.copy()
        for _ in range(5):
            rel=tr.at(emit,j)[0,:3]-earth
            emit=t-np.linalg.norm(rel)/C
        directions.append(rel/np.linalg.norm(rel))
    def angle(u,v):
        return float(ARCSEC*np.arctan2(np.linalg.norm(np.cross(u,v)),u@v))
    o,w,p=directions
    ow,op,wp=angle(o,w),angle(o,p),angle(w,p)
    return {"utc_jd":utc,"ordinary_downweight_arcsec":ow,"ordinary_pilot_arcsec":op,
            "downweight_pilot_arcsec":wp,"select_downweight":bool(ow>=.1 and wp<op)}


def fit_one(des):
    path=OUT/"fits"/(namefile(des)+".json.gz")
    if not REFIT and path.exists() and load(path).get("status")=="fit":
        return des,"cached"
    rows=EARLY[des]
    obs=Astrometry(PLANETS,[s for _,s in rows],STATIONS)
    lines=np.array([i for i,_ in rows])
    anchor=date.fromisoformat(ROSTER[des]["anchor"])
    days=np.array([(date.fromisoformat(s)-anchor).days for s in obs.nights])
    all_ix=np.arange(len(lines))
    result={"designation":des,"status":"fit"}
    try:
        result["primary"]=arc_fit(PLANETS,obs,all_ix,lines,des,True)
        result["forecast_agreement"]=forecast_agreement(PLANETS,result["primary"],anchor)
    except Exception:
        result.update(status="numerical_failure",failure=traceback.format_exc())
        save(path,result)
        return des,result["status"]
    if ROSTER[des]["short_eligible"]:
        try:
            result["short"]=arc_fit(PLANETS,obs,all_ix[days<=34],lines,des)
        except Exception:
            result["short_failure"]=traceback.format_exc()
    inner=all_ix[days<=55]
    validation=all_ix[(days>=56)&(days<=82)]
    gate={"select_downweight":False,"status":"insufficient_internal_coverage"}
    if enough(coverage([rows[i] for i in inner]),(25,6,8,2,20)) and len(set(obs.groups[validation]))>=3 and len(set(days[validation]))>=2:
        try:
            train=arc_fit(PLANETS,obs,inner,lines,des)
            epoch=train["epoch_jd_tdb"]-EPOCH
            val=Arc(PLANETS,obs,validation,epoch)
            rr,_=evaluate(PLANETS,obs,validation,epoch,list(train["states"].values()))
            e0,ew=[float(np.median(np.linalg.norm(val.means(z),axis=1))) for z in rr]
            gate={"status":"evaluated","ordinary_arcsec":e0,"downweight_arcsec":ew,"validation_groups":len(val.labels),
                  "select_downweight":bool(e0>=1.25*ew and e0-ew>=.5),"inner_fit":train}
        except Exception:
            gate.update(status="numerical_failure",failure=traceback.format_exc())
    result["gate"]=gate
    save(path,result)
    return des,"fit"+(" short failure" if "short_failure" in result else "")+" "+gate["status"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--refit",action="store_true",help="Recompute even when a frozen fit is present")
    parser.add_argument("objects",nargs="*")
    args=parser.parse_args()
    (OUT/"fits").mkdir(exist_ok=True)
    names=args.objects or load(OUT/"roster.json")["selected"]
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("spawn"),initializer=init_worker,
                             initargs=(args.refit,)) as pool:
        pending=[pool.submit(fit_one,des) for des in names]
        for i,f in enumerate(as_completed(pending),1):
            print(i,len(names),*f.result(),flush=True)


if __name__=="__main__":
    main()
