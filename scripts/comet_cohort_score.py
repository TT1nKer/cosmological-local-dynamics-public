"""Score frozen forecasts against subsequent MPC positions, with one vote per comet."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import date
from multiprocessing import get_context

import numpy as np

from atlas_l5_orbit import EPOCH, Planets
from comet_cohort_data import OUT, load, namefile, save
from comet_cohort_orbit import Arc, evaluate
from fit_atlas_l5 import Astrometry


def report(offsets, dates):
    norm=np.linalg.norm(offsets,axis=1)
    return {"median":float(np.median(norm)), "p90":float(np.quantile(norm,.9)),
            "days180_364":float(np.median(norm[dates<=364])) if np.any(dates<=364) else None,
            "days365_540":float(np.median(norm[dates>=365])) if np.any(dates>=365) else None}


def score_forecasts(planets,obs,train,anchor):
    epoch=train["epoch_jd_tdb"]-EPOCH
    ix=np.arange(len(obs.t))
    arc=Arc(planets,obs,ix,epoch)
    dates=np.array([(date.fromisoformat(l[:10])-anchor).days for l in arc.labels])
    if min(dates)<180 or max(dates)>540:
        raise ValueError("Unexpected held-out observation date")
    items=list(train["states"].items())+[("control_"+str(i),s["state"]) for i,s in enumerate(train.get("controls",[]))]
    results,nightly={},{}
    for i in range(0,len(items),12):
        batch=items[i:i+12]
        errors,_=evaluate(planets,obs,ix,epoch,[s for _,s in batch],tol=4e-12)
        for (label,_),r in zip(batch,errors):
            means=arc.means(r)
            results[label]=report(means,dates)
            if label in ("ordinary","downweight","soft_night"):
                nightly[label]=means.tolist()
    return {"estimators":results,"station_nights":arc.labels.tolist(),"mean_east_north_arcsec":nightly}


def init_worker():
    global PLANETS, FUTURE, STATIONS, ROSTER
    PLANETS=Planets(last="2026-12-01")
    FUTURE=load(OUT/"holdout.json.gz")
    STATIONS=load(OUT/"stations.json")
    ROSTER=load(OUT/"roster.json")["candidates"]


def score_one(des):
    name=namefile(des)+".json.gz"
    forecast=load(OUT/"fits"/name)
    if forecast["status"]!="fit":
        return des,forecast["status"]
    rows=FUTURE[des]
    obs=Astrometry(PLANETS,[s for _,s in rows],STATIONS)
    anchor=date.fromisoformat(ROSTER[des]["anchor"])
    result={"designation":des,"anchor":anchor.isoformat(),"held_out_exposures":len(rows)}
    for label in ("primary","short"):
        if label in forecast:
            result[label]=score_forecasts(PLANETS,obs,forecast[label],anchor)
    save(OUT/"scores"/name,result)
    return des,"scored"


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--era",choices=("older","newer","both"),default="both")
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    (OUT/"scores").mkdir(exist_ok=True)
    names=load(OUT/"roster.json")["selected"]
    names=[d for d in names if args.era=="both" or ((int(d[2:6])>=2021)==(args.era=="newer"))]
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("spawn"),initializer=init_worker) as pool:
        jobs=[pool.submit(score_one,d) for d in names]
        for i,f in enumerate(as_completed(jobs),1):
            print(i,len(names),*f.result(),flush=True)


if __name__=="__main__":
    main()
