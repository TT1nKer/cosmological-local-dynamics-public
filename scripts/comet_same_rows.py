"""Hold individual record IDs fixed while extending the observation arc."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
from scipy.stats import binomtest

from atlas_l5_orbit import EPOCH, Planets
from comet_cohort_data import OUT, load, namefile, save
from comet_cohort_orbit import Arc
from comet_cohort_summary import contrast, paired_counts, proportion
from fit_atlas_l5 import Astrometry


def init(stage):
    global PLANETS, SITES, DATA, FROZEN
    PLANETS=Planets(last="2026-12-01")
    SITES=load(OUT/"stations.json")
    DATA=load(OUT/("training.json.gz" if stage=="fit" else "holdout.json.gz"))
    FROZEN=None if stage=="fit" else load(OUT/"same_rows_states.json")


def fit(des):
    frozen=load(OUT/"fits"/(namefile(des)+".json.gz"))
    epoch=frozen["primary"]["epoch_jd_tdb"]-EPOCH
    rows=DATA[des]
    arc=Arc(PLANETS,Astrometry(PLANETS,[r for _,r in rows],SITES),np.arange(len(rows)),epoch)
    selected=set(r["mpc_line"] for r in frozen["short"]["ranked"])
    w=np.array([.1 if i in selected else 1. for i,_ in rows])
    if np.count_nonzero(w==.1)!=len(selected):
        raise ValueError("Every short-arc record must occur exactly once in the extended arc")
    initial=np.array(frozen["primary"]["states"]["ordinary"])
    state=arc.fit(initial,weights=w)
    return {"epoch_jd_tdb":epoch+EPOCH,"same_mpc_lines":sorted(selected),"state":state.tolist()}


def median_norm(x):
    return float(np.median(np.linalg.norm(x,axis=1)))


def score(des):
    from comet_cohort_orbit import evaluate
    state=FROZEN[des]
    old=load(OUT/"scores"/(namefile(des)+".json.gz"))
    raw=DATA[des]
    obs=Astrometry(PLANETS,[r for _,r in raw],SITES)
    epoch=state["epoch_jd_tdb"]-EPOCH
    arc=Arc(PLANETS,obs,np.arange(len(raw)),epoch)
    err,_=evaluate(PLANETS,obs,arc.indices,epoch,np.array(state["state"]),tol=4e-12)
    after=arc.means(err[0])
    if arc.labels.tolist()!=old["primary"]["station_nights"] or arc.labels.tolist()!=old["short"]["station_nights"]:
        raise ValueError("The two arcs require identical later station-nights")
    ordinary82=np.array(old["primary"]["mean_east_north_arcsec"]["ordinary"])
    short=old["short"]["mean_east_north_arcsec"]
    ordinary34,weighted34=(np.array(short[k]) for k in ("ordinary","downweight"))
    d34=median_norm(ordinary34-weighted34)
    d82=median_norm(ordinary82-after)
    return {"station_nights":len(after),"displacement34":d34,"displacement82":d82,
            "paired_displacement_ratio":d34/d82 if d82 else None,
            "short":contrast(median_norm(ordinary34),median_norm(weighted34)),
            "extended":contrast(median_norm(ordinary82),median_norm(after))}


def describe(rows):
    zeros=sum(r["displacement82"]==0 for r in rows)
    ties=sum(r["displacement34"]==r["displacement82"] for r in rows)
    larger=sum(r["displacement34"]>r["displacement82"] for r in rows)
    ratios=[r["paired_displacement_ratio"] for r in rows if r["paired_displacement_ratio"] is not None]
    indicators=[[r[k]["practical_harm"] for r in rows] for k in ("short","extended")]
    rng=np.random.default_rng(20261129)
    return {"n":len(rows),"larger_short_displacement":proportion(larger,len(rows)),"equal_displacement":ties,
            "zero_long_displacement":zeros,"displacement_paired_sign_p":float(binomtest(larger,len(rows)-ties).pvalue),
            "median_displacement34_arcsec":float(np.median([r["displacement34"] for r in rows])),
            "median_displacement82_arcsec":float(np.median([r["displacement82"] for r in rows])),
            "median_paired_ratio":float(np.median(ratios)),
            "median_paired_ratio_bootstrap95":np.quantile(np.median(rng.choice(ratios,size=(10000,len(ratios))),axis=1),[.025,.975]).tolist(),
            "practical_gains_short_long":[sum(r[k]["practical_gain"] for r in rows) for k in ("short","extended")],
            "practical_harms_short_long":[sum(a) for a in indicators],
            "matched_harm":paired_counts(*indicators)}


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("stage",choices=("fit","score"))
    args.add_argument("--workers",type=int,default=6)
    args=args.parse_args()
    roster=load(OUT/"roster.json")
    names=[d for d in roster["selected"] if roster["candidates"][d]["short_eligible"]]
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("spawn"),initializer=init,initargs=(args.stage,)) as pool:
        tab=dict(zip(names,pool.map(fit if args.stage=="fit" else score,names)))
    if args.stage=="fit":
        save(OUT/"same_rows_states.json",tab)
    else:
        result={"comets":tab,"all":describe(list(tab.values())),"by_era":{}}
        for older,era in [(True,"2018–2020"),(False,"2021–2023")]:
            rows=[r for d,r in tab.items() if (int(d[2:6])<=2020)==older]
            if rows:
                result["by_era"][era]=describe(rows)
        save(OUT/"same_rows_scores.json",result)


if __name__=="__main__":
    main()
