"""Move measurements to later dates at fixed exposure and observatory counts."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import date
import hashlib
from multiprocessing import get_context

import numpy as np

from atlas_l5_orbit import EPOCH, Planets
from comet_cohort_data import CACHE, OUT, day, load, namefile, save
from comet_cohort_orbit import Arc, evaluate, initial_fit
from comet_cohort_summary import contrast, proportion
from fit_atlas_l5 import Astrometry


def schedules(des, rows, anchor, target):
    days=np.array([(day(row)-anchor).days for _,row in rows])
    ids=np.array([i for i,_ in rows])
    stations=np.array([r[77:80] for _,r in rows])
    early=np.flatnonzero(days<=34)
    order=sorted(early,key=lambda i:(days[i],float(rows[i][1][23:32]),ids[i]))
    # If multiple sites report the final timestamp, choose its lowest MPC line.
    final=min((i for i in early if days[i]==days[order[-1]] and rows[i][1][23:32]==rows[order[-1]][1][23:32]),key=lambda i:ids[i])
    protect=set(target)|{ids[order[0]],ids[final]}
    pairs=[]
    for site in sorted(set(stations[early])):
        src=np.array([i for i in early if stations[i]==site and ids[i] not in protect],dtype=int)
        dest=np.flatnonzero((stations==site)&(days>=35)&(days<=82))
        m=min(len(src)//2,len(dest))
        if m:
            pairs.append((src,dest,m))
    replacements=sum(m for _,_,m in pairs)
    if replacements<5:
        return [],"fewer_than_five_same_station_substitutions",replacements
    draws=[]
    for k in range(8):
        seed=int(hashlib.sha256(f"same-count|{des}|{k}".encode()).hexdigest()[:16],16)
        rng=np.random.Generator(np.random.PCG64(seed))
        for _ in range(100):
            removed,added=[],[]
            for src,dest,m in pairs:
                removed.extend(rng.choice(src,m,replace=False))
                added.extend(rng.choice(dest,m,replace=False))
            ix=np.array(sorted((set(early)-set(removed))|set(added)))
            if len(set(days[added]))>=2 and np.ptp(days[ix])>=50:
                if len(ix)!=len(early) or Counter(stations[ix])!=Counter(stations[early]) or not protect<=set(ids[ix]):
                    raise ValueError("Fixed-count design invariant failed")
                draws.append(ix)
                break
        else:
            return [],"later_date_or_span_coverage",replacements
    return draws,"eligible",replacements


def init(stage):
    global PLANETS, SITES, DATA, ROSTER, FROZEN
    PLANETS=Planets(last="2026-12-01")
    SITES=load(OUT/"stations.json")
    DATA=load(OUT/("training.json.gz" if stage=="fit" else "holdout.json.gz"))
    ROSTER=load(OUT/"roster.json")["candidates"]
    FROZEN=None if stage=="fit" else load(OUT/"fixed_count_states.json.gz")


def fit(des):
    fn=namefile(des)+".json.gz"
    cache=CACHE/"fixed_count_fits"/fn
    if cache.exists():
        return load(cache)
    orig=load(OUT/"fits"/fn)["short"]
    targets=[r["mpc_line"] for r in orig["ranked"]]
    rows=DATA[des]
    draws,status,swapped=schedules(des,rows,date.fromisoformat(ROSTER[des]["anchor"]),targets)
    out={"status":status,"mpc_targets":targets,"n_swapped":swapped,"draws":[]}
    if draws:
        obs=Astrometry(PLANETS,[r for _,r in rows],SITES)
        for ix in draws:
            ids=[rows[i][0] for i in ix]
            weights=np.array([.1 if line in targets else 1. for line in ids])
            times=obs.t[ix]
            epoch=times[np.argmin(abs(times-(min(times)+max(times))/2))]
            arc=Arc(PLANETS,obs,ix,epoch)
            try:
                base,_=initial_fit(arc)
                down=arc.fit(base,weights=weights)
                rec={"epoch_jd_tdb":float(epoch+EPOCH),"ordinary":base.tolist(),"downweight":down.tolist()}
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
                rec={"failure":str(e)}
                out["status"]="fit_failure"
            out["draws"].append({"mpc_lines":ids,**rec})
    save(cache,out)
    return out


def score(des):
    frozen=FROZEN[des]
    if frozen["status"]!="eligible":
        return {"status":frozen["status"],"n_swapped":frozen["n_swapped"]}
    rows=DATA[des]
    obs=Astrometry(PLANETS,[r for _,r in rows],SITES)
    ix=np.arange(len(rows))
    results=[]
    for f in frozen["draws"]:
        epoch=f["epoch_jd_tdb"]-EPOCH
        arc=Arc(PLANETS,obs,ix,epoch)
        residual,_=evaluate(PLANETS,obs,ix,epoch,[f["ordinary"],f["downweight"]],tol=4e-12)
        o,w=(arc.means(r) for r in residual)
        med=lambda arr:float(np.median(np.linalg.norm(arr,axis=1)))
        results.append({"displacement_arcsec":med(w-o),**contrast(med(o),med(w))})
    return {"status":"scored","draws":results}


def describe(rows):
    after=np.array([np.median([d["displacement_arcsec"] for d in r["draws"]]) for r in rows])
    before=np.array([r["short_displacement"] for r in rows])
    ratio=before/after
    rng=np.random.default_rng(20261129)
    return {"n":len(rows),"smaller_after":proportion(int(sum(after<before)),len(rows)),
            "median_short_displacement":float(np.median(before)),"median_later_coverage_displacement":float(np.median(after)),
            "median_paired_ratio":float(np.median(ratio)),"paired_ratio_bootstrap95":np.quantile(
                np.median(rng.choice(ratio,size=(10000,len(rows))),axis=1),[.025,.975]).tolist(),
            **{c:{"original_count":sum(r["short_"+c] for r in rows),
                  "mean_fraction_per_draw":float(np.mean([sum(d[c] for d in r["draws"]) for r in rows])/8),
                  "mean_comets_per_draw":sum(sum(d[c] for d in r["draws"]) for r in rows)/8,
                  "per_draw_counts":[sum(r["draws"][i][c] for r in rows) for i in range(8)]}
               for c in ("practical_gain","practical_harm")}}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=("fit","score"))
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    names=[d for d,v in load(OUT/"roster.json")["candidates"].items() if v["status"]=="selected" and v["short_eligible"]]
    if args.stage=="fit":
        (CACHE/"fixed_count_fits").mkdir(exist_ok=True,parents=True)
    tab={}
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("spawn"),initializer=init,initargs=(args.stage,)) as pp:
        fs={pp.submit(fit if args.stage=="fit" else score,d):d for d in names}
        for i,f in enumerate(as_completed(fs),1):
            tab[fs[f]]=f.result()
            if i%10==0:
                print(i,len(names),flush=True)
    tab={d:tab[d] for d in names}
    if args.stage=="fit":
        save(OUT/"fixed_count_states.json.gz",tab)
    else:
        same=load(OUT/"same_rows_scores.json")["comets"]
        good={}
        for d,r in tab.items():
            if r["status"]=="scored":
                r.update(short_displacement=same[d]["displacement34"],
                         short_practical_gain=same[d]["short"]["practical_gain"],short_practical_harm=same[d]["short"]["practical_harm"])
                good[d]=r
        result={"status_counts":dict(Counter(r["status"] for r in tab.values())),"all":describe(list(good.values())),
                "by_era":{era:describe([r for d,r in good.items() if (int(d[2:6])<=2020)==older])
                          for older,era in [(True,"2018–2020"),(False,"2021–2023")]},"comets":tab}
        save(OUT/"fixed_count_scores.json.gz",result)
        save(OUT/"fixed_count_summary.json",{k:v for k,v in result.items() if k!="comets"})


if __name__=="__main__":
    main()
