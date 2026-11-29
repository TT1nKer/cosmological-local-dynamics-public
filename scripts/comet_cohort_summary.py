"""Comet-level registered effect sizes, subgroup predictions and gate decisions."""

from collections import Counter
from math import sqrt

import numpy as np
from scipy.stats import binomtest, fisher_exact

from comet_cohort_data import OUT, load, namefile, save


def interval(k,n):
    if not n:
        return None
    z=1.95996398454
    p=k/n
    denom=1+z*z/n
    center=(p+z*z/(2*n))/denom
    radius=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/denom
    return [max(0.,center-radius),min(1.,center+radius)]


def proportion(k,n):
    return {"count":int(k),"denominator":int(n),"fraction":k/n if n else None,"wilson95":interval(k,n)}


def contrast(e0, ew, controls=()):
    random=np.asarray(controls)
    better=int(np.sum(ew<random))
    worse=int(np.sum(ew>random))
    benefit=e0>=2*ew and e0-ew>=5
    backfire=ew>=2*e0 and ew-e0>=5
    return {"ordinary":e0,"downweight":ew,"ratio":e0/ew,"signed_improvement_arcsec":e0-ew,
            "practical_gain":bool(e0>=1.25*ew and e0-ew>=1),
            "practical_harm":bool(ew>=1.25*e0 and ew-e0>=1),
            "twofold_5arcsec_gain":benefit,"twofold_5arcsec_harm":backfire,
            "strong_gain":bool(benefit and better>=38) if len(random) else None,
            "strong_harm":bool(backfire and worse>=38) if len(random) else None,
            "controls_beaten":better if len(random) else None,"controls_better_than_target":worse if len(random) else None}


def records(designations=None):
    records=[]
    roster=load(OUT/"roster.json")
    for des in roster["selected"]:
        if designations is not None and des not in designations:
            continue
        fn=namefile(des)+".json.gz"
        f=load(OUT/"fits"/fn)
        if f["status"]!="fit":
            continue
        s=load(OUT/"scores"/fn)
        p=s["primary"]["estimators"]
        e0,ew=p["ordinary"]["median"],p["downweight"]["median"]
        fit=f["primary"]
        row={"designation":des,"era":"2021–2023" if int(des[2:6])>=2021 else "2018–2020",
             **contrast(e0,ew,[p["control_"+str(i)]["median"] for i in range(39)]),
             "n":fit["n"],"k":fit["k"],"test_groups":len(s["primary"]["station_nights"]),
             "later_exposures":s["held_out_exposures"],"outlier":fit["top_median_residual_arcsec"],
             "leverage":fit["top_mean_relative_leverage"],"early_gate":f["gate"]["select_downweight"],
             "early_gate_status":f["gate"]["status"],"direction_gate":f["forecast_agreement"]["select_downweight"],
             "top_nights":fit["top_distinct_station_nights"],"top_edge":fit["top_within_three_days_of_either_end"],
             "scores":{key:val for key,val in p.items() if not key.startswith("control_")}}
        if "short" in s:
            q=s["short"]["estimators"]
            row["short"]=contrast(q["ordinary"]["median"],q["downweight"]["median"])
        records.append(row)
    return records


ENDPOINTS=["practical_gain","practical_harm","twofold_5arcsec_gain","twofold_5arcsec_harm","strong_gain","strong_harm"]


def paired_counts(a,b):
    n10=sum(x and not y for x,y in zip(a,b))
    n01=sum(y and not x for x,y in zip(a,b))
    return {"first_only":n10,"second_only":n01,
            "mcnemar_exact_two_sided_p":binomtest(n10,n10+n01,.5).pvalue if n10+n01 else 1.}


def ratios(rows):
    r=np.asarray([row["ratio"] for row in rows])
    return {"n":len(rows),
            "median_ratio":float(np.median(r)) if len(r) else None,
            "median_log_ratio":float(np.median(np.log(r))) if len(r) else None,
            **{k:proportion(sum(bool(x[k]) for x in rows),sum(x[k] is not None for x in rows)) for k in ENDPOINTS}}


def gate_report(rows,key):
    chosen=[r for r in rows if r[key]]
    gains=[r for r in rows if r["practical_gain"]]
    harms=[r for r in rows if r["practical_harm"]]
    return {"selected":len(chosen),"selected_practical_gains":sum(r["practical_gain"] for r in chosen),
            "selected_practical_harms":sum(r["practical_harm"] for r in chosen),
            "fraction_of_all_gains_retained":proportion(sum(r[key] for r in gains),len(gains)),
            "fraction_of_all_harms_avoided":proportion(sum(not r[key] for r in harms),len(harms)),
            "median_error_per_comet":float(np.median([r["downweight"] if r[key] else r["ordinary"] for r in rows]))}


def three_arcsec(rows):
    groups={}
    for label,high in [("higher",True),("lower",False)]:
        g=[r for r in rows if (r["outlier"]>=3)==high]
        gain=sum(r["practical_gain"] for r in g)
        harm=sum(r["practical_harm"] for r in g)
        groups[label]={"n":len(g),"gains":gain,"harms":harm,"smaller_changes":len(g)-gain-harm,
                       "harm_among_practical_changes":proportion(harm,gain+harm)}
    high,low=groups["higher"],groups["lower"]
    informative=min(v["harm_among_practical_changes"]["denominator"] for v in groups.values())>=5
    test=(high["gains"]>=max(1,3*high["harms"]) and
          high["harms"]*(low["harms"]+low["gains"])<low["harms"]*(high["harms"]+high["gains"]))
    groups.update(informative=informative,registered_directions_met=bool(test),
                  fisher_two_sided_p=float(fisher_exact([[high["gains"],high["harms"]],
                                                         [low["gains"],low["harms"]]]).pvalue),
                  gains_retained=proportion(high["gains"],high["gains"]+low["gains"]),
                  harms_avoided=proportion(low["harms"],high["harms"]+low["harms"]))
    return groups


def by_group(rows):
    short=[r for r in rows if "short" in r]
    outlier={k:ratios([r for r in rows if (r["outlier"]>=2)==v]) for k,v in [("low",False),("high",True)]}
    lev={k:ratios([r for r in rows if (r["leverage"]>=2)==v]) for k,v in [("low",False),("high",True)]}
    def split_result(parts,endpoint):
        if min(v["n"] for v in parts.values())<5:
            return "small_group"
        return "observed_in_predicted_direction" if endpoint(parts["high"])>endpoint(parts["low"]) else "not_in_predicted_direction"
    comp={}
    for name in rows[0]["scores"]:
        vs=[r["scores"][name]["median"] for r in rows]
        effects=[contrast(r["ordinary"],v) for r,v in zip(rows,vs)]
        comp[name]={"median_error_per_comet":float(np.median(vs)),
                    "median_paired_ratio":float(np.median([x["ratio"] for x in effects])),
                    "practical_gain":sum(x["practical_gain"] for x in effects),"practical_harm":sum(x["practical_harm"] for x in effects)}
    short_results=[r["short"] for r in short]
    hi,lo=(lev[key]["practical_harm"] for key in ("high","low"))
    levy_p=float(fisher_exact([[hi["count"],hi["denominator"]-hi["count"]],
                               [lo["count"],lo["denominator"]-lo["count"]]]).pvalue)
    # Stratified by the pre-specified flag. These uncertainty calculations are descriptive.
    rng=np.random.default_rng(20261129)
    logs=[np.log([r["ratio"] for r in rows if (r["outlier"]>=2)==flag]) for flag in (True,False)]
    if all(len(v)>0 for v in logs):
        meds=[np.median(rng.choice(v,size=(10000,len(v)),replace=True),axis=1) for v in logs]
        ci=np.quantile(meds[0]-meds[1],[.025,.975]).tolist()
    else:
        ci=None
    return {"primary":ratios(rows),"large_residual_split":outlier,"relative_leverage_split":lev,
            "large_residual_median_log_ratio_high_minus_low_bootstrap95":ci,
            "leverage_harm_fisher_two_sided_p":levy_p,
            "large_residual_prediction":split_result(outlier,lambda v:v["median_log_ratio"]),
            "leverage_prediction":split_result(lev,lambda v:v["practical_harm"]["fraction"]),
            "matched_34day":ratios(short_results),"matched_82day":ratios(short),
            "paired_harm_34_first_82_second":paired_counts([r["practical_harm"] for r in short_results],[r["practical_harm"] for r in short]),
            "early_replay":gate_report(rows,"early_gate"),"direction_agreement":gate_report(rows,"direction_gate"),
            "three_arcsec":three_arcsec(rows),
            "replay_coverage":dict(Counter(r["early_gate_status"] for r in rows)),"estimators":comp}


def main():
    rows=records()
    roster=load(OUT/"roster.json")
    flow=Counter(r["status"] for r in roster["candidates"].values())
    summary={"catalog_candidates":len(roster["candidates"]),"screening":dict(flow),"selected":len(roster["selected"]),
             "completed":len(rows),"training_exposures":sum(r["n"] for r in rows),
             "test_exposures":sum(r["later_exposures"] for r in rows),"test_station_nights":sum(r["test_groups"] for r in rows),
             "all":by_group(rows), "by_discovery_era":{era:by_group([r for r in rows if r["era"]==era])
                                                      for era in sorted(set(r["era"] for r in rows))},
             "comets":sorted(rows,key=lambda r:r["designation"])}
    save(OUT/"summary.json",summary)
    lines=["# Later pointing error for each comet", "",
           "The errors are medians in arcseconds across held-out station-nights on days 180–540. "
           "A practical change requires a factor of at least 1.25 and a difference of at least 1 arcsec. "
           "The controls column counts random subsets with greater error than targeted downweighting, out of 39. "
           "The short pair uses days 0–34 for fitting and the same later nights.", "",
           "| Comet | Early positions | Targeted | Held station-nights | Equal | Downweighted | Practical result | Controls beaten | Short equal / downweighted |",
           "|---|---:|---:|---:|---:|---:|---|---:|---:|"]
    for r in summary["comets"]:
        s=r.get("short")
        short=f'{s["ordinary"]:.2f} / {s["downweight"]:.2f}' if s else "—"
        result="Improved" if r["practical_gain"] else "Worsened" if r["practical_harm"] else "Smaller change"
        lines.append(f'| {r["designation"]} | {r["n"]} | {r["k"]} | {r["test_groups"]} | '
                     f'{r["ordinary"]:.2f} | {r["downweight"]:.2f} | {result} | {r["controls_beaten"]} | {short} |')
    (OUT/"by_comet.md").write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    main()
