"""Sample identity, chronological isolation and the orbit/weighting calculations."""

from datetime import date
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from comet_cohort_data import OUT, classify, day, halfmonth, key, load, namefile, packed


def test_fragment_identity_and_early_split():
    assert packed("C/2018 F4")=="K18F040"
    assert packed("C/2022 QE78")=="K22Q78E"
    assert packed("C/2019 LD2")=="K19L02D"
    assert halfmonth("C/2021 Y1")==date(2021,12,16)
    row=(ROOT/"results/atlas_l5/positions.mpc").read_text().splitlines()[0]
    station={row[77:80]:[0.,1.,0.]}
    # The same feed can also include designated fragments.
    fragment=row[:11]+"a"+row[12:]
    record,_,_=classify("C/2024 L5",[row,row,fragment],station)
    assert record["filter_counts"]=={"duplicate":1,"separate_component_or_designation":1}


def test_frozen_forecast_designation_windows_and_random_controls():
    from hashlib import sha256
    roster=load(OUT/"roster.json")
    train,late=load(OUT/"training.json.gz"),load(OUT/"holdout.json.gz")
    assert set(train)==set(late)==set(roster["selected"])
    assert "C/2024 L5" not in train
    for start,end in [(2018,2020),(2021,2023)]:
        selected=[des for des in roster["selected"] if start<=int(des[2:6])<=end]
        assert selected==sorted(selected,key=key) and len(selected)<=48
    for des in train:
        anchor=date.fromisoformat(roster["candidates"][des]["anchor"])
        assert all(0<=(day(r)-anchor).days<=82 and r[5:12]==packed(des) for _,r in train[des])
        assert all(180<=(day(r)-anchor).days<=540 and r[5:12]==packed(des) for _,r in late[des])
        assert not ({i for i,_ in train[des]} & {i for i,_ in late[des]})
        fit=load(OUT/"fits"/(namefile(des)+".json.gz"))
        if fit["status"]!="fit":
            continue
        primary=fit["primary"]
        k=min(5,max(1,len(train[des])//20))
        top=primary["ranked"]
        assert len(top)==k and all(t["mpc_line"] in {i for i,_ in train[des]} for t in top)
        assert len(primary["controls"])==39
        rng=np.random.Generator(np.random.PCG64(int(sha256(("control|"+des).encode()).hexdigest()[:16],16)))
        indices=sorted(rng.choice(len(train[des]),k,replace=False))
        assert primary["controls"][0]["mpc_lines"]==[train[des][i][0] for i in indices]
        assert len(set(tuple(r["mpc_lines"]) for r in primary["controls"]))==39


def test_sky_variational_derivative_and_batched_propagation():
    pytest.importorskip("jplephem")
    pytest.importorskip("erfa")
    from atlas_l5_orbit import CACHE, DATA, Planets, propagate
    from comet_cohort_orbit import Arc, evaluate
    from fit_atlas_l5 import Astrometry
    if not (CACHE/"de440s.bsp").exists():
        pytest.skip("DE440s numerical integration kernel is optional")
    p=Planets(last="2026-12-01")
    obs=Astrometry(p)
    ix=np.where(obs.nights<="2024-09-04")[0][::17]
    epoch=float(obs.t[ix[len(ix)//2]])
    reference=load(DATA/"forecasts.json")["early_gravity"]["params"]
    state=propagate(p,reference,0,epoch).y[:,-1]
    arc=Arc(p,obs,ix,epoch)
    r,j=arc.ordinary_data(state)
    assert np.max(np.abs(obs.residuals(p,np.array(reference),ix)-r))<1e-5
    for col in range(6):
        delta=np.zeros(6)
        delta[col]=1.e-7 if col<3 else 1.e-8
        rb,_=evaluate(p,obs,ix,epoch,[state+delta,state-delta])
        diff=(rb[0]-rb[1])/(2*delta[col])
        assert np.linalg.norm(diff-j[:,:,col])/np.linalg.norm(diff)<3e-6
    later=np.where(obs.nights>="2025-01-01")[0][::120]
    perturbed=state+np.array([1e-4,-2e-4,1e-4,2e-5,1e-5,-3e-5])
    together,_=evaluate(p,obs,later,epoch,[state,perturbed],tol=4e-12)
    apart,_=evaluate(p,obs,later,epoch,[perturbed],tol=4e-12)
    assert np.max(abs(together[1]-apart[0]))<2e-5


def test_two_sided_thresholds_and_interval():
    from comet_cohort_summary import contrast, interval
    assert contrast(20.,9.,[12.]*38+[8.])["strong_gain"]
    assert not contrast(20.,9.,[12.]*37+[8.]*2)["strong_gain"]
    assert contrast(9.,20.,[12.]*39)["strong_harm"]
    assert not contrast(4.,2.,[3.]*39)["strong_gain"]
    assert contrast(4.,2.)["practical_gain"]
    assert not contrast(1.24,1.)["practical_gain"]
    assert interval(0,96)[1]<.04


def test_counts_use_later_station_nights_and_comets_as_replicates():
    from comet_cohort_summary import contrast
    s=load(OUT/"summary.json")
    assert s["selected"]==s["completed"]==len(s["comets"])
    count={k:0 for k in ("strong_gain","strong_harm","practical_gain","practical_harm")}
    exposures=groups=0
    for row in s["comets"]:
        name=namefile(row["designation"])+".json.gz"
        scored=load(OUT/"scores"/name)
        measurements=scored["primary"]["mean_east_north_arcsec"]
        e0,ew=[float(np.median(np.linalg.norm(measurements[k],axis=1))) for k in ("ordinary","downweight")]
        table=scored["primary"]["estimators"]
        con=contrast(e0,ew,[table["control_"+str(i)]["median"] for i in range(39)])
        for k in count:
            assert row[k]==con[k]
            count[k]+=con[k]
        exposures+=scored["held_out_exposures"]
        groups+=len(scored["primary"]["station_nights"])
    assert count=={"strong_gain":11,"strong_harm":1,"practical_gain":40,"practical_harm":9}
    assert all(s["all"]["primary"][k]["count"]==v for k,v in count.items())
    assert (exposures,groups)==(s["test_exposures"],s["test_station_nights"])==(49575,13472)


def test_same_measurements_and_matched_observatory_design():
    from collections import Counter
    same=load(OUT/"same_rows_scores.json")
    fixed=load(OUT/"fixed_count_states.json.gz")
    states=load(OUT/"same_rows_states.json")
    training=load(OUT/"training.json.gz")
    candidates=load(OUT/"roster.json")["candidates"]
    assert set(same["comets"])==set(states)==set(fixed)
    assert sum(r["displacement34"]>r["displacement82"] for r in same["comets"].values())==87
    for des,v in fixed.items():
        p=load(OUT/"fits"/(namefile(des)+".json.gz"))["short"]
        target={r["mpc_line"] for r in p["ranked"]}
        assert set(v["mpc_targets"])==set(states[des]["same_mpc_lines"])==target
        if v["status"]!="eligible":
            continue
        anchor=date.fromisoformat(candidates[des]["anchor"])
        data=dict(training[des])
        short={i:r for i,r in data.items() if (day(r)-anchor).days<=34}
        station_counts=Counter(r[77:80] for r in short.values())
        assert len(v["draws"])==8
        for draw in v["draws"]:
            ids=draw["mpc_lines"]
            assert len(ids)==len(set(ids))==len(short)
            assert target<=set(ids)
            assert Counter(data[i][77:80] for i in ids)==station_counts
            dates=[day(data[i]) for i in ids]
            assert (max(dates)-min(dates)).days>=50


def test_interval_rates_and_independent_numerical_refits():
    sam=load(OUT/"same_rows_scores.json")["all"]
    assert sam["practical_harms_short_long"]==[22,12]
    assert 12.9<sam["median_paired_ratio"]<13
    independent=load(OUT/"numerical_audit.json")
    assert len(independent)==4
    assert max(abs(v["difference_arcsec"]) for c in independent.values()
               for v in c["estimator_crosscheck"].values())<9e-5


def test_fixed_count_conclusion_uses_one_vote_per_comet():
    s=load(OUT/"fixed_count_scores.json.gz")
    rows=[v for v in s["comets"].values() if v["status"]=="scored"]
    assert len(rows)==61 and sum(len(v["draws"]) for v in rows)==488
    ratios=[v["short_displacement"]/np.median([d["displacement_arcsec"] for d in v["draws"]]) for v in rows]
    assert sum(r>1 for r in ratios)==57
    assert np.median(ratios)==pytest.approx(s["all"]["median_paired_ratio"])
    assert 5.68<np.median(ratios)<5.70
    assert s["all"]==load(OUT/"fixed_count_summary.json")["all"]
