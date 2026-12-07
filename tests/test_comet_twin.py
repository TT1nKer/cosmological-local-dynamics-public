"""Noise-only twins: synthetic positions, error sizes, selection rule and outcome classes."""

from datetime import date
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))


def test_practical_classes_match_registered_thresholds():
    pytest.importorskip("jplephem")
    pytest.importorskip("erfa")
    from comet_twin import classify
    e0=np.array([10.,10.,10.,1.,4.0,0.8])
    ew=np.array([8.,7.9,12.5,2.5,3.1,1.9])
    # factor 1.25 and one arcsecond are both required, symmetrically
    assert classify(e0,ew).tolist()==[1,1,-1,-1,0,-1]
    assert classify(np.array([4.]),np.array([3.2])).tolist()==[0]


def test_twin_positions_scales_and_selection_reproduce_the_frozen_fit():
    pytest.importorskip("jplephem")
    pytest.importorskip("erfa")
    from atlas_l5_orbit import CACHE, EPOCH, Planets
    from comet_cohort_data import OUT, load, namefile
    from comet_cohort_orbit import Arc
    from comet_twin import draw_noise, model_directions, scales, select, synthetic
    from fit_atlas_l5 import Astrometry
    if not (CACHE/"de440s.bsp").exists():
        pytest.skip("DE440s numerical integration kernel is optional")
    des="C/2021 S4"
    p=Planets(last="2026-12-01")
    rows=load(OUT/"training.json.gz")[des]
    obs=Astrometry(p,[s for _,s in rows],load(OUT/"stations.json"))
    lines=np.array([i for i,_ in rows])
    frozen=load(OUT/"fits"/(namefile(des)+".json.gz"))["primary"]
    ix=np.arange(len(rows))
    arc=Arc(p,obs,ix,frozen["epoch_jd_tdb"]-EPOCH)
    base=np.array(frozen["states"]["ordinary"])
    pilot,pres,order,w=select(arc,base,lines)
    # same suspect rows, pilot and targeted orbit as the archived primary fit
    assert [int(lines[i]) for i in order]==[r["mpc_line"] for r in frozen["ranked"]]
    assert np.max(np.abs((pilot-frozen["states"]["soft_night"])*[1,1,1,50,50,50]))<1e-7
    assert np.max(np.abs((arc.fit(base,weights=w)-frozen["states"]["downweight"])*[1,1,1,50,50,50]))<1e-7
    sw,sb=scales(arc,pres)
    assert .05<sw<1 and 0<=sb<1.5
    rng=np.random.default_rng(5)
    noise=draw_noise(rng,arc.inv,len(arc.labels),.3,.4)
    model=model_directions(obs,ix,arc.ordinary_data(pilot,False)[0])
    twin=synthetic(obs,ix,model,-noise)
    # at the truth, every residual of the artificial positions is the drawn error
    residual,_=Arc(p,twin,ix,arc.epoch).ordinary_data(pilot,False)
    assert np.max(np.abs(residual-noise))<2e-6
    assert np.allclose(np.einsum("ij,ij->i",twin.observed,twin.east),0,atol=1e-14)
    assert obs.observed is not twin.observed and np.max(np.abs(obs.observed-twin.observed))>0


def test_error_sizes_are_recovered_from_gaussian_draws():
    pytest.importorskip("jplephem")
    pytest.importorskip("erfa")
    from comet_twin import draw_noise, scales

    class Groups:
        def __init__(self,inv):
            self.inv=inv
            self.count=np.bincount(inv)
        def means(self,values):
            return np.stack([np.bincount(self.inv,weights=v)/self.count for v in values.T],axis=1)

    rng=np.random.default_rng(11)
    inv=np.repeat(np.arange(4000),3)
    arc=Groups(inv)
    sw,sb=scales(arc,draw_noise(rng,inv,4000,.3,.5))
    assert abs(sw-.3)<.02 and abs(sb-.5)<.03
    sw,sb=scales(arc,draw_noise(rng,inv,4000,.4,0.))
    assert abs(sw-.4)<.02 and sb<.12
