"""Regression checks for the impulse comparison, empirical labels and sign convention."""
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid, solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from check_fire_passage_forcing import effective
from check_passage_forcing import cancellation
from passage_forcing import (G,KPC_OVER_KMS_GYR,LCDM,OUT,FlatLCDM,Halo,boundary_speed,budget,expansion,scalar_path)


def test_exact_delayed_kick_in_free_space():
    x,w,b,T,d=1040.,190.,300.,9.,2.
    expect=(x+T*w-b)/(T-d)
    assert budget(x,w,d,T,b,Halo("empty"),expansion("static"))==pytest.approx(expect,abs=2e-7)


@pytest.mark.parametrize("force",[-12.,0.,12.])
def test_track_functional_recovers_an_independent_known_differential_acceleration(force):
    sky=FlatLCDM(.068,.31)
    time=np.linspace(0.,3./KPC_OVER_KMS_GYR,2001)
    n=np.array([1.,0.,0.])
    def dynamics(t,state):
        r=state[:3]
        return np.r_[state[3:],(sky.at(t)[2]-G*4e12/np.linalg.norm(r)**3)*r+force*n]
    sol=solve_ivp(dynamics,(0,time[-1]),[-1100.,100.,0.,-100.,30.,0.],t_eval=time,
                  rtol=4e-12,atol=1e-10,method="DOP853")
    out=effective(time,sol.y[:3].T,dict(B=100.,axis=n),sky,300.)
    a=sky.at(time)[0]
    lam=cumulative_trapezoid(a**-2,time,initial=0.)
    direct=force*np.trapezoid(a*(lam[-1]-lam),time)/lam[-1]
    assert out["plane_lookback_gyr"] is None
    assert out["at_plane_or_end_kms"]==pytest.approx(direct,abs=2e-5)


def test_cancellation_by_first_contact_is_possible():
    evidence=cancellation()
    assert evidence["signed_unweighted_net_kms"]==0.
    assert 0<evidence["required_kms"]<evidence["maximum_weighted_kms"]
    assert min(evidence["positions_reversed_order_kpc"])>300.


def test_larger_initial_distance_lowers_critical_speed():
    end=6/KPC_OVER_KMS_GYR
    sky=expansion("rolling_minus")
    w1=boundary_speed(900.,0.,end,300.,Halo("nfw"),sky)
    w2=boundary_speed(1200.,0.,end,300.,Halo("nfw"),sky)
    assert w2<w1


def test_frozen_forecast_and_true_3d_upper_bound():
    prediction=json.loads((OUT/"blind_prediction.json").read_text())
    check=json.loads((OUT/"validation.json").read_text())["blind"]
    assert abs(prediction["ideal_projected_transition_kms"]-check["observed_threshold_kms"])<1e-5
    assert [t["entered"] for t in check["trials"]]==prediction["predicted_hits"]
    floors=json.loads((OUT/"thresholds.json").read_text())["cases"]
    for witness in json.loads((OUT/"passage_witnesses.json").read_text()):
        if witness["background"] in LCDM:
            cases=json.loads((OUT/"standard_backgrounds.json").read_text())
            h0=LCDM[witness["background"]][0]
            floor=next(c["quiet_recent_interval_kms"]["0.0"] for c in cases if
                       c["H0_kms_Mpc"]==pytest.approx(h0*1000) and c["deadline_gyr"]==witness["deadline_gyr"])
        else:
            floor=next(c["central_budget_kms"] for c in floors if (c["halo"],c["background"],c["deadline_gyr"])==
                 (witness["halo"],witness["background"],witness["deadline_gyr"]))
        assert np.linalg.norm(witness["launch_xy_vxy"][:2])<300.
        assert floor<witness["weighted_positive_impulse_kms"]
        assert witness["positional_error_kpc"]<1e-5 and abs(witness["sightline_error_kms"])<1e-5


def test_held_out_scores_match_distinct_stored_orbits():
    result=json.loads((OUT/"fire_holdout_scores.json").read_text())
    records=[]
    for pair in ("ThelmaLouise","RomulusRemus"):
        directory=OUT/pair
        rows=json.loads((directory/"fire_checks.json").read_text())["results"][1]["tracks"]
        data=np.load(directory/"fire_tracks.npz")
        for r in rows:
            j=r["assignment"]
            usable=(data["clock"][data[f"snap_{j}"],4]<=11.) & ~data[f"phantom_{j}"]
            separation=np.linalg.norm(data[f"r_{j}"][usable].astype(float),axis=1)
            assert r["crossed_at_stored_snapshot"]==bool(min(separation)<=300.)
        records.extend(rows)
    h=result["heldout"]
    assert len(records)==h["assignments"] and sum(r["crossed_at_stored_snapshot"] for r in records)==h["encounters"]
    assert sum(r["geometry_match"] and r["B_kms"]>=134.4 for r in records)==h["observed_secondary"]
    assert h["primary_passed"]==(h["observed_primary"]>=h["primary_predicted_at_least"])
    assert h["secondary_passed"]==(h["observed_secondary"]<=h["secondary_predicted_at_most"])


def test_inner_only_force_cannot_change_the_unreached_outer_plane():
    model=Halo("nfw")
    sky=FlatLCDM(.0674,.315)
    end=11/KPC_OVER_KMS_GYR
    X,B=1045.1246302885918,181.64665260870288
    radius=1000.
    def integrate(amplitude):
        def rhs(s,state):
            x,w=state
            inner=amplitude*max(0.,1.-x/radius)**2
            return [w,sky.at(s)[2]*x-model.gravity(x)-inner]
        return solve_ivp(rhs,(0.,end),[X,B],t_eval=np.linspace(0.,end,301),
                         method="DOP853",rtol=2e-11,atol=1e-9).y
    without=integrate(0.)
    with_inner_force=integrate(1e7)
    assert min(without[0])>radius
    np.testing.assert_allclose(with_inner_force,without,rtol=0.,atol=1e-8)
    w=boundary_speed(X,0.,end,radius,model,sky)
    assert B-w==pytest.approx(92.7107,abs=.001)


def test_outer_measurement_bound_includes_ineligible_geometries():
    r=json.loads((OUT/"outer_radius_costs.json").read_text())
    rows=next(c["exterior_costs"] for c in r["cases"] if c["background"]=="lcdm674")
    values={x["outer_radius_kpc"]:x for x in rows}
    assert .03<values[1000.]["geometric_zero_probability"]<.04
    assert values[1000.]["independent_p05_kms"]==pytest.approx(31.3,abs=.1)
    assert values[1025.]["geometric_zero_probability"]>.20
    assert values[1025.]["independent_p05_kms"]==0.


def test_enclosed_mass_ceiling_changes_the_outer_contact():
    data=json.loads((OUT/"outer_radius_costs.json").read_text())
    case=next(c for c in data["cases"] if c["background"]=="lcdm674")
    mass=case["no_external_force_mass_sensitivity"]["necessary_global_enclosed_mass_cap_solar"]
    end=11/KPC_OVER_KMS_GYR
    for scale,crosses in ((.99,False),(1.01,True)):
        halo=SimpleNamespace(gravity=lambda r:G*mass*scale/r**2)
        _,_,finished=scalar_path(data["observed_X_kpc"],data["observed_B_kms"],0.,end,1000.,halo,expansion("lcdm674"))
        assert (finished<end)==crosses
