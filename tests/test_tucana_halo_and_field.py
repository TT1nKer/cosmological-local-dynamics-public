"""Regression checks for force timing, missing angular support and persistent-star motion."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from check_thelma_closure import band_weights
from check_thelma_potential import fit_shell, score, sufficient_statistics, synthetic
from check_thelma_stellar_tracers import analyze

OUT = ROOT/"results/tucana_followup"


def test_quiet_interval_against_exact_no_halo_solution():
    pytest.importorskip("flint")
    from check_tucana_mass_envelopes import GUP,scalar_budgets
    from check_tucana_static_control import no_host_exact
    for static in (False,True):
        for delay in (0.,5.,8.):
            exact = no_host_exact(delay,static)
            inner,outer = scalar_budgets(np.zeros_like(GUP),[exact-3.,exact+3.],delay,static=static)
            assert inner>300>outer


def test_mass_family_witnesses_and_uniform_coverage():
    data=json.loads((OUT/"mass_envelopes.json").read_text())
    rows=data["mass_cases"]
    assert data["simultaneous_errors"]["coverage_lower"]>.95
    for age in (0.,5.,8.):
        lowers=[]
        for r in rows:
            if age==0.:
                lower,example=r["excluded_kms"],r["witness"]
            else:
                delay=next(a for a in r["delayed"] if a["delay_gyr"]==age)
                lower,example=delay["scalar"]["excluded_kms"],delay["witness"]
            lowers.append(lower)
            assert lower<example["total_kms"] and example["replay_radius_kpc"]<300.
            assert np.linalg.norm(np.subtract(example["proper_endpoint_kpc"],example["comoving_replay_proper_endpoint_kpc"]))<.02
        assert lowers==sorted(lowers,reverse=True)
    joint=json.loads((OUT/"joint_mass_envelope.json").read_text())
    assert joint["threshold_60_all_errors_excluded"]
    assert joint["nominal_excluded_kms"]<=rows[1]["excluded_kms"]
    assert joint["nominal_excluded_kms"]<joint["envelope_witnesses"]["0.0"]["total_kms"]


def test_time_slices_propagate_shared_epoch_covariance():
    d=json.loads((OUT/"thelma_closure_bands.json").read_text())
    n=np.array([v["variance"] for v in d["epochs"]])
    t=np.array([v["t"] for v in d["epochs"]])
    w=band_weights(t,0.,t[-1])
    assert w@np.ones_like(t)==pytest.approx(t[-1])
    assert w**2@n==pytest.approx(np.array(d["band_sampling_covariance"]).sum())
    assert sum(v["excess_kms"] for v in d["bands"])==pytest.approx(d["signed_excess_kms"])
    canonical=np.array([r["scale_factor"]*(r["dwarf_peculiar_kms"]-r["host_peculiar_kms"]) for r in d["epochs"]])
    s=json.loads((OUT/"thelma_stellar_tracers.json").read_text())
    assert s["halo_canonical_change_kms"]==pytest.approx(canonical[0]-canonical[-1])


def test_potential_field_requires_angular_support_and_handles_internal_dipole():
    assert max(synthetic().values())<1e-7
    x=np.full((100,3),.6)
    stats=sufficient_statistics(x,np.zeros(100),np.ones(100),np.arange(100)%8,1.)
    assert not fit_shell(stats,1.,np.array([1,0,0.]))["supported"]


def test_missing_epoch_is_never_filled_across_gaps():
    key="test"
    rows=[dict(t=t,snap=i,fits={key:dict(physical_diff=v,delete_file_kms_gyr=[v]*8,
          primary=dict(supported=v is not None),dwarf=dict(supported=v is not None))})
          for i,(t,v) in enumerate(zip([0.,3.,6.,9.],[2.,2.,None,2.],strict=True))]
    reference=dict(epochs=[dict(catalogue_speed=10.-i*6,force=2.) for i in range(4)])
    data=score(rows,reference,key)
    assert data["supported_intervals"]==1 and data["duration_gyr"]==pytest.approx(3)
    assert data["direct_potential_kms"]==pytest.approx(6) and data["catalogue_same_intervals_kms"]==pytest.approx(6)
    assert data["half_original_mismatch_full_grid"] is None


def test_fixed_star_matching_survives_changing_members_and_array_order():
    rows=[]
    for i in range(3):
        ids=np.arange(i,i+15)[::-1]
        velocity=ids**2-5.*i
        rows.append(dict(snap=3-i,t=float(i),force=5.,physical=velocity,canonical=velocity,
                         halo_physical=30.-5.*i,halo_canonical=30.-5.*i,
                         ids=np.column_stack((ids,np.zeros_like(ids),np.zeros_like(ids)))))
    data=analyze(rows,nboot=31)
    assert data["unique_tracked_stars"]==17 and data["eligible_intervals"]==2
    assert [r["shared"] for r in data["intervals"]]==[14,14]
    assert data["star_physical_change_kms"]==pytest.approx(10.)
    assert data["finite_star_central_95_kms"]==pytest.approx([0.,0.],abs=1e-11)


def test_pair_field_cap_and_uncertain_approach():
    pytest.importorskip("flint")
    from check_tucana_perturber_distance import max_pair_force
    gm=4.30091e-6*3e11
    for closest in (45,150,240):
        d=np.linspace(closest,500,501)
        far=np.maximum(d,300-d)
        assert (gm*(1/d**2+1/far**2)).max()<=float(max_pair_force(3e11,closest).mid())*(1+1e-12)
    data=json.loads((OUT/"perturber_distance.json").read_text())
    key=next(r for r in data["models"] if r["perturber_ceiling_msun"]==3e11 and r["recent_budget_kms"]==50)
    assert key["nominal"]["approach_strictly_within_kpc"]==63
    assert key["nominal"]["approach_strictly_within_kpc"]<=key["simultaneous_max_distance_kpc"]


def test_m33_chord_interior_and_growth_against_independent_integrator():
    from check_tucana_m33_proximity import adaptive,integrate,line_metrics,phases,potential
    one=np.array([[-2.,0.,0.],[0.,3.,0.],[0.,0.,0.]])
    dr=np.array([[4.,0.,0.],[1.,0.,0.],[0.,0.,0.]])
    rs,l,h=line_metrics(one,dr,1.)
    assert rs==pytest.approx([0.,9.,0.]) and l[0]==pytest.approx(.25) and h[0]==pytest.approx(.75)
    assert l[1]>=h[1] and (l[2],h[2])==(0.,1.)
    data=json.loads((ROOT/"results/tucana_passage/measurements.json").read_text())
    x,v=phases(data,np.zeros((1,12)),"HST","supergiants2025",True)
    m,c=potential(1.,2.,True)
    near,joint=integrate(x,v,m,c,.35,880)
    truth,hit=adaptive(x[:,0],v[:,0],m,c,.35)
    assert near[:,0]==pytest.approx(truth,abs=.5) and bool(joint[0])==hit


def test_independent_potential_and_star_support_are_reported_separately():
    field=json.loads((OUT/"thelma_potential.json").read_text())
    star=json.loads((OUT/"thelma_stellar_tracers.json").read_text())
    assert field["full_rows_scanned"]>field["nearby_full_rows"]>field["original_rows"]
    assert not any(x["full_coverage"] for x in field["scores"].values())
    assert star["full_coverage"] and star["eligible_intervals"]==22


def test_fixed_and_live_source_removals_recover_same_original_solution():
    d=json.loads((OUT/"m33_force_removal.json").read_text())
    assert d["candidate_count"]==2
    assert d["mw_removal_eliminates_both"] and not d["m33_removal_preserves_at_least_one"]
    for c in d["candidates"]:
        assert 0<c["baseline_details"]["first_m31_300_lookback_gyr"]<11
        assert c["fixed_worldlines"]["all"]["ancient"]["minimum_kpc"]==pytest.approx(c["baseline"]["minimum_kpc"],abs=1e-5)
        assert c["all_sources_max_trajectory_error_kpc"]<1e-5
        assert c["fixed_worldlines"]["without_M33"]["ancient"]["minimum_kpc"]>300
        for segment in c["baseline_details"]["budgets_before_first_hit"]:
            sources=segment["total_by_source_kms"]
            assert sources[-1]<=sum(sources[:-1])+1e-8


def test_precommitted_replication_counts_directions_and_minimum_size():
    from replicate_m33_force_removal import score
    def case(retain_fixed,retain_live):
        def obs(inside):
            return dict(minimum_kpc=290 if inside else 310)
        return dict(fixed=dict(without_MW=obs(False),without_M33=obs(retain_fixed),M33_only=obs(False)),
                    live=dict(without_MW=obs(False),without_M33=obs(retain_live)))
    values=[case(False,True)]*4+[case(True,False)]*2+[case(True,True)]*2
    assert score(values[:7])["mw_forecast"] is None
    scored=score(values)
    assert scored["mw_forecast"] and scored["m33_reversal_forecast"]
    assert scored["m33_matrix_fixed_live_retained"]==[[0,4],[2,2]]


def test_independent_m33_draws_match_archived_classifications():
    from replicate_m33_force_removal import score
    data=json.loads((OUT/"m33_replication.json").read_text())
    assert data["draws_per_pm"]==8192
    for group in data["models"]:
        good=[c for c in group["checked"] if c["passes"]]
        assert group["score"]==score(good)
        assert max(abs(c["screen_kpc"]-c["baseline"]["minimum_kpc"]) for c in group["checked"])<.02
        for c in good:
            d=c["original_orbit_forces"]
            assert d["old_minimum_kpc"][0]<300
            assert c["fixed"]["all"]["minimum_kpc"]==pytest.approx(c["baseline"]["minimum_kpc"],abs=1e-5)
            for interval in d["budgets_before_first_hit"]:
                assert interval["quadrature_max_change_kms"]<.01
