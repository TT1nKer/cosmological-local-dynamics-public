"""Physical and bookkeeping regressions for the three encounter tests."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))
from check_dwarf_clocks import ages,stats
from check_firebox_tucana import BOX,wrapped
from check_tucana_particles import shell_weights,velocity_impulse
from check_tucana_transfer import replay,smooth_witness
from score_tucana_sources import TESTS

DATA=ROOT/"results/tucana_followup"


def test_shell_cut_integrates_a_linear_force_and_forward_velocity():
    t=np.array([0.,1.,2.])
    r=np.array([900.,1100.,900.])
    # Exterior interval [0.5,1.5], acceleration 3+2t, forward speed derivative -a.
    w=shell_weights(t,r)
    assert w==pytest.approx([.125,.75,.125])
    assert w@(3+2*t)==pytest.approx(5.)
    # Linear-in-time interpolation in the velocity cross-check.
    assert velocity_impulse(r,np.array([16.,11.,6.]))==pytest.approx(5.)
    assert not np.any(shell_weights(t,np.full(3,900.)))


def test_periodic_displacement_keeps_the_velocity_axis():
    pos=np.array([[BOX-3,4,16],[5,7,11]])
    delta=wrapped(pos[0]-pos[1])
    assert delta==pytest.approx([-8,-3,5])
    assert wrapped(pos[1]-pos[0])==pytest.approx(-delta)


def test_clock_counts_censor_and_either_host_only_once():
    oldest=np.array([[0,10,9,11],[6,10,0,0.]])
    cut=oldest==11
    r=stats(oldest,cut,np.zeros_like(cut),[7,9,10.5])
    assert r["any_in_11"]==4
    assert r["inside_at_11"]==1
    assert r["oldest_entry_at_least_clock"]==[3,3,1]
    assert r["by_host_at_least_central_clock"]==[3,1]
    assert ages("Cetus").tolist()==pytest.approx([7.943282,8.912509,9.772372],abs=1e-6)


def test_passing_orbit_with_a_continuous_force():
    d=json.loads((DATA/"transfer.json").read_text())
    row=d["cases"]["today"]["best"]
    pulse=smooth_witness(row,d["strict_witness"]["extra_kms"])
    assert pulse["total_kms"]<157.308 and 299.93<pulse["radius_kpc"]<299.99
    assert replay(row)["radius_kpc"]==pytest.approx(300.,abs=2e-4)
    assert d["primer"]["max_FD_gradient_error_kpc_per_kms"]<2e-6


def test_interval_classification_contains_a_known_passage():
    pytest.importorskip("flint")
    from enclose_tucana_impulse import classify
    row=json.loads((DATA/"transfer.json").read_text())["cases"]["today"]["best"]
    v=row["velocity_kms"][1]
    # Near-zero transverse impulse and a freely chosen transverse velocity.
    cells=np.array([[157.30,157.32,v-.01,v+.01]])
    remaining,_=classify(cells,157.32,800)
    assert len(remaining)==1
    proof=json.loads((DATA/"impulse_enclosure.json").read_text())
    assert next(r for r in proof["reports"] if r["budget_kms"]==144)["excluded"]
    assert proof["premise"]["scalar_tube_lower_kpc"]>300


def test_force_labels_and_holdout_margins():
    for v in ([20,-18,10],[20,22,-1],[-10,-20,0]):
        x=np.array(v)
        assert (min(TESTS@x)>0)==(x[0]>max(abs(x[1:])) and x[0]>0)
    data=json.loads((DATA/"particle_forces.json").read_text())
    assert max(e["partition_error"] for e in data["epochs"])<1e-7
    assert max(e["force_fd_error"] for e in data["epochs"])<1e-3
    for rec in data["integrals"]:
        c=np.array(rec["base"]["source_sampling_covariance"])[0]
        assert np.min(np.linalg.eigvalsh(c))>=-1e-8


def test_third_host_can_explain_apparent_analogue_motion():
    d=json.loads((DATA/"firebox.json").read_text())
    r=next(x for x in d["tracers"] if x["id"]==9661 and not x["reverse"])
    third=r["assigned_host"]
    assert third["radius_kpc"]>third["distance_kpc"]
    assert third["bulk_B_kms"]+third["internal_B_kms"]==pytest.approx(r["B_kms"])
    assert sum(p["isolated"] for p in d["pairs"])==1
