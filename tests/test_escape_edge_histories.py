"""Distributional escape bounds conditioned on observed velocities."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.special import ndtr

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from condition_escape_edge_histories import distance_axis, posterior


def test_constant_history_shift_across_distance_has_known_gaussian_tv():
    direction = dict(l_deg=0., b_deg=0.)
    row = dict(name="synthetic",distance_mpc=2.,distance_error_mpc=.05,
               vhel_kms=18.,vhel_error_kms=2.,**direction)
    d = distance_axis(2.,.05)
    # Parallel changes are attenuated after conditioning on the same measured
    # velocity. The transverse shift survives this particular observation.
    step = np.array([3.,4.,0.])
    base = np.broadcast_to([20.,0.,0.],(len(d),3))
    records = {str(delta):base+offset for delta,offset in ((0.,0.),(-.003,-step),(.003,step))}
    data = dict(distance_mpc=d,velocity_kms=records)
    sigma = 24.
    result = posterior(row,data,sigma)["0.0_vs_0.003"]
    shrink = 2.**2 / (sigma**2+2.**2)
    exact = 2*ndtr(np.sqrt(shrink*3**2+4**2)/(2*sigma))-1
    np.testing.assert_allclose(result["joint_tv_in_window"],exact,rtol=1e-12)
    assert result["distance_weight_tv"] < 1e-13
    assert result["full_support_tv_upper"] >= exact


@pytest.mark.parametrize("key", ["matched_sky","fixed_measurement_mass_search"])
def test_observed_direction_shared_launch_witness_reintegrates(key):
    import json
    from check_edge_common_past import data, past, precise_basis
    from escape_edge_future import Future, H0

    _, observer, center, *_ = data()
    here = Path(__file__).resolve().parents[1]
    report = json.loads((here/"results/escape_edge/common_past.json").read_text())
    scenario = report[key]
    witness = scenario["witness"]
    early = np.r_[witness["common_q_mpc"],witness["common_P_mpc"]]
    mass_scale = scenario["mass_1e12"] if key=="fixed_measurement_mass_search" else scenario["central_mass_1e12"]
    potential = Future(center,mass=mass_scale)
    xyz = np.vstack((np.zeros(3),potential.sources[:,:3]))
    mass = np.r_[potential.mu,potential.sources[:,3]]
    core = np.r_[potential.core,np.full(len(potential.sources),potential.external_core)]
    pointing = precise_basis()[0]
    traj = []
    for delta,key in ((-.003,"negative"),(.003,"positive")):
        y,_ = past(xyz,mass,core,early,delta)
        x,v = y[:3],H0*(y[:3]+y[3:])
        target_sky = (x+center)/np.linalg.norm(x+center)
        assert np.linalg.norm(target_sky-pointing)*206265 < .001
        np.testing.assert_allclose((v-observer)@target_sky,witness[key]["heliocentric_vlos_kms"],atol=1e-7,rtol=0)
        traj.append((x,v))
    x,v = np.asarray(traj).transpose(1,0,2)
    fate,_ = potential.classify(x,v,step=.001,duration=25.)
    np.testing.assert_array_equal(fate,[-1,1])
