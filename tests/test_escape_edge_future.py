"""Common-future identity, force sign and posterior-conditioning checks."""
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from escape_edge_future import Future, H0
from fit_observed_group_flow import observations, sky_unit
from screen_escape_edge import HISTORIES, Posterior, read


def test_common_future_and_neighbor_orbits():
    # Check two unambiguous orbits in the resolved host + receding neighbors
    # against an independently written Cartesian integration after classification.
    mod = read("history_field.json")
    future = Future(np.array(mod["barycenter_mpc"]),merging_pair=True)
    xs = np.array([[.15,.10,.31],[1.8,-.3,1.2]])
    vs = np.array([[-15.,15.,-9.],[115.,0.,85.]])
    labels,times = future.classify(xs,vs,step=.003)
    np.testing.assert_array_equal(labels,[-1,1])
    again,_ = future.classify(xs,vs,step=.0015)
    np.testing.assert_array_equal(again,labels)
    def rhs(t,state):
        a = (np.sinh(np.arcsinh(np.sqrt(.7/.3))+1.5*np.sqrt(.7)*t)*np.sqrt(.3/.7))**(2/3)
        x = state[:3]
        grav = (.7-.15/a**3)*x
        for sign in (-1,1):
            dr = sign*np.array(mod["barycenter_mpc"])*np.exp(-t/.5)-x
            grav += .5*future.mu*dr/(np.dot(dr,dr)+future.core**2)**1.5
        for source in future.sources:
            center = a*source[:3]
            dr = center-x
            grav += source[3]*(dr/(dr@dr+future.external_core**2)**1.5 -
                               center/(center@center+future.external_core**2)**1.5)
        return np.r_[state[3:],grav]
    for x,v,t,label in zip(xs,vs,times,labels):
        result = solve_ivp(rhs,(0, max(8,t+.3)),np.r_[x,v/H0],method="DOP853",rtol=2e-9,atol=1e-10)
        assert result.success
        r = np.linalg.norm(result.y[:3],axis=0)
        if label<0:
            assert np.max(r[result.t>=t])<1.3
        else:
            assert r[-1]>100 and np.dot(result.y[:3,-1],result.y[3:,-1])>0


def test_proper_motion_conditioning_erases_history_at_known_state():
    row = observations()[0][0]
    model = read("history_field.json")
    cold = model["rows"][0]
    pm = next(x for x in read("astrometry.json")["rows"] if x["name"]==row["name"])
    # In the exact-measurement limit, solve one common distance and all three
    # velocity components. No choice of past history can change that state.
    ds = row["distance_mpc"]
    dfield = dict(cold, distance_mpc=[ds-1e-7,ds,ds+1e-7])
    dfield["velocity_kms"]={key:[cold["velocity_kms"][key][5]]*3 for key in HISTORIES}
    exact = dict(row,vhel_error_kms=1e-4,distance_error_mpc=1e-8)
    obs = dict(pm,cov_masyr2=(np.eye(2)*1e-15).tolist())
    p = Posterior(exact,dfield,obs,model["observer_velocity_kms"],32.4125)
    np.testing.assert_allclose(p.means["-0.003"],p.means["0.003"],atol=1e-10,rtol=0)
    assert p.tv("-0.003","0.003")["in_window_upper"] < 2e-7
    np.testing.assert_allclose(p.basis@p.basis.T,np.eye(3),atol=1e-11)
    np.testing.assert_allclose(p.basis[0],sky_unit(row["l_deg"],row["b_deg"]))
