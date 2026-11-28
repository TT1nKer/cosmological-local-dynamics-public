"""Geometric, force and time constraints used by the Tucana observation test."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from tucana_extended_halo import NFW, timed_outbound_box
from tucana_moving_hosts import integrate
from tucana_passage import G, K, KPC_OVER_KMS_GYR, M_CAP, basis, geometry, quantify, travel_floor
from tucana_return_bound import B, cap_on_return, half_arc
from validate_tucana_passage import projected_range, time_to_turn


def test_projection_is_sharp_with_the_entire_host_tangent_free():
    target, host = [340.4567,-64.4194], [10.684,41.269]
    d, pm_e, pm_n, los, h, hlos = 855.,.0135,-.0224,194.,776.2,-301.
    axes, haxes = basis(target), basis(host)
    v = np.array([los,K*d*pm_e,K*d*pm_n]) @ axes
    relative = v - hlos*haxes[0] - (haxes[1:] @ v) @ haxes[1:]
    n = quantify(target,host,[d,pm_e,pm_n,los,h,hlos])
    np.testing.assert_allclose(relative, n["B_kms"]*haxes[0], atol=1e-10)
    assert np.linalg.norm(relative)==pytest.approx(181.647,abs=.001)


@pytest.mark.parametrize("turn,peri", [(1.,0.), (1.001, .11), (1.7,.21), (3.,.23)])
def test_clock_matches_radial_quadrature_at_both_radii(turn,peri):
    radius, mass = 1300.,4e12
    unit = np.sqrt(radius**3/(G*mass))
    for r in (B/radius,1.):
        value = time_to_turn(r*radius,peri*radius,turn*radius,mass)
        assert half_arc(r,peri,turn)==pytest.approx(value/unit,abs=5e-12)


def test_growing_spherical_mass_cannot_beat_the_point_mass_return_speed():
    # Integrate both ways from the same turn in a non-autonomous Plummer halo.
    a, p, r, m = 1350.,80.,1000.,M_CAP
    angular = np.sqrt(2*G*m*a*p/(a+p))
    def rhs(t,y):
        enclosed = m*(.82+.12*np.tanh(t/4))*y[0]**3/(y[0]**2+35**2)**1.5
        return [y[1], angular**2/y[0]**3 - G*enclosed/y[0]**2]
    def endpoint(t,y):
        return y[0]-r
    endpoint.terminal=True
    vmax = np.sqrt(2*G*m*(1/r-1/a)-angular**2*(1/r**2-1/a**2))
    for direction in [-1,1]:
        sol=solve_ivp(rhs,[0.,direction*50.],[a,0.],method="DOP853",events=endpoint,rtol=1e-10,atol=1e-10)
        assert len(sol.t_events[0])==1
        assert abs(sol.y_events[0][0,1])<vmax
        assert abs(sol.t_events[0][0])>time_to_turn(r,p,a,m)


def test_return_ceiling_contains_random_admissible_ellipses():
    radius, beta, mass, age = 1250.,.8,M_CAP,16.
    sine = np.sqrt(1-beta*beta)
    cap = cap_on_return(radius,beta,sine,mass,age)
    rng = np.random.default_rng(3177)
    accepted=0
    for peri,turn in zip(rng.uniform(0,B,350),rng.uniform(radius,radius*1.3,350),strict=True):
        t = time_to_turn(B,peri,turn,mass)+time_to_turn(radius,peri,turn,mass)
        if t*KPC_OVER_KMS_GYR<=age:
            assert projected_range(radius,peri,turn,mass,beta,sine)[1]<=cap["upper_kms"]
            accepted+=1
    assert accepted>20 and cap["upper_kms"]-cap["lower_kms"]<.08
    assert not cap_on_return(radius,beta,sine,mass,6.)["feasible"]


def test_untruncated_nfw_work_and_elapsed_limit():
    halo=NFW(3e12,.07)
    a=halo.max_apocenter(13.8)
    work=quad(lambda r: G*halo.enclosed(r)/r**2,B,a)[0]
    assert work==pytest.approx(halo.potential(a)-halo.potential(B),rel=1e-12)
    assert travel_floor(a,B,halo.enclosed(a))==pytest.approx(13.8,abs=2e-8)
    radii=np.linspace(800.,2200.,31)
    assert np.all(np.diff(halo.outward_cap(radii))<0)
    assert np.all(np.diff(travel_floor(radii,B,halo.enclosed(radii)))>0)


def test_finite_outbound_clock_is_a_lower_bound_for_a_known_ellipse():
    target, host = [340.4567,-64.4194], [10.684,41.269]
    d,h,los,hlos=855.,776.2,194.,-301.
    c,r,eta,s=geometry(target,host,d,h)
    p,a=299.,r+1.
    vt=np.sqrt(2*G*M_CAP*a*p/(a+p))/r
    u=np.sqrt(2*G*M_CAP*(a-r)*(r-p)/((a+p)*r*r))
    b=eta*u+s*vt
    observed={"center_deg":target,"D_kpc":[d,0.],"vlos_kms":[los,0.],"pm_east_masyr":[0.,0.],
              "pm_north_masyr":[(b+hlos-c[0]*los)/(K*d*c[2]),0.]}
    anchor={"center_deg":host,"D_kpc":[h,0.,0.],"vlos_kms":[hlos,0.]}
    bound=timed_outbound_box(observed,anchor,lambda x:-G*M_CAP/x,distance_bins=(1,1))
    true_time=KPC_OVER_KMS_GYR*(time_to_turn(B,p,a,M_CAP)-time_to_turn(r,p,a,M_CAP))
    assert 0 < bound["minimum_gyr"] < true_time


def test_live_pair_preserves_momentum_and_separation_under_boost():
    pos=np.array([[[0.,0.,0.]], [[700.,30.,-90.]], [[-300.,850.,200.]]])
    vel=np.array([[[3.,4.,-5.]], [[-70.,-50.,60.]], [[100.,50.,-50.]]])
    masses=np.array([1e12,2e12,0.])
    core=np.array([45.,60.,0.])
    base=integrate(pos,vel,masses,core,100)
    boosted=integrate(pos+[12.,44.,18.],vel+[180.,-90.,35.],masses,core,100)
    np.testing.assert_allclose(base[0],boosted[0],atol=1e-8)
    np.testing.assert_allclose(base[2],boosted[2],atol=1e-8)
    np.testing.assert_allclose(masses @ base[-1][:,0],masses @ vel[:,0],rtol=5e-13)
