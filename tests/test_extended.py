import numpy as np
import pytest
from scipy.optimize import minimize_scalar
from scipy.integrate import solve_ivp
from cosmolocal.model import extrema, LCDM, circular_j
from cosmolocal.classify import classify
from cosmolocal.extended import SphericalPotential, classify_spherical
from cosmolocal.tides import (axis_envelope, barrier_candidates, integrate_tides,
                             initial_state, energy3, angular_momentum,
                             finite_horizon_certificate)


@pytest.mark.parametrize("kind",["plummer","hernquist"])
def test_force_is_potential_derivative_and_mass_normalization(kind):
    p=SphericalPotential(kind,.08)
    radii=np.geomspace(.01,3,30);step=1e-6*radii
    derivative=(p.phi(radii+step)-p.phi(radii-step))/(2*step)
    np.testing.assert_allclose(derivative,p.g(radii),rtol=3e-8)
    assert p.matched_enclosed(.49).enclosed_mass(.49)==pytest.approx(1)
    assert p.enclosed_mass(1e8)==pytest.approx(1,rel=2e-8)


def test_extended_point_limit_reproduces_first_cycle():
    p=SphericalPotential();bg=LCDM()
    np.testing.assert_allclose(p.extrema(.46,1),extrema(.46,1),atol=1e-13)
    for r in [.50,.52,.525,.54]:
        j=circular_j(r,bg.alpha(0))
        assert classify_spherical(r,0,j,p).label==classify(r,0,j).label


@pytest.mark.parametrize("lz,kt,kz",[(0,-.1,.2),(.3,-.1,.2),(.8,-.1,.2),(.2,.2,-.1)])
def test_axis_angular_minimum_against_independent_optimizer(lz,kt,kz):
    for r in [.2,.8,1.5]:
        def f(s):
            return -.5*kz*r*r+.5*(kz-kt)*r*r*s+lz*lz/(2*r*r*s)
        numerical=min(f(1),minimize_scalar(f,bounds=(1e-12,1),method="bounded",
                                         options={"xatol":1e-14}).fun)
        assert float(axis_envelope(r,lz,kt,kz))==pytest.approx(numerical,abs=3e-8)


def test_approximate_symmetry_cannot_authorize_conserved_lz():
    y=initial_state();p=SphericalPotential("plummer",.05)
    K=np.diag([-.05,-.05+1e-14,.1])
    _,mode=barrier_candidates(p,K,y)
    assert mode=="energy_only"


def test_lz_and_work_with_axisymmetric_tides():
    p=SphericalPotential("plummer",.05);K=np.diag([-.05,-.05,.1])
    y=initial_state(.42,0,.36,inclination=.35)
    run=integrate_tides(y,p,K,t_end=12,stop_on_certificate=False,
                        rtol=1e-12,atol=1e-14,max_step=.025)
    assert run.work_error<2e-10
    assert run.lz_error<2e-10


def test_torque_breaks_total_angular_momentum():
    p=SphericalPotential("plummer",.05);K=np.diag([-.1,0,.1])
    y=initial_state(.49,.05,.46,inclination=.4,azimuth=.6)
    run=integrate_tides(y,p,K,t_end=4,stop_on_certificate=False,max_step=.025)
    L=angular_momentum(run.solution.y)
    assert np.max(abs(np.sum(L*L,axis=0)-np.sum(L[:,0]**2)))>1e-4
    assert run.work_error<1e-9


def test_deep_bound_3d_certificate_and_continuation():
    p=SphericalPotential("plummer",.05);K=np.diag([-.1,0,.1])
    y=initial_state(.2,0,.16,inclination=.6,azimuth=.2)
    short=integrate_tides(y,p,K)
    assert short.outcome=="bound" and short.mode=="energy_only"
    long=integrate_tides(y,p,K,t_end=20,stop_on_certificate=False,max_step=.025)
    assert np.max(np.linalg.norm(long.solution.y[:3],axis=0))<short.barrier_radius


def test_outward_comparison_certificate():
    p=SphericalPotential("plummer",.05);K=np.diag([-.1,0,.1])
    y=initial_state(1.5,.1,.1)
    run=integrate_tides(y,p,K)
    assert run.outcome=="escape"


def test_energy_above_barrier_is_not_an_escape_certificate():
    # Reproduce a known confined isotropic orbit but disable use of angular momentum.
    y=initial_state(.49,.05,.46);p=SphericalPotential()
    run=integrate_tides(y,p,t_end=10,symmetry=False)
    assert run.outcome=="unresolved"
    assert run.final_energy>run.barrier_energy


def test_outer_barrier_does_not_guarantee_regular_future_at_a_singular_centre():
    p=SphericalPotential();K=np.diag([-.1,0,.1])
    y=initial_state(.2,-.1,0)
    run=integrate_tides(y,p,K,t_end=1,rtol=1e-11,atol=1e-13)
    assert run.outcome=="unresolved" and run.reason=="singular_close_approach"


def test_equatorial_tidal_orbit_against_independent_radau_radial_system():
    p=SphericalPotential("plummer",.05).matched_enclosed(.49)
    K=np.diag([-.015,-.015,.03]);bg=LCDM();j=.46
    y=initial_state(.49,.05,j,inclination=0,azimuth=.4)
    cart=integrate_tides(y,p,K,t_end=12,stop_on_certificate=False,
                         rtol=1e-12,atol=1e-14,max_step=.025)
    # An exactly equatorial orbit stays in the plane. Its transverse tide is
    # an additive scalar acceleration; independent radial coordinates suffice.
    def radial_rhs(t,z):
        return [z[1],j/z[0]**3-p.g(z[0])+(bg.alpha(t)-.015)*z[0]]
    radial=solve_ivp(radial_rhs,(0,12),[.49,.05],method="Radau",
                     rtol=1e-12,atol=1e-14,dense_output=True)
    t=np.linspace(0,12,241)
    np.testing.assert_allclose(np.linalg.norm(cart.solution.sol(t)[:3],axis=0),
                               radial.sol(t)[0],atol=2e-10,rtol=0)


def test_uncertain_tensor_torque_and_boundary_energy_bounds():
    p=SphericalPotential("plummer",.05).matched_enclosed(.49)
    K0=np.diag([-.015,-.015,.03]);uncertainty=.004
    D=np.array([[1,.8,-.2],[.8,-.5,.4],[-.2,.4,-.5]])
    D*=uncertainty/np.linalg.norm(D,ord=2)
    y=initial_state(.49,.05,.46)
    cert=finite_horizon_certificate(y,p,K0,uncertainty,3,radii=[.75])
    b=cert["radius"];lmin=cert["angular_momentum_lower_bound"]
    for theta in np.linspace(.05,np.pi-.05,12):
        for phi in np.linspace(0,2*np.pi,13):
            er=np.array([np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi),np.cos(theta)])
            ep=np.array([-np.sin(phi),np.cos(phi),0])
            q=b*er;v=lmin/(b*np.sin(theta))*ep+.1*er
            actual=energy3(np.r_[q,v],.99,p,K0+D)
            assert actual>=cert["barrier"]-2e-14
            assert abs(np.cross(q,D@q)[2])<=uncertainty*b*b+2e-14
