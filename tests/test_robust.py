import numpy as np
import pytest
from cosmolocal.model import LCDM
from cosmolocal.extended import SphericalPotential
from cosmolocal.tides import axis_envelope,finite_horizon_certificate,initial_state,integrate_tides
from cosmolocal.robust import (Budget,History,angular_envelope,certify,
                              integrate_driven,sample_plummer_shell,driven_energy,
                              integrate_forced,pumping_tensor)


def test_new_angular_expression_matches_scalar_minimum():
    for kt,kz in [(-.1,.2),(.2,-.1)]:
        for r in [.2,.8,1.2]:
            for l in [0,.3,.9]:
                assert angular_envelope(r,l,kt,kz)==pytest.approx(axis_envelope(r,l,kt,kz))


def test_fixed_tensor_limit_recovers_previous_certificate():
    p=SphericalPotential('plummer',.05).matched_enclosed(.49)
    K=np.diag([-.015,-.015,.03]);y=initial_state();b=np.linspace(.5,1,80)
    old=finite_horizon_certificate(y,p,K,1e-4,60,radii=b)
    new=certify(y,p.scale,K,Budget(60,p.mass,p.mass,tide_amplitude=1e-4),
                annulus=False,outer_radii=b)
    assert new['margin']==pytest.approx(old['margin'],abs=1e-13)
    assert new['outer_radius']==old['radius']


def test_state_ball_initial_energy_and_angular_momentum_bounds():
    y=initial_state(azimuth=.4,inclination=.2);K=np.diag([-.015,-.015,.03]);s=.05
    B=Budget(2,.97,1.1,position_error=.005,velocity_error=.02,tide_amplitude=.01)
    result=certify(y,s,K,B,annulus=False,outer_radii=[.8])
    rng=np.random.default_rng(901)
    for _ in range(100):
        dq=rng.normal(size=3);dq*=B.position_error/np.linalg.norm(dq)
        dv=rng.normal(size=3);dv*=B.velocity_error/np.linalg.norm(dv)
        z=y+np.r_[dq,dv];r=np.linalg.norm(z[:3]);b=.8
        A=rng.normal(size=(3,3));D=A+A.T;D*=B.tide_amplitude/np.linalg.norm(D,ord=2)
        m=rng.uniform(.97,1.1);cap=LCDM().alpha(2)
        F=(.5*z[3:]@z[3:]-m*(1/np.sqrt(r*r+s*s)-1/np.sqrt(b*b+s*s))
           -.5*LCDM().alpha(0)*r*r-.5*z[:3]@(K+D)@z[:3]+.5*cap*b*b)
        assert F<=result['initial_upper']+1e-13
        assert abs(np.cross(z[:3],z[3:])[2])>=result['lz_initial_lower']-1e-13


def test_driven_mass_and_tide_close_energy_and_torque_budgets():
    K=np.diag([-.015,-.015,.03]);A=np.array([[0,1,0],[1,0,0],[0,0,0]])
    H=History(lambda t:1+.1*(1-np.exp(-t)),lambda t:.1*np.exp(-t),
              lambda t:K+.01*np.sin(3*t)*A,lambda t:.03*np.cos(3*t)*A)
    run=integrate_driven(initial_state(.4,.03,.3),.05,H,horizon=3,
                          rtol=1e-12,atol=1e-14,max_step=.02)
    assert not run['exited']
    assert run['energy_work_error']<2e-10 and run['torque_error']<2e-11


def test_driven_solver_recovers_constant_tide_trajectory():
    p=SphericalPotential('plummer',.05);K=np.diag([-.015,-.015,.03]);y=initial_state(.4,.03,.3)
    H=History(lambda t:p.mass,lambda t:0,lambda t:K,lambda t:np.zeros((3,3)))
    a=integrate_driven(y,p.scale,H,horizon=3,rtol=1e-12,atol=1e-14,max_step=.02)
    b=integrate_tides(y,p,K,t_end=3,stop_on_certificate=False,rtol=1e-12,atol=1e-14,max_step=.02)
    ts=np.linspace(0,3,121)
    np.testing.assert_allclose(a['solution'].sol(ts)[:6],b.solution.sol(ts)[:6],atol=2e-10,rtol=0)


def test_amplitude_only_bound_survives_fast_tensor_variation():
    y=initial_state(.3,.02,.24);K=np.diag([-.015,-.015,.03]);eps=.01;omega=60
    B=Budget(1,1,1,tide_amplitude=eps,tide_variation=eps*omega)
    c=certify(y,.05,K,B,route='amplitude',outer_radii=[.8])
    assert c['certified']
    A=np.array([[0,1,0],[1,0,0],[0,0,0]])
    H=History(lambda t:1,lambda t:0,lambda t:K+eps*np.sin(omega*t)*A,
              lambda t:eps*omega*np.cos(omega*t)*A)
    run=integrate_driven(y,.05,H,horizon=1,max_step=.002,rtol=1e-12,atol=1e-14)
    assert run['min_radius']>c['inner_radius'] and run['max_radius']<c['outer_radius']


def test_plummer_sampler_matches_independent_speed_and_radial_moments():
    samples=sample_plummer_shell(6000,seed=33)
    r=np.linalg.norm(samples[:,:3],axis=1);speed2=np.sum(samples[:,3:]**2,axis=1)
    x=speed2/(2/np.sqrt(r*r+.05**2))
    assert abs(x.mean()-.25)<.012
    assert abs((x*x).mean()-(1.5*2.5)/(6*7))<.008
    F=lambda r:r**3/(r*r+.05**2)**1.5
    u=(F(r)-F(.25))/(F(.8)-F(.25))
    assert abs(u.mean()-.5)<.015 and abs(np.mean(u*u)-1/3)<.015
    assert .25<=r.min() and r.max()<=.8


def test_budget_rejects_mass_loss_that_allows_nonpositive_mass():
    with pytest.raises(ValueError):Budget(1,1,1,mass_loss=1)


def test_pumping_tensor_obeys_norm_and_injects_nonnegative_work():
    rng=np.random.default_rng(37)
    for _ in range(50):
        q=rng.normal(size=3);v=rng.normal(size=3);D=pumping_tensor(q,v,.03)
        np.testing.assert_allclose(D,D.T,atol=1e-16)
        assert abs(np.trace(D))<1e-15
        assert np.linalg.norm(D,ord=2)<=.03+1e-15
        assert v@D@q>=0


def test_full_L_force_certificate_is_rotation_invariant():
    y=initial_state(.4,.03,.32,inclination=.9,azimuth=.5)
    rng=np.random.default_rng(4);Q,_=np.linalg.qr(rng.normal(size=(3,3)))
    rotated=np.r_[Q@y[:3],Q@y[3:]]
    B=Budget(1,1,1.1,position_error=.001,velocity_error=.002)
    bound=lambda b:(6-b)/(9*(3-b)**2)
    a=certify(y,.05,np.zeros((3,3)),B,route='amplitude',full_angular=True,forcing_bound=bound,outer_radii=[.9])
    b=certify(rotated,.05,np.zeros((3,3)),B,route='amplitude',full_angular=True,forcing_bound=bound,outer_radii=[.9])
    assert a['margin']==pytest.approx(b['margin'],abs=1e-12)


def test_sharp_companion_bound_contains_full_force_and_is_attained():
    d=3.;b=.9;mu=2.;R=np.array([0.,0.,d])
    eps=mu*(2*d-b)/(d*d*(d-b)**2)
    def force(q):return mu*((R-q)/np.linalg.norm(R-q)**3-R/d**3)
    assert np.linalg.norm(force(np.array([0.,0.,b])))/b==pytest.approx(eps,rel=2e-14)
    rng=np.random.default_rng(90)
    for _ in range(100):
        q=rng.normal(size=3);q*=rng.uniform(.001,b)/np.linalg.norm(q)
        assert np.linalg.norm(force(q))<=eps*np.linalg.norm(q)+1e-14


def test_vector_and_tensor_forcing_integrations_agree():
    K=np.zeros((3,3));D=np.diag([-.01,0,.01]);y=initial_state(.3,.02,.24)
    a=integrate_forced(y,.05,K,lambda t:1,lambda t:0,lambda t,q,v:D,horizon=.5,rtol=1e-12,atol=1e-14)
    b=integrate_forced(y,.05,K,lambda t:1,lambda t:0,lambda t,q,v:D@q,horizon=.5,rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(a['solution'].y,b['solution'].y,atol=1e-13,rtol=0)
    assert a['energy_work_error']<1e-10
