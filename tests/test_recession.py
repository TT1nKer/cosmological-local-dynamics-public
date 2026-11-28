import numpy as np
import pytest
from scipy.integrate import quad
from cosmolocal.recession import (companion_integral_upper,certify_receding,
                                  recession_rate_lower,integrate_pair,softened_companion_force)
from cosmolocal.model import LCDM
from cosmolocal.robust import Budget,certify
from cosmolocal.tides import initial_state


def test_integrated_envelope_matches_independent_quadrature_and_scaling():
    for b,d,mu,gamma in [(.9,3,1,1),(.3,10,10,.3),(.9,1,1,2)]:
        numerical,error=quad(lambda t:mu*(2*d*np.exp(gamma*t)-b)/
                ((d*np.exp(gamma*t))**2*(d*np.exp(gamma*t)-b)**2),0,30/gamma,epsabs=1e-13)
        bound=float(companion_integral_upper(b,mu,d,gamma,terms=256))
        assert abs(bound-numerical)<max(1e-11,2*error)
        assert bound>=numerical-2e-13
        assert companion_integral_upper(b,mu,d,gamma/2,terms=256)==pytest.approx(2*bound)


def test_integrated_comparison_recovers_constant_force_finite_time():
    y=initial_state(.35,.03,.28);B=Budget(3,1,1,tide_amplitude=.02);K=np.zeros((3,3))
    options=dict(route='coupled_barrier',full_angular=True,outer_radii=[.8])
    a=certify(y,.05,K,B,**options)
    b=certify(y,.05,K,B,force_integral=lambda r:.06+0*r,**options)
    assert a['margin']==pytest.approx(b['margin'],abs=2e-14)


def test_all_future_envelope_needs_positive_recession_and_validated_input():
    with pytest.raises(ValueError):companion_integral_upper(.5,1,3,0)
    with pytest.raises(ValueError):companion_integral_upper(3,1,3,1)
    y=initial_state(.35,.03,.28);B=Budget(0,1,1)
    p=certify_receding(y,.05,B,1,3,outer_radii=[.8])
    assert p['certified'] and p['all_future'] and p['horizon'] is None
    pytest.importorskip('flint')
    from cosmolocal.validated import check_candidate
    result=check_candidate(y,.05,np.zeros((3,3)),B,p,
                           companion=dict(mass=1,distance_lower=3,recession_rate=1))
    assert result['positive']
    with pytest.raises(ValueError):check_candidate(y,.05,np.zeros((3,3)),B,p)


def test_dynamical_pair_recession_premise_and_negative_control():
    bg=LCDM();d=3.;m=1.02;mu=1.;vr=float(bg.h(0))*d
    rate=recession_rate_lower(m,mu,d,bg)
    assert rate is not None and recession_rate_lower(m,mu,1,bg) is None
    pair=integrate_pair([0,0,d],[.1,0,vr],m+mu,bg=bg,horizon=10)
    assert pair.success
    t=np.linspace(0,10,200)
    assert np.min(np.linalg.norm(pair.sol(t)[:3],axis=0)/(d*np.exp(rate*t)))>=1-1e-12
    pytest.importorskip('flint')
    from cosmolocal.validated import check_recession_premise
    assert check_recession_premise(m,mu,d,vr,rate)['positive']
    assert not check_recession_premise(m,mu,d,0,rate)['positive']
    assert not check_recession_premise(m,mu,1,vr,rate)['positive']


def test_softened_force_remains_inside_point_force_envelope():
    rng=np.random.default_rng(1021);d=3.;b=.9;mu=2.
    eps=mu*(2*d-b)/(d*d*(d-b)**2)
    for _ in range(100):
        q=rng.normal(size=3);q*=rng.uniform(.001,b)/np.linalg.norm(q)
        R=rng.normal(size=3);R*=rng.uniform(d,2*d)/np.linalg.norm(R)
        f=softened_companion_force(q,R,mu,scale=rng.uniform(.01,.3))
        assert np.linalg.norm(f)<=eps*np.linalg.norm(q)+1e-14
