"""Independent checks of a standard scalar comparison applied to joint work."""
import numpy as np
import pytest
import sympy as sp
from scipy.integrate import solve_ivp
from cosmolocal.robust import Budget,certify,integrate_forced
from cosmolocal.tides import initial_state


def test_power_transformation_cancels_the_state_dependence():
    A,X,M,e=sp.symbols('A X M e',positive=True)
    derivative=sp.diff((A-X)**sp.Rational(3,2),X)*e*M/sp.sqrt(2*(A-X))
    assert sp.simplify(derivative+3*M*e/(2*sp.sqrt(2)))==0


@pytest.mark.parametrize('centre',[.05,.5,.95])
def test_remaining_loss_budget_handles_different_mass_loss_timings(centre):
    A=1.3;M=1.1;g0=-.45;loss=.08;I=.2
    # Concentrate the same nonnegative loss budget at different times. The
    # scalar ODE saturates the force work estimate and is independent of the
    # candidate-search implementation.
    width=.02
    normalization=width*(np.arctan((1-centre)/width)-np.arctan(-centre/width))
    rate=lambda t:loss/(1+((t-centre)/width)**2)/normalization
    sol=solve_ivp(lambda t,y:[rate(t)+I*M/np.sqrt(2*(A-y[0]))],(0,1),[g0],
                  rtol=1e-12,atol=1e-14,max_step=.002)
    transformed=(A-g0-loss)**1.5-3*M*I/(2*np.sqrt(2))
    bound=A-transformed**(2/3)
    assert sol.success and sol.y[0,-1]<=bound+1e-11


def test_same_grid_nonlinear_condition_dominates_linear_condition():
    rng=np.random.default_rng(9008);K=np.zeros((3,3))
    for _ in range(50):
        y=initial_state(rng.uniform(.2,.7),rng.uniform(-.1,.1),rng.uniform(.05,.4))
        B=Budget(2,.9,1.2,mass_loss=.01,tide_amplitude=rng.uniform(0,.1))
        options=dict(full_angular=True,outer_radii=np.linspace(.71,.99,16),inner_radii=[0,.02,.06])
        old=certify(y,.05,K,B,route='coupled_barrier',**options)
        new=certify(y,.05,K,B,route='coupled_bihari',**options)
        assert not old['certified'] or new['certified']
        if old['certified']:assert new['margin']>=old['margin']-2e-13


def test_zero_forcing_limit_and_independent_ball_check():
    pytest.importorskip('flint')
    from cosmolocal.validated import check_candidate
    y=initial_state(.35,.02,.25);K=np.zeros((3,3));options=dict(full_angular=True,outer_radii=[.8])
    B=Budget(1,1,1)
    old=certify(y,.05,K,B,route='coupled_barrier',**options)
    new=certify(y,.05,K,B,route='coupled_bihari',**options)
    assert new['margin']==pytest.approx(old['margin'],abs=1e-14)
    assert check_candidate(y,.05,K,B,new)['positive']
    B=Budget(1,1,1.2,mass_loss=.01,tide_amplitude=.06)
    new=certify(y,.05,K,B,route='coupled_bihari',**options)
    assert new['certified'] and check_candidate(y,.05,K,B,new)['positive']
    b=new['outer_radius']
    def f(t,q,v):
        w=v-np.cross(np.cross(q,v),q)/(b*b)
        return B.tide_amplitude*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
    run=integrate_forced(y,.05,K,lambda t:1-.01*(1-np.exp(-t/.1)),
                        lambda t:-.1*np.exp(-t/.1),f,horizon=1,boundary=b,
                        rtol=1e-12,atol=1e-14,max_step=.01)
    assert not run['exited'] and run['min_radius']>new['inner_radius']


def test_ball_checker_rejects_a_stale_positive_when_force_budget_increases():
    pytest.importorskip('flint')
    from cosmolocal.validated import check_candidate
    y=initial_state(.35,.02,.25);K=np.zeros((3,3))
    small=Budget(1,1,1,tide_amplitude=.01)
    p=certify(y,.05,K,small,route='coupled_bihari',full_angular=True,outer_radii=[.8])
    assert p['certified']
    large=Budget(1,1,1,tide_amplitude=3.)
    # The stored floating label is deliberately unchanged. The independent
    # checker must use the new declared budget, not that label.
    p['forcing_amplitude']=large.tide_amplitude
    assert not check_candidate(y,.05,K,large,p)['positive']
