"""Checks independent of the candidate-search implementation."""
import numpy as np
import pytest
import sympy as sp
from cosmolocal.robust import Budget,certify,integrate_forced
from cosmolocal.tides import initial_state


def test_symbolic_coupled_energy_derivative():
    q=sp.Matrix(sp.symbols('x y z',real=True));v=sp.Matrix(sp.symbols('u v w',real=True))
    f=sp.Matrix(sp.symbols('fx fy fz',real=True))
    m,md,alpha,ad,cap=sp.symbols('m md alpha ad cap',real=True)
    b,s=sp.symbols('b s',positive=True)
    r2=q.dot(q);L=q.cross(v);h=1/sp.sqrt(r2+s*s);hb=1/sp.sqrt(b*b+s*s)
    G=v.dot(v)/2-m*(h-hb)-alpha*r2/2+cap*b*b/2-L.dot(L)/(2*b*b)
    acceleration=-m*q*(r2+s*s)**sp.Rational(-3,2)+alpha*q+f
    actual=sum(sp.diff(G,q[i])*v[i]+sp.diff(G,v[i])*acceleration[i] for i in range(3))
    actual+=sp.diff(G,m)*md+sp.diff(G,alpha)*ad
    expected=-md*(h-hb)-ad*r2/2+f.dot(v-L.cross(q)/(b*b))
    assert sp.simplify(actual-expected)==0


def test_weighted_kinetic_bound_and_boundary_identity():
    rng=np.random.default_rng(112);b=.9
    for _ in range(60):
        q=rng.normal(size=3);q*=rng.uniform(.01,b)/np.linalg.norm(q);v=rng.normal(size=3)
        L=np.cross(q,v);r=np.linalg.norm(q)
        K=.5*(v@v-L@L/(b*b));w=v-np.cross(L,q)/(b*b)
        assert 0<=w@w<=2*K+2e-14
        edge=q*b/r;Le=np.cross(edge,v)
        assert v@v-Le@Le/(b*b)==pytest.approx((v@edge/b)**2,abs=1e-13)


def test_unforced_coupled_margin_recovers_energy_barrier():
    y=initial_state(.4,.03,.32,inclination=.8,azimuth=.3)
    B=Budget(1,1,1);K=np.zeros((3,3))
    options=dict(outer_radii=[.8],inner_radii=[0,.1,.2],full_angular=True)
    old=certify(y,.05,K,B,route='amplitude',**options)
    new=certify(y,.05,K,B,route='coupled',**options)
    assert new['margin']==pytest.approx(old['margin'],abs=2e-14)


@pytest.mark.parametrize('route',['coupled','coupled_barrier'])
def test_coupled_certificate_survives_maximal_instantaneous_coupled_work(route):
    y=initial_state(.32,.02,.25);K=np.zeros((3,3));eps=.02
    B=Budget(1,1,1,tide_amplitude=eps)
    c=certify(y,.05,K,B,route=route,full_angular=True,outer_radii=[.8])
    assert c['certified'];b=c['outer_radius']
    def forcing(t,q,v):
        w=v-np.cross(np.cross(q,v),q)/(b*b)
        return eps*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
    run=integrate_forced(y,.05,K,lambda t:1,lambda t:0,forcing,
                         horizon=B.horizon,rtol=1e-12,atol=1e-14,max_step=.01)
    assert not run['exited'] and run['max_radius']<b and run['min_radius']>c['inner_radius']
    assert run['energy_work_error']<3e-10
    pytest.importorskip('flint')
    from cosmolocal.validated import check_candidate
    assert check_candidate(y,.05,K,B,c)['positive']


def test_radial_work_bound_with_negative_barrier():
    rng=np.random.default_rng(603)
    for _ in range(1000):
        s=rng.uniform(.001,.2);b=rng.uniform(.3,1);r=rng.uniform(.0001,b)
        m=rng.uniform(.7,1.5);B=-rng.uniform(0,2);G=B-rng.uniform(0,1)
        # Omitting the positive cosmological potential also overestimates K.
        K=G+m*(1/np.sqrt(r*r+s*s)-1/np.sqrt(b*b+s*s))
        if K>=0:
            exact_work=np.sqrt(2*r*r*K)
            bound=m/np.sqrt(2*(m/np.sqrt(b*b+s*s)-B))
            assert exact_work<=bound+1e-13
