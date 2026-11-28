"""Physical identities, independent ODE controls, and adverse-budget checks."""
import numpy as np
import pytest
import sympy as sp
from scipy.integrate import quad,solve_ivp
from cosmolocal.model import LCDM,ConstantTide
from cosmolocal.robust import Budget,certify
from cosmolocal.profile_evolution import ShapeBudget,depth,certify_profile,integrate_profile,smooth_step
from cosmolocal.static import StaticPlummer


def test_enclosed_mass_integral_and_profile_derivative():
    r,b,m,s=sp.symbols('r b m s',positive=True)
    D=m*((r*r+s*s)**(-sp.Rational(1,2))-(b*b+s*s)**(-sp.Rational(1,2)))
    enclosed=m*r**3/(r*r+s*s)**sp.Rational(3,2)
    assert sp.simplify(sp.diff(D,r)+enclosed/r**2)==0
    expected=-m*s*((r*r+s*s)**(-sp.Rational(3,2))-(b*b+s*s)**(-sp.Rational(3,2)))
    assert sp.simplify(sp.diff(D,s)-expected)==0
    # Independent quadrature of shell-theorem acceleration at several scales.
    for r,b,m,s in [(.02,.9,1.2,.05),(.5,.50001,.8,.2),(0.,1.,1.,.05)]:
        integral=quad(lambda u:m*u/(u*u+s*s)**1.5,r,b,epsabs=1e-12)[0]
        assert m*depth(r,b,s)==pytest.approx(integral,rel=2e-12)


def test_generic_enclosed_mass_kinetic_bound_for_two_distinct_profiles():
    # Plummer and Hernquist both obey D<=M*(1/r-1/b), unlike a bound
    # that silently assumes a particular fixed core shape.
    rng=np.random.default_rng(315)
    for _ in range(200):
        b=rng.uniform(.2,2);r=b*rng.uniform(.001,.999);M=rng.uniform(.5,2)
        s=rng.uniform(.01,.5);G=-rng.uniform(0,.5)
        for D in [M*depth(r,b,s),M*(1/(r+s)-1/(b+s))]:
            lhs=r*r*(G+D)
            assert lhs<=M*M/(4*(M/b-G))+1e-13


def test_fixed_shape_reduces_to_the_existing_zero_force_condition():
    rng=np.random.default_rng(812)
    for _ in range(12):
        y=np.r_[rng.uniform(.2,.4),0,0,rng.uniform(-.1,.1),rng.uniform(.5,1.1),0]
        B=Budget(2,.9,1.2,mass_loss=.005)
        kw=dict(outer_radii=[.6,.8,1.],inner_radii=[0,.01,.03,.08])
        old=certify(y,.05,np.zeros((3,3)),B,route='coupled_bihari',full_angular=True,
                    force_integral=lambda b:np.zeros_like(b),all_future=True,**kw)
        new=certify_profile(y,B,ShapeBudget(.05,.05,.05),**kw)
        assert old['certified']==new['certified']
        assert new['margin']==pytest.approx(old['margin'],abs=3e-13)


def test_repeated_expansions_count_even_when_core_returns_to_initial_value():
    once=ShapeBudget(.05,.05,.1,((.05,.1),))
    twice=ShapeBudget(.05,.05,.1,((.05,.1),(.05,.1)))
    assert twice.expansion_work(.1,.9,1)==pytest.approx(2*once.expansion_work(.1,.9,1))
    # Integrate the positive shape-work envelope over a smooth complete cycle.
    def integrand(t):
        f,df=smooth_step(t,0,.2);g,dg=smooth_step(t,.4,.2)
        s=.05+.05*(f-g);ds=.05*(df-dg)
        return max(ds,0)*s*((.1**2+s*s)**-1.5-(.9**2+s*s)**-1.5)
    measured=quad(integrand,0,.6,points=[.2,.4],epsabs=1e-12)[0]
    assert measured==pytest.approx(once.expansion_work(.1,.9,1),rel=2e-12)


def test_five_percent_closed_core_excursion_can_unbind_a_near_barrier_orbit():
    model=StaticPlummer();r=.3;j=.2;b=model.outer_barrier(j)
    vr=np.sqrt(2*(model.effective(b,j)-.001-model.effective(r,j)))
    y=np.array([r,0,0,vr,np.sqrt(j)/r,0]);B=Budget(8,1,1)
    fixed=certify_profile(y,B,ShapeBudget(.05,.05,.05),bg=ConstantTide(1),outer_radii=[b])
    moving=certify_profile(y,B,ShapeBudget(.05,.05,.0525,((.05,.0525),)),
                           bg=ConstantTide(1),outer_radii=[b])
    assert fixed['certified'] and not moving['certified']
    def core(t):return .05+.0025*(smooth_step(t,0,.01)[0]-smooth_step(t,.6,.01)[0])
    # Independent radial solver: no relative-energy formulas used in its RHS.
    def event(t,z):return z[0]-2
    event.terminal=True;event.direction=1
    sol=solve_ivp(lambda t,z:[z[1],j/z[0]**3-z[0]/(z[0]**2+core(t)**2)**1.5+z[0]],
                  (0,8),[r,vr],rtol=2e-11,atol=2e-13,events=event,max_step=.01)
    assert sol.success and len(sol.t_events[0])==1 and core(sol.t[-1])==.05
    assert sol.y[1,-1]>0 and sol.y[0,-1]>1


def test_profile_certificate_arithmetic_and_forced_evolving_challenge():
    pytest.importorskip('flint')
    from cosmolocal.validated_profiles import check_profile_candidate
    y=np.array([.3,0,0,.02,1.2,0]);B=Budget(2,1,1.2,mass_loss=.002)
    shape=ShapeBudget(.05,.05,.06,((.05,.06),));I=.01
    p=certify_profile(y,B,shape,forcing_integral=I)
    assert p['certified']
    assert check_profile_candidate(y,B,shape,p,forcing_integral=I)['positive']
    hostile=ShapeBudget(.05,.05,2.,((.05,2.),))
    assert not check_profile_candidate(y,B,hostile,p,forcing_integral=I)['positive']
    def core(t):return .05+.01*smooth_step(t,.2,.1)[0]
    def ds(t):return .01*smooth_step(t,.2,.1)[1]
    b=p['outer_radius']
    def f(t,q,v):
        w=v-np.cross(np.cross(q,v),q)/(b*b)
        return I*np.exp(-t)*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
    run=integrate_profile(y,lambda t:1-.002*smooth_step(t,.4,.1)[0],
                          lambda t:-.002*smooth_step(t,.4,.1)[1],core,ds,
                          horizon=2,boundary=b,reference_radius=b,forcing=f)
    assert not run['exited'] and run['min_radius']>p['inner_radius']
    assert run['relative_work_error']<1e-8 and run['energy_work_error']<1e-8


def test_invalid_shape_and_ignored_force_inputs_are_rejected():
    with pytest.raises(ValueError):ShapeBudget(.05,.06,.1)
    with pytest.raises(ValueError):ShapeBudget(.05,.05,.1,((.1,.05),))
    with pytest.raises(ValueError):
        certify_profile([.3,0,0,0,1,0],Budget(1,1,1,tide_amplitude=.1),ShapeBudget(.05,.05,.05))
