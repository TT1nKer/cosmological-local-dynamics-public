"""Independent continuity, potential, and transport-energy checks."""
import numpy as np
import pytest
import sympy as sp
from scipy.integrate import quad
from cosmolocal.finite_profiles import TruncatedPlummer,plummer_inertia_integral,integrate_truncated
from cosmolocal.model import ConstantTide
from cosmolocal.profile_evolution import smooth_step


def test_continuity_forces_homologous_mean_flow_and_log_inertia():
    r,s,m,ds,k=sp.symbols('r s m ds k',positive=True)
    rho=3*m*s*s/(4*sp.pi*(r*r+s*s)**sp.Rational(5,2))
    mass=m*r**3/(r*r+s*s)**sp.Rational(3,2)
    assert sp.simplify(-sp.diff(mass,s)*ds/(4*sp.pi*r*r*rho)-ds*r/s)==0
    z=k/sp.sqrt(1+k*k);J=sp.asinh(k)-z-z**3/3
    assert sp.simplify(sp.diff(J,k)-k**4/(1+k*k)**sp.Rational(5,2))==0
    assert sp.limit(J/sp.log(k),k,sp.oo)==1
    for cut in [.1,1,20,100]:
        reference=quad(lambda x:x**4/(1+x*x)**2.5,0,cut,epsabs=1e-13)[0]
        assert plummer_inertia_integral(cut)==pytest.approx(reference,rel=2e-10)


def test_cutoff_potential_force_work_and_moments():
    p=TruncatedPlummer(1.2,20);s=.05;cut=p.cutoff_ratio*s
    for r in [.02,.3,.9,1.,1.1,2.]:
        # Shell theorem using independently integrated enclosed density.
        def interior(x):return 3*p.amplitude*s*s*x*x/(x*x+s*s)**2.5
        mass=quad(interior,0,min(r,cut),epsabs=1e-13)[0]
        shells=quad(lambda x:interior(x)/x,r,cut,epsabs=1e-13)[0] if r<cut else 0
        assert p.potential(r,s)==pytest.approx(-mass/r-shells,abs=2e-12)
        h=1e-7
        dphi=(p.potential(r+h,s)-p.potential(r-h,s))/(2*h)
        assert dphi==pytest.approx(mass/r**2,rel=3e-7)
        ds=(p.potential(r,s+h)-p.potential(r,s-h))/(2*h)
        assert ds==pytest.approx(p.scale_derivative(r,s),abs=2e-6)
    I=quad(lambda r:3*p.amplitude*s*s*r**4/(r*r+s*s)**2.5,0,cut)[0]
    W=-quad(lambda r:p.enclosed_mass(r,s)*3*p.amplitude*s*s*r/(r*r+s*s)**2.5,0,cut)[0]
    assert p.inertia(s)==pytest.approx(I,rel=1e-12)
    assert p.gravitational_energy(s)==pytest.approx(W,rel=1e-12)
    for eta in [.01,.1,1.]:
        T=p.minimum_quintic_duration(.05,.06,eta)
        assert p.bulk_kinetic_floor(15/8*.01/T)/abs(W)==pytest.approx(eta)


def test_short_profile_episode_is_resolved_with_work_balance():
    def history(t):
        f,df=smooth_step(t,.201,.002)
        return .05+.01*f,.01*df
    args=(.3,.1,.2,TruncatedPlummer(),history)
    a=integrate_truncated(*args,bg=ConstantTide(1),horizon=.5,breakpoints=[.201,.203])
    b=integrate_truncated(*args,bg=ConstantTide(1),horizon=.5,breakpoints=[.201,.203],
                          method='Radau',rtol=2e-12,atol=2e-14)
    assert a['energy_work_error']<2e-9
    ts=np.linspace(0,.5,301)
    assert np.max(abs(a['solution'].sol(ts)-b['solution'].sol(ts)))<2e-8
