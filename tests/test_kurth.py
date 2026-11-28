"""Exact Vlasov scaling, phase support, finite energy, and source benchmark."""
import numpy as np
import pytest
import sympy as sp
from cosmolocal.kurth import sample_kurth,harmonic_radius_max,integrate_kurth,scale_potential
from cosmolocal.model import ConstantTide,LCDM


def test_vlasov_scaling_and_total_energy_identity():
    R,U,C,M,a,ad,q,v=sp.symbols('R U C M a ad q v',positive=True)
    accel=C/R**3-M/R**2+a*R
    X=q/R;V=(R*v-U*q)/sp.sqrt(C)
    derivative=lambda f:sp.diff(f,R)*U+sp.diff(f,U)*accel+sp.diff(f,q)*v+sp.diff(f,v)*(-M/R**3+a)*q
    assert sp.simplify(derivative(X)-sp.sqrt(C)/R**2*V)==0
    assert sp.simplify(derivative(V)+sp.sqrt(C)/R**2*X)==0
    E=sp.Rational(3,5)*M*(U**2/2+C/(2*R**2)-M/R-a*R**2/2)
    assert sp.simplify(sp.diff(E,R)*U+sp.diff(E,U)*accel+sp.diff(E,a)*ad+sp.Rational(3,10)*M*ad*R**2)==0
    # Six-dimensional Jacobian is C^(3/2), independent of R and U.
    assert sp.simplify(sp.det(sp.Matrix([[R,0],[U,sp.sqrt(C)/R]]))**3-C**sp.Rational(3,2))==0


def test_kurth_sampling_support_and_moments():
    X,V=sample_kurth(100000)
    assert np.max(harmonic_radius_max(X,V))<1
    assert np.mean(np.sum(X*X,axis=1))==pytest.approx(.6,abs=.003)
    assert np.mean(np.sum(V*V,axis=1))==pytest.approx(.6,abs=.003)
    assert abs(np.mean(np.sum(X*V,axis=1)))<.003
    # Harmonic rotation preserves both defining invariants, hence density.
    t=.73;Y=X*np.cos(t)+V*np.sin(t);W=V*np.cos(t)-X*np.sin(t)
    assert np.max(abs(harmonic_radius_max(Y,W)-harmonic_radius_max(X,V)))<2e-13


def test_original_zero_tide_kurth_period():
    eps=.2;period=2*np.pi/(1-eps*eps)**1.5
    X,V=sample_kurth(3)
    run=integrate_kurth(1,eps,1,bg=ConstantTide(0),horizon=period,X=X,V=V,max_step=.04)
    assert run['solution'].y[0,-1]==pytest.approx(1,abs=2e-10)
    assert run['solution'].y[1,-1]==pytest.approx(eps,abs=2e-10)
    assert run['max_position_error']<2e-9


@pytest.mark.parametrize('background',[ConstantTide(1),LCDM()])
def test_cosmological_characteristics_against_scaled_exact_flow(background):
    C=.4-.4**4;U=np.sqrt(2*(scale_potential(.48,C)-scale_potential(.4,C)))
    X,V=sample_kurth(8)
    run=integrate_kurth(.4,U,C,bg=background,horizon=4,X=X,V=V)
    assert run['max_normalized_radius']<1
    assert run['max_position_error']<1e-8
    assert run['max_velocity_error']<1e-7
    assert run['total_energy_work_error']<1e-9
