import numpy as np
import pytest
from cosmolocal.model import (LCDM, ConstantTide, X_FOLD, J_CRIT, extrema,
                             potential, energy, integrate, integrate_comoving,
                             circular_j)
from cosmolocal.classify import classify
from cosmolocal.relativity import integrate_gr, normalization


def test_friedmann_acceleration_and_derivative():
    bg = LCDM()
    t = np.linspace(0, 8, 81)
    np.testing.assert_allclose(bg.alpha(t), bg.h(t)**2+bg.h_prime(t), atol=7e-16)
    dt = 1e-5
    numeric = (bg.alpha(t+dt)-bg.alpha(t-dt))/(2*dt)
    np.testing.assert_allclose(numeric, bg.alpha_prime(t), atol=3e-10)
    assert np.all(bg.alpha_prime(t) >= 0)
    assert bg.alpha(1000) == 1


def test_outer_stability_double_root():
    assert extrema(J_CRIT, 1) is None
    inner, outer = extrema(J_CRIT*(1-1e-8), 1)
    assert inner < X_FOLD < outer
    np.testing.assert_allclose([inner-inner**4, outer-outer**4], J_CRIT*(1-1e-8), atol=2e-15)


def test_kepler_period_and_energy():
    # Eccentric orbit with a=0.5, e=0.3, initially at pericentre.
    a, ecc = 0.5, 0.3
    x0 = a*(1-ecc); j = a*(1-ecc**2)
    period = 2*np.pi*a**1.5
    sol = integrate(x0, 0, j, ConstantTide(0), t_end=period,
                    rtol=2e-12, atol=2e-14, max_step=0.015)
    np.testing.assert_allclose(sol.y[:2, -1], [x0, 0], atol=2e-10)
    np.testing.assert_allclose(energy(sol.y[0], sol.y[1], j, 0), -1/(2*a), atol=2e-11)


def test_static_circular_orbit_and_epicycle():
    x0 = 0.45; j = circular_j(x0, 1)
    sol = integrate(x0, 0, j, ConstantTide(1), t_end=15)
    np.testing.assert_allclose(sol.y[0], x0, atol=1e-10)
    # Linearized frequency kappa^2=1/x0^3-4, independent analytical benchmark.
    kappa = np.sqrt(1/x0**3-4)
    sol = integrate(x0+1e-6, 0, j, ConstantTide(1), t_end=2*np.pi/kappa,
                    rtol=1e-12, atol=1e-14, max_step=0.005)
    t = np.linspace(0, sol.t[-1], 500)
    err = sol.sol(t)[0]-(x0+1e-6*np.cos(kappa*t))
    assert np.max(np.abs(err)) < 5e-11


def test_nonconserved_energy_work_balance():
    bg = LCDM(); x0 = 0.525; j = circular_j(x0, bg.alpha(0))
    sol = integrate(x0, 0, j, bg, t_end=12, rtol=2e-12, atol=2e-14)
    es = energy(sol.y[0], sol.y[1], j, bg.alpha(sol.t))
    residual = es-es[0]-sol.y[2]
    assert max(abs(residual)) < 2e-11


def test_comoving_and_physical_coordinates_agree():
    bg = LCDM(); x0 = 0.52; j = circular_j(x0, bg.alpha(0))
    physical = integrate(x0, 0, j, bg, t_end=6, rtol=1e-12, atol=1e-14)
    comoving = integrate_comoving(x0, 0, j, bg, t_end=6, rtol=1e-12, atol=1e-15)
    t = np.linspace(0, 6, 700)
    np.testing.assert_allclose(physical.sol(t)[0], comoving.sol(t)[0]*bg.scale_factor(t), atol=2e-9)


@pytest.mark.parametrize("x0,label", [(0.50,"bound"),(0.52,"bound"),
                                    (0.525,"escape"),(0.54,"escape")])
def test_known_fates_and_long_integration(x0, label):
    bg = LCDM(); j = circular_j(x0, bg.alpha(0))
    out = classify(x0, 0, j, bg)
    assert out.label == label
    sol = integrate(x0, 0, j, bg, t_end=60, max_step=0.15)
    if label == "bound":
        assert sol.t[-1] == 60
        assert max(sol.y[0]) < extrema(j, 1)[1]
    else:
        assert len(sol.t_events[0]) == 1


def test_exterior_low_energy_is_not_called_bound():
    # A negative energy alone never identifies the connected inner component.
    out = classify(1.5, 0, 0.46)
    assert out.label == "escape"
    assert out.reason == "outward_outer_barrier"


def test_short_run_must_leave_ambiguous_case_unresolved():
    bg = LCDM(); x = .523
    out = classify(x, 0, circular_j(x, bg.alpha(0)), bg, t_end=1e-4)
    assert out.label == "unresolved"


def test_gr_normalization_and_newtonian_limit():
    bg = LCDM(); x0 = .52
    newton = integrate(x0, 0, circular_j(x0, bg.alpha(0)), bg, t_end=5,
                       rtol=2e-12, atol=2e-14)
    errors = []
    for eps in [1e-5, 1e-6]:
        gr, j = integrate_gr(x0, eps, bg, t_end=5)
        assert max(abs(normalization(gr.y, j, eps, bg)+1)) < 2e-11
        errors.append(max(abs(gr.y[1]-newton.sol(gr.y[0])[0])))
    assert 8 < errors[0]/errors[1] < 12


@pytest.mark.parametrize("u0", [-.05, 0., .05])
def test_gr_constant_h_kottler_energy(u0):
    # Use the LCDM asymptotic regime (matter ratio < 1e-17) as de Sitter.
    bg = LCDM(a_initial=1e6); eps = 2e-4
    sol, j = integrate_gr(.5, eps, bg, t_end=12, j=.44, u0=u0)
    t,x,u,T = sol.y
    assert u[0] == u0
    assert max(abs(normalization(sol.y, j, eps, bg)+1)) < 2e-11
    f = 1-2*eps/x
    killing_energy = (f-eps*bg.h(t)**2*x*x)*T+eps*x*bg.h(t)/np.sqrt(f)*u
    assert np.ptp(killing_energy) < 3e-11


def test_unsupported_background_rejected():
    with pytest.raises(ValueError):
        classify(.5, 0, .45, LCDM(a_initial=.3))
