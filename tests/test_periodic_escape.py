import numpy as np
import pytest
from scipy.integrate import quad
from cosmolocal.periodic_escape import certify_scattering, small_amplitude_coefficient


def test_potential_work_and_source_frequency_identities():
    import sympy as s
    r, R, M, alpha, C = s.symbols('r R M alpha C', positive=True)
    Phi = -3*M/(2*R)+M*r*r/(2*R**3)
    assert s.simplify(s.diff(Phi, R)-3*M/(2*R**2)*(1-r*r/R**2)) == 0
    force = C/R**3-M/R**2+alpha*R
    assert s.simplify(-s.diff(force, R).subs(C, M*R-alpha*R**4)
                      -(M/R**3-4*alpha)) == 0
    assert s.simplify(Phi.subs(r, R)+M/R) == 0
    assert s.simplify(s.diff(Phi, r).subs(r, R)-M/R**2) == 0


def test_first_interior_exit_reverses_normalized_radial_velocity():
    rng = np.random.default_rng(719)
    for _ in range(80):
        p = -rng.uniform(.05, 2.)
        ell = rng.uniform(.05, 1.2)
        angle = np.arctan2(-2*p, p*p+ell*ell-1)
        X = np.array([1., 0.]); V = np.array([p, ell])
        for phase in np.linspace(0, angle, 17)[1:-1]:
            assert np.linalg.norm(X*np.cos(phase)+V*np.sin(phase)) < 1
        xe = X*np.cos(angle)+V*np.sin(angle)
        ve = V*np.cos(angle)-X*np.sin(angle)
        assert np.dot(xe, xe) == pytest.approx(1., abs=2e-15)
        assert np.dot(xe, ve) == pytest.approx(-p, abs=2e-15)


def test_explicit_point_and_parameter_box_escape():
    pytest.importorskip('flint')
    point = certify_scattering(point_quadrature=True)
    box = certify_scattering(r_interval=('.599', '.601'),
        v_interval=('-.101', '-.099'), j_interval=('.099', '.101'))
    assert point['certified'] and box['certified']
    assert point['values']['escape_gap']['lower'] > .0707
    assert box['values']['initial_gap']['lower'] > .248
    assert box['values']['escape_gap']['lower'] > .033
    assert box['values']['no_recapture_gap']['lower'] > .84


def test_coarse_or_wide_enclosures_do_not_manufacture_success():
    pytest.importorskip('flint')
    box = dict(r_interval=('.599', '.601'), v_interval=('-.101', '-.099'),
               j_interval=('.099', '.101'))
    assert not certify_scattering(**box, cells=16)['certified']
    assert not certify_scattering(r_interval=('.595', '.605'),
        v_interval=('-.105', '-.095'), j_interval=('.095', '.105'))['certified']


def test_point_mode_rejects_uncertain_inputs():
    pytest.importorskip('flint')
    with pytest.raises(ValueError):
        certify_scattering(r_interval=('.599', '.601'), point_quadrature=True)
    with pytest.raises(ValueError):
        certify_scattering(r_interval=('.601', '.599'))


def test_first_order_work_agrees_with_independent_time_quadrature():
    pytest.importorskip('flint')
    answer = small_amplitude_coefficient()['values']
    mid = lambda k: (answer[k]['lower']+answer[k]['upper'])/2
    R = .4; J = .1
    w, O, tau, B = map(mid, ('omega', 'Omega', 'interior_half_time', 'barrier'))
    F = B+3/(2*R); D = np.sqrt(F*F-w*w*J)
    radius_squared = lambda t: (F-D*np.cos(2*w*t))/(w*w)
    integrand = lambda t: 1.5/R**2*(1-radius_squared(t)/R**2)*O*np.cos(O*t)
    exact_integral = quad(integrand, -tau, tau, epsabs=1e-12)[0]
    assert exact_integral == pytest.approx(mid('coefficient'), abs=2e-13)
    assert O < w and 0 < O*tau < np.pi/2


def test_critical_interior_crossing_is_transverse():
    pytest.importorskip('flint')
    answer = small_amplitude_coefficient()['values']
    B = (answer['barrier']['lower']+answer['barrier']['upper'])/2
    Vedge = .1/(2*.4**2)-1/.4-.4**2/2
    assert B-Vedge > .8
    assert answer['pericentre_radius']['lower'] > .1
    assert answer['pericentre_radius']['upper'] < .4
