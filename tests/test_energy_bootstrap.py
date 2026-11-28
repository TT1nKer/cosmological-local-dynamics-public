import numpy as np
import pytest
from cosmolocal.energy_bootstrap import validate_energy_source
from cosmolocal.cold_shells import ShellModel


def test_inverse_radius_potential_identity():
    import sympy as sp
    R, r, m, alpha, zeta = sp.symbols('R r m alpha zeta', positive=True)
    j = m*r-alpha*r**4
    U = lambda x: j/(2*x*x)-m/x-alpha*x*x/2
    x = 1-r/R
    factored = (m/r-alpha*(R+r)**2+zeta/r**2)*x*x/2-zeta*x/r**2
    assert sp.simplify(U(R)-U(r)+zeta*(R**-2-r**-2)/2-factored) == 0


def test_weighted_energy_and_moment_inequalities_allow_reordered_radii():
    rng = np.random.default_rng(192)
    weights = rng.uniform(.001, .01, 70); weights *= .5/weights.sum()
    s = (np.cumsum(weights)-weights/2)/.5
    r0 = .35+.1*s; m = .5+.5*s; j = m*r0-r0**4
    R = rng.uniform(.26, .74, len(s)); v = rng.normal(0, .01, len(s))
    zeta = rng.uniform(-.0005, .0005, len(s))
    C = m/r0-(.75+r0)**2-.0005/r0**2
    x = 1-r0/R
    Q = np.sqrt(np.sum(weights*C*x*x))
    D = np.sqrt(np.sum(weights*zeta*zeta/(r0**4*C)))
    K = np.sum(weights*v*v/2)
    U = lambda r: j/(2*r*r)-m/r-r*r/2
    crossing = sum(weights[i]*weights[k]*max(1/R[k]-1/R[i], 0)
        for i in range(len(s)) for k in range(i+1, len(s)))
    energy = K+np.sum(weights*(U(R)-U(r0)+zeta*(R**-2-r0**-2)/2))+crossing
    assert K+Q*Q/2-D*Q <= energy
    A1 = np.sqrt(np.sum(weights/(r0**8*C)))
    A2 = np.max((3+2*r0/.25+(r0/.25)**2)/(r0**4*C))
    A3 = np.sqrt(np.sum(weights/(r0*r0*C)))
    assert np.sum(weights/R**4) <= np.sum(weights/r0**4)+4*A1*Q+A2*Q*Q
    assert abs(np.sum(weights*(1/r0-1/R))) <= A3*Q
    assert np.sum(weights*abs(v)/R**2) <= np.sqrt(2*K*np.sum(weights/R**4))*(1+1e-14)


def test_full_period_source_closes_at_unchanged_widths():
    pytest.importorskip('flint')
    q = validate_energy_source()
    assert q['certified_source']
    assert q['radial_width'] == '.005' and q['angular_width'] == '.0005'
    assert q['inward_margin_lower'] > .02 and q['outward_margin_lower'] > .003
    assert .057 < q['work_upper'] < .058
    assert q['support_lower'] > .2 and q['support_upper'] < .8


def test_failed_bootstrap_cannot_supply_a_work_certificate():
    pytest.importorskip('flint')
    from cosmolocal.classical_comparison import certify_classical
    q = validate_energy_source(horizon='2.7', s_cells=512, q_cells=512)
    assert not q['certified_source'] and 'work_upper' not in q
    assert 'candidate_work_upper' in q
    with pytest.raises(ValueError):
        certify_classical(.4, .2, .3, q)
    wide = validate_energy_source(outer_boundary='.9')
    assert not wide['certified_source']
    assert wide['reason'] == 'positive_energy_coefficient_not_verified'


def test_cell_and_precision_controls_preserve_strict_decisions():
    pytest.importorskip('flint')
    coarse = validate_energy_source(s_cells=128, q_cells=128)
    fine = validate_energy_source(s_cells=512, q_cells=512)
    high = validate_energy_source(s_cells=512, q_cells=512, precision=192)
    assert not coarse['certified_source'] and fine['certified_source'] and high['certified_source']
    assert high['work_upper'] == pytest.approx(fine['work_upper'], rel=1e-9)
    assert fine['strict_horizon_cap_lower'] > coarse['strict_horizon_cap_lower']


def test_invalid_initial_or_core_annulus_is_rejected():
    pytest.importorskip('flint')
    for kwargs in ({'inner_boundary': '.19'}, {'outer_boundary': '.4'},
                   {'radial_width': '0'}, {'angular_width': '-.001'}):
        with pytest.raises(ValueError):
            validate_energy_source(**kwargs)


def test_positive_negative_current_endpoint_identity():
    from scipy.integrate import simpson
    t = np.linspace(0, 2.6, 10001)
    r = .4+.01*np.sin(3*t); v = .03*np.cos(3*t)
    absolute = simpson(abs(v)/r**2, x=t)
    signed = 1/r[0]-1/r[-1]
    plus = simpson(np.maximum(v, 0)/r**2, x=t)
    minus = simpson(np.maximum(-v, 0)/r**2, x=t)
    assert plus == pytest.approx((absolute+signed)/2, abs=1e-12)
    assert minus == pytest.approx((absolute-signed)/2, abs=1e-12)
