"""Independent checks of the continuum model, proof inputs and rejection path."""
import numpy as np
import pytest
from scipy.integrate import quad, simpson
from scipy.interpolate import PchipInterpolator
from cosmolocal.cold_shells import (ShellModel, shell_fields, shell_solution,
    perturbative_shell, initial_depth, validate_shell_source, certify_tracers)


def test_second_order_formula_satisfies_independent_forced_oscillator():
    import sympy as sp
    t, w, u, B = sp.symbols('t w u B', positive=True)
    x1 = u/w*sp.sin(w*t)
    x2 = B*u*u/(12*w**4)*(3-4*sp.cos(w*t)+sp.cos(2*w*t))
    assert sp.trigsimp(sp.diff(x2, t, 2)+w*w*x2-B*x1*x1/2) == 0
    assert x2.subs(t, 0) == sp.diff(x2, t).subs(t, 0) == 0
    m, r, a = sp.symbols('m r a', positive=True)
    x = sp.symbols('x', positive=True)
    j = m*r-a*r**4
    f = j/x**3-m/x**2+a*x
    assert sp.simplify(f.subs(x, r)) == 0
    assert sp.simplify(sp.diff(f, x).subs(x, r)+m/r**3-4*a) == 0


def test_initial_depth_against_piecewise_newtonian_quadrature():
    model = ShellModel()
    def mass(x):
        if x < .2:
            return .5*(x/.2)**3
        if x < .35:
            return .5
        if x < .45:
            return .5+5*(x-.35)
        return 1.
    for r in [.03, .15, .22, .34, .38, .44, .5, .8]:
        reference = quad(lambda x: mass(x)/x**2, r, .9,
                         points=[p for p in [.2, .35, .45] if p > r], epsabs=1e-12)[0]
        assert initial_depth(r, .9, model) == pytest.approx(reference, abs=2e-12)


def test_pointwise_current_matches_eulerian_mass_derivative():
    # A fixed spatial sphere intersects varying shell labels. A centered
    # derivative of the independently inverted nonlinear flow tests m_t=-Mv/p.
    model = ShellModel(kick='.015')
    s = np.linspace(0, 1, 2049)
    sol = shell_solution(s, 1.5, model)
    t, h = .73, 2e-5
    fields = sol.sol([t-h, t, t+h]).reshape(4, len(s), 3)
    for label in [.17, .38, .69, .86]:
        radius = np.interp(label, s, fields[0, :, 1])
        labels = [PchipInterpolator(fields[0, :, k], s)(radius) for k in [0, 2]]
        derivative = .5*(labels[1]-labels[0])/(2*h)
        v = np.interp(label, s, fields[1, :, 1])
        p = np.interp(label, s, fields[2, :, 1])
        assert derivative == pytest.approx(-.5*v/p, abs=5e-7)


def test_interval_tubes_contain_nonlinear_reference_and_current_work():
    pytest.importorskip('flint')
    model = ShellModel(kick='.015')
    proof = validate_shell_source(model, s_cells=64, time_cells=128, return_cells=True)
    assert proof['certified_source'] and proof['p_lower'] > 0
    s = (np.arange(256)+.5)/256
    t = np.linspace(0, 4, 1001)
    values = shell_solution(s, 4, model).sol(t).reshape(4, len(s), len(t))
    r, v, p, _ = values
    rp, vp = perturbative_shell(s[:, None], t[None, :], model)
    cell = np.minimum((s*64).astype(int), 63)
    for i in range(len(s)):
        bound = proof['cell_bounds'][cell[i]]
        assert np.max(abs(r[i]-rp[i])) < bound['radius_error_upper']
        assert np.max(abs(v[i]-vp[i])) < bound['velocity_error_upper']
        assert p[i].min() > bound['p_lower']
    current = .5*np.mean(np.maximum(v, 0)/r**2, axis=0)
    numerical_work = simpson(current, x=t)
    assert proof['work_lower'] < numerical_work < proof['work_upper']


def test_failed_ordering_does_not_authorize_confinement():
    pytest.importorskip('flint')
    proof = validate_shell_source(ShellModel(kick='.02'), s_cells=128, time_cells=16)
    assert not proof['certified_source']
    assert proof['p_lower'] < 0 and 'work_upper' not in proof
    with pytest.raises(ValueError, match='verified source'):
        certify_tracers([.3], [0.], [.5], proof)


def test_stationary_limit_and_strict_energy_sign():
    pytest.importorskip('flint')
    model = ShellModel(kick='0')
    proof = validate_shell_source(model, s_cells=16, time_cells=8)
    assert proof['certified_source'] and proof['work_lower'] == proof['work_upper'] == 0
    assert proof['radius_error_upper'] == proof['velocity_error_upper'] == 0
    r, vt = .3, .7
    vcritical = np.sqrt(2*initial_depth(r, .9, model)-(.9**2-r*r)-vt*vt*(1-r*r/.9**2))
    classified = certify_tracers([r, r], [vcritical-1e-7, vcritical+1e-7], [vt, vt], proof)
    assert classified['certified'].tolist() == [True, False]


def test_increasing_arithmetic_precision_preserves_enclosure_conclusions():
    pytest.importorskip('flint')
    p1 = validate_shell_source(s_cells=32, time_cells=32, precision=96)
    p2 = validate_shell_source(s_cells=32, time_cells=32, precision=160)
    assert p1['certified_source'] and p2['certified_source']
    assert p1['work_upper'] == pytest.approx(p2['work_upper'], abs=2e-9)
    assert p1['work_lower'] == pytest.approx(p2['work_lower'], abs=2e-9)
