"""Warm-source checks targeting crossings, continuum premises and rejection."""
import numpy as np
import pytest
from scipy.integrate import quad
from cosmolocal.cold_shells import ShellModel, certify_tracers
from cosmolocal.warm_shells import validate_warm_source, ranked_mass, pair_energy, _transport


def test_spherical_pair_energy_and_crossing_penalty():
    # Deliberately scrambled labels: compare to the independent O(N^2) kernel.
    rng = np.random.default_rng(20931)
    r = rng.uniform(.34, .47, 27); v = rng.normal(0, .02, len(r))
    j = rng.uniform(.16, .4, len(r)); w = rng.uniform(.2, 1, len(r)); w *= .5/w.sum()
    mass_label = .5+np.cumsum(w)-w/2
    model = ShellModel(kick='.015')
    direct = np.sum(w*(v*v/2+j/(2*r*r)-.5/r-r*r/2))
    direct -= .5*np.sum(w[:, None]*w[None, :]/np.maximum(r[:, None], r[None, :]))
    assert pair_energy(r, v, j, w, model) == pytest.approx(direct, abs=2e-15)
    penalty = sum(w[i]*w[k]*max(1/r[k]-1/r[i], 0) for i in range(len(r)) for k in range(i+1, len(r)))
    label_energy = np.sum(w*(v*v/2+j/(2*r*r)-mass_label/r-r*r/2))
    assert penalty > 0
    assert direct-label_energy == pytest.approx(penalty, abs=1e-15)


def test_tied_shell_force_is_symmetric_and_reassigns_mass_after_crossing():
    r = np.array([.4, .4, .3, .5]); w = np.array([.1, .2, .1, .1])
    assert np.allclose(ranked_mass(r, w, .5), [.75, .75, .55, .95])
    r[2] = .6
    assert np.allclose(ranked_mass(r, w, .5), [.65, .65, .95, .85])


def test_gross_flux_differs_from_net_even_at_initial_time():
    # Zero mean velocity is not zero gross outward flux. This is an initial
    # identity, NOT a claim that the broadened zero-kick source stays static.
    dv, a, b, mass = .005, .35, .45, .5
    gross_velocity = quad(lambda eta: max(eta, 0)/(2*dv), -dv, dv)[0]
    gross = mass/(b-a)*quad(lambda r: gross_velocity/r**2, a, b)[0]
    assert gross == pytest.approx(mass*dv/(4*a*b))
    assert quad(lambda eta: eta/(2*dv), -dv, dv)[0] == pytest.approx(0, abs=1e-18)
    assert gross > 0


def test_transport_formula_against_independent_linear_system():
    pytest.importorskip('flint')
    from flint import arb, ctx
    from scipy.integrate import solve_ivp
    with ctx.workprec(128):
        r, v = _transport(arb(130), arb('.015'), arb('.005'), arb('.25'))
    sol = solve_ivp(lambda t, y: [y[1], 130*y[0]+.015], (0, .25), [0, .005],
                    method='DOP853', rtol=1e-12, atol=1e-14)
    assert np.allclose([float(r), float(v)], sol.y[:, -1], rtol=1e-10, atol=1e-13)


def test_warm_source_nonempty_certificate_and_energy_improvement():
    pytest.importorskip('flint')
    proof = validate_warm_source(horizon='.25', radial_width='.005', angular_width='.0005',
                                tube='.005', s_cells=64, time_cells=64)
    assert proof['certified_source'] and proof['outer_absolutely_continuous']
    assert proof['radius_error_upper'] < .005
    assert proof['gross_energy_work_upper'] < proof['gross_transport_work_upper']
    assert proof['work_upper'] < .013
    labels = certify_tracers([.4, .4], [0, 3], [.5, .5], proof)
    assert list(labels['certified']) == [True, False]


def test_failed_warm_tube_cannot_authorize_tracers():
    pytest.importorskip('flint')
    q = validate_warm_source(horizon='4', radial_width='.005', angular_width='.0005',
                             tube='.005', s_cells=64, time_cells=1)
    assert not q['certified_source'] and 'work_upper' not in q
    assert q['reason'] == 'warm_transport_tube_not_verified'
    with pytest.raises(ValueError, match='verified source'):
        certify_tracers([.3], [0.], [.5], q)


def test_two_widths_required_for_absolutely_continuous_outer_source():
    pytest.importorskip('flint')
    q = validate_warm_source(horizon='.1', radial_width='.001', angular_width='0',
                             tube='.005', s_cells=32, time_cells=1, integrate_work=False)
    assert not q['certified_source'] and not q['outer_absolutely_continuous']
    assert q['reason'] == 'partly_singular_velocity_family_not_supported'
    with pytest.raises(ValueError):
        validate_warm_source(radial_width='-.001')
