import numpy as np
import pytest
from cosmolocal.affine_source import sheet_mass, bulk_response
from cosmolocal.cold_shells import ShellModel, shell_fields


def test_cdf_matches_direct_segment_integrals_with_folds():
    rng = np.random.default_rng(817)
    r = rng.uniform(.2, .8, (19, 7))
    dm = rng.uniform(.01, .1, (18, 7))
    x = np.r_[np.linspace(.1, .9, 321), r.ravel()]
    lo, hi = np.minimum(r[:-1], r[1:]), np.maximum(r[:-1], r[1:])
    expected = np.array([np.sum(dm*np.clip((q-lo)/(hi-lo), 0, 1)) for q in x])
    actual, info = sheet_mass(r, dm, x, return_profile=True)
    assert np.max(abs(actual-expected)) < 2e-13
    assert info['mass_balance_error'] < 2e-13


def test_uniform_sheets_and_permutation_invariance():
    r = np.broadcast_to(np.linspace(.35, .45, 101)[:, None], (101, 3)).copy()
    dm = np.broadcast_to(np.array([.2, .3, .5])[None, :]/200, (100, 3)).copy()
    x = np.linspace(.3, .5, 101)
    assert np.max(abs(sheet_mass(r, dm, x)-.5*np.clip((x-.35)/.1, 0, 1))) < 1e-14
    assert np.max(abs(sheet_mass(r, dm, x)-sheet_mass(r[:, ::-1], dm[:, ::-1], x))) < 1e-14


def test_bulk_response_initial_data_and_mean_mode():
    model = ShellModel(kick='.015')
    s = np.linspace(0, 1, 21)[:, None]
    eta = np.array([-.005, .005])[None, :]
    zeta = np.array([-.0005, .0005])[None, :]
    r0, _, _, _, wc2, u, _ = shell_fields(s, model)
    r, v = bulk_response(s, eta, zeta, 0., model)
    assert np.max(abs(r-r0)) == 0
    assert np.max(abs(v-u-eta)) < 1e-17
    r, v = bulk_response(s, eta, zeta, 2.4, model)
    expected = (r0+u/np.sqrt(wc2)*np.sin(np.sqrt(wc2)*2.4)).ravel()
    assert np.max(abs(r.mean(axis=1)-expected)) < 1e-15


def test_collapsed_sheet_rejected():
    with pytest.raises(ValueError):
        sheet_mass(np.ones((2, 1)), np.ones((1, 1)))


def test_sharp_edge_has_first_order_not_quadratic_error():
    from cosmolocal.phase_response import uniform_shift_cdf
    for e in (.01, .001, .0001):
        assert uniform_shift_cdf(.35, shift=e)/e == pytest.approx(1.25, rel=1e-13)
        assert uniform_shift_cdf(.4, shift=e) == pytest.approx(.25, abs=1e-12)
        assert uniform_shift_cdf(.35-e, shift=e) == pytest.approx(0., abs=1e-13)
    with pytest.raises(ValueError):
        uniform_shift_cdf(.4, shift=0.)


def test_reference_certificate_cannot_be_used_as_source():
    pytest.importorskip('flint')
    from cosmolocal.phase_response import validate_bulk_reference
    from cosmolocal.classical_comparison import certify_classical
    q = validate_bulk_reference(cells=32)
    assert q['certified_linear_reference'] and not q['certified_source']
    assert q['all_time_reference_displacement_upper'] < .008
    with pytest.raises(ValueError):
        certify_classical(.4, .2, .3, q)


def test_rank_potential_identity_and_force_gradient():
    # Independent weighted atomic analogue: labels are initial mid-mass ranks.
    # The continuum identity has no self-atoms; the mid-rank convention supplies
    # the matching discrete gradient, including overlapping initial ranks.
    rng = np.random.default_rng(71)
    weights = rng.uniform(.01, .1, 13)
    mass = weights.sum()
    labels = (np.cumsum(weights)-weights/2)/mass
    r = rng.uniform(.2, .8, 13)
    def potential(x):
        return sum(weights[i]*weights[j]*max(x[i]-x[j], 0.)
                   for i in range(len(x)) for j in range(i+1, len(x)))
    pair = np.sum(weights[:, None]*weights[None, :]*abs(r[:, None]-r[None, :]))/4
    assert potential(r) == pytest.approx(pair-np.sum(weights*mass*(labels-.5)*r), abs=1e-16)
    for i in range(len(r)):
        rank = weights[r < r[i]].sum()+weights[i]/2
        dx = np.zeros(len(r)); dx[i] = 1e-6
        gradient = (potential(r+dx)-potential(r-dx))/2e-6
        assert gradient == pytest.approx(weights[i]*(rank-mass*labels[i]), abs=2e-11)
    assert potential(np.sort(r)) == 0


def test_conditional_force_bound_permits_disordered_sheets():
    pytest.importorskip('flint')
    from cosmolocal.phase_response import conditional_rank_force_bound
    q = conditional_rank_force_bound(cells=64)
    assert q['certified_conditional_force_bound'] and not q['certified_source']
    rng = np.random.default_rng(25)
    s = np.linspace(0, 1, 65)[:, None]
    r0, m0, j, _, wc2, _, _ = shell_fields(s, ShellModel(kick='.015'))
    r = r0+rng.uniform(-.01, .01, (65, 9))
    zeta = rng.uniform(-.0005, .0005, (65, 9))
    dm = np.full((64, 9), .5/(64*9))
    mass = .5+sheet_mass(r, dm)
    actual = (j+zeta)/r**3-mass/r**2+r
    reference = -wc2*(r-r0)+zeta/r0**3-(mass-m0)/r0**2
    assert abs(actual-reference).max() < q['force_defect_upper']
    assert conditional_rank_force_bound(displacement='0')['force_defect_upper'] == 0
    with pytest.raises(ValueError):
        conditional_rank_force_bound(displacement='.2')


def test_bulk_operator_is_positive_in_stream_mass_metric():
    weights = np.array([.1, .2, .3, .4])
    coherent, extra = 7., 30.
    P = np.ones((4, 1))*weights[None, :]
    K = coherent*np.eye(4)+extra*(np.eye(4)-P)
    H = np.sqrt(weights)[:, None]*K/np.sqrt(weights)[None, :]
    assert np.max(abs(H-H.T)) < 1e-14
    assert np.linalg.eigvalsh(H) == pytest.approx([coherent]+[coherent+extra]*3)


def test_rank_energy_recovers_stationary_limit_without_claiming_source_bound():
    pytest.importorskip('flint')
    from cosmolocal.phase_response import validate_rank_energy
    q = validate_rank_energy(ShellModel(kick='0'), radial_width='0', angular_width='0', cells=32)
    assert q['reference_rms_displacement_upper'] == 0
    assert q['reference_rms_velocity_upper'] == 0
    assert q['certified_reference_energy_bound'] and not q['certified_source']
