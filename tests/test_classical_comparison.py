import math
import numpy as np
import pytest
pytest.importorskip('flint')
from flint import arb, ctx
from cosmolocal.classical_comparison import _flight_bound, certify_classical, _initial_potential
from cosmolocal.cold_shells import ShellModel, initial_depth, certify_tracers


def test_ballistic_time_and_parabolic_lower_sum():
    old = ctx.prec
    ctx.prec = 128
    try:
        q = _flight_bound(arb('.2'), arb('.9'), arb('2'), arb(0), arb(0), arb(0), 64)
        assert q['kind'] == 'flight_time'
        assert arb('.35') > q['time_lower'] > arb('.349999999999')
        exact = arb(2).sqrt()/3*(arb('.9')**arb('1.5')-arb('.2')**arb('1.5'))
        bounds = [_flight_bound(arb('.2'), arb('.9'), arb(0), arb(0), arb(1), arb(0), n)['time_lower']
                  for n in (16, 64, 256)]
        assert all(exact > x for x in bounds)
        assert bounds[2] > bounds[1] > bounds[0]
        assert exact-bounds[-1] < arb('.001')
    finally:
        ctx.prec = old


def test_interior_barrier_with_allowed_endpoints():
    # V = .35/(2r^2)-1/r-r^2/2 has an interior maximum on [.5,.9].
    q = _flight_bound(arb('.5'), arb('.9'), arb('-1.299'), arb('.35'), arb(1), arb(1), 128)
    assert q['kind'] == 'interior_barrier'
    assert q['barrier_margin'] > 0


def test_initial_potential_independent_formula_and_core():
    model = ShellModel(kick='.015')
    z = {k: arb(v) for k, v in vars(model).items()}
    for r in (.05, .2, .3, .35, .4, .45, .72):
        expected = -float(initial_depth(r, .9, model))-1/.9
        assert float(_initial_potential(arb(r), z)) == pytest.approx(expected, abs=2e-14)


def test_classical_contains_fixed_boundary_and_is_finite_time():
    source = dict(certified_source=True, work_upper=.05, horizon='.25', model=vars(ShellModel(kick='.015')))
    r = np.array([.3, .4, .6, .7])
    vr = np.array([0., .2, .8, 1.8])
    vt = np.array([.3, 1.4, .8, 1.6])
    old = certify_tracers(r, vr, vt, source)['certified']
    q = certify_classical(r, vr, vt, source, radial_cells=128)
    assert np.all(q['certified'][old])
    assert any(x['method'] == 'flight_time' for x in q['states'])
    assert not q['certified'][-1]
    neg = certify_classical(r, -vr, vt, source, radial_cells=128)
    assert np.array_equal(q['certified'], neg['certified'])


def test_rejects_unverified_and_invalid_work():
    source = dict(certified_source=False, work_upper=.05, horizon='1', model=vars(ShellModel()))
    with pytest.raises(ValueError):
        certify_classical(.4, .2, .3, source)
    source['certified_source'] = True
    for invalid in (-1., math.inf, math.nan):
        source['work_upper'] = invalid
        with pytest.raises(ValueError):
            certify_classical(.4, .2, .3, source)
