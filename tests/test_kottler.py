import numpy as np
import pytest
from cosmolocal.kottler import cosmological_horizon,outgoing_tide


def test_exact_radial_tide_is_regular_across_the_cosmological_horizon():
    eta=1e-3;run=outgoing_tide(eta,.3,horizon=8)
    assert run['horizon_crossing_tau'] is not None
    assert run['final_radius']>run['cosmological_horizon']
    assert run['scaled_energy_residual']<2e-12
    assert run['minimum_exponential_radius_ratio']>=1-1e-13
    assert run['weyl_integral_quadrature']<run['weyl_integral_analytical_upper']
    assert abs(run['weyl_integral_quadrature']-run['integrated_to_end'])<run['remaining_integral_upper']+2e-13
    assert np.isfinite(run['outgoing_coordinate_rate_at_horizon'])


def test_same_initial_tide_has_same_proper_time_history_at_different_mass_scale():
    a=outgoing_tide(1e-3,.3,horizon=10)
    b=outgoing_tide(1e-12,.0003,horizon=10)
    assert a['horizon_crossing_tau']<b['horizon_crossing_tau']
    assert a['weyl_integral_quadrature']==pytest.approx(b['weyl_integral_quadrature'],rel=1e-14)
    times=np.linspace(0,10,81)
    np.testing.assert_allclose(a['solution'].sol(times)[:3],b['solution'].sol(times)[:3],atol=3e-12,rtol=0)


def test_horizon_and_initial_region_restrictions():
    rh=cosmological_horizon(.02)
    assert 1-2*.02/rh-rh*rh==pytest.approx(0,abs=2e-14)
    with pytest.raises(ValueError):cosmological_horizon(.3)
    with pytest.raises(ValueError):outgoing_tide(.001,.05)
