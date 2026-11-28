"""Physical controls for the floating population experiment."""
from types import SimpleNamespace

import numpy as np
from scipy.integrate import quad

from cosmolocal.escape_population import (C, RSTAR, PeriodicSource,
    first_pass, positive_cosine_moment, exterior_potential)


def test_frozen_source_does_no_work_and_keeps_subbarrier_energy():
    source = SimpleNamespace(state=lambda t, phase: (RSTAR, 0.),
                             rmax=RSTAR, max_speed=0.)
    result = first_pass(source, .8, .1, rtol=2e-12, step=.005)
    assert abs(result['gain']) < 2e-9
    assert result['work'] == 0
    assert abs(result['gap']+.1) < 2e-9


def test_all_phases_use_the_same_source_energy_and_period():
    source = PeriodicSource(.01, .4166822473866405)
    energies = []
    for phase in np.linspace(-np.pi, np.pi, 31):
        R, U = source.state(.17, phase)
        energies.append(U*U/2+C/(2*R*R)-1/R-R*R/2)
        np.testing.assert_allclose(source.state(.17, phase),
                                   source.state(.17+source.period, phase), atol=1e-12)
    assert np.ptp(energies) < 2e-11
    assert source.closure_error < 2e-10


def test_radial_and_cartesian_scattering_and_work_agree():
    source = PeriodicSource(.005, .4166822473866405)
    radial = first_pass(source, .7, .01, rtol=2e-12, step=.005)
    cart = first_pass(source, .7, .01, rtol=2e-12, step=.005, cartesian=True)
    assert abs(radial['gain']-cart['gain']) < 3e-9
    assert abs(cart['angular_error']) < 1e-11
    assert abs(radial['work_error']) < 3e-9
    assert abs(cart['work_error']) < 3e-9
    assert radial['gap'] > 0
    assert radial['no_recapture_margin'] > 1


def test_population_moments_against_direct_phase_integration():
    for power in [.5, 1., 2., 3., 4.]:
        direct = quad(lambda phi: np.cos(phi)**power, -np.pi/2, np.pi/2,
                      epsabs=1e-12)[0]/(2*np.pi)
        assert abs(direct-positive_cosine_moment(power)) < 1e-11


def test_full_prescribed_energy_interval_has_incoming_states():
    from cosmolocal.escape_population import BARRIER, R0
    assert BARRIER-.2-exterior_potential(R0) > .05
