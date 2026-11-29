"""Regressions for the sharp threshold, the phase schedule, and its physical units."""

from math import atan, pi, sqrt
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.special import ellipe, ellipk

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_tidal_escape import (
    KEPLER, ISOCHRONE, PLUMMER, cosmic_epoch, energy_threshold, kepler_arc,
    kepler_primitive, mass_threshold, paired_area, eccentricity_after,
    schedule_pairs, replay, coast_after_inward_escape,
)


@pytest.mark.parametrize("host", [KEPLER, ISOCHRONE, PLUMMER])
def test_mass_and_independent_energy_maximum_agree(host):
    assert host.gravity_factor(1) == pytest.approx(1)
    assert mass_threshold(host) == pytest.approx(energy_threshold(host), abs=4e-10)
    assert mass_threshold(host) >= pi / 4 - 1e-14


def test_isochrone_elliptic_parameter_and_kepler_limit():
    assert mass_threshold(ISOCHRONE) == pytest.approx(6 * (ellipk(0.25) - ellipe(0.25)), abs=1e-13)
    assert mass_threshold(KEPLER) == pytest.approx(pi / 4, abs=1e-13)


def test_open_loop_kepler_arc_is_parabolic_in_half_mass():
    row = kepler_arc(KEPLER, 0.6, 3, 0.23, 2e-12)
    assert row["at_cut"]["r"] == pytest.approx(10, abs=3e-10)
    assert row["at_cut"]["radial_velocity"] == pytest.approx(0.3, abs=1e-11)
    expected_area = 0.5 * (atan(3) + 0.3) - kepler_primitive(0.6)
    assert row["arc_area"] == pytest.approx(expected_area, abs=3e-14)
    assert row["final"]["energy"] > 0
    assert row["final"]["h"] == pytest.approx(1, abs=3e-11)


def test_phase_work_bound_and_impulse_cost_for_both_signs():
    for ecc in [0.1, 0.6, 0.99]:
        f = np.linspace(0, 2 * pi, 601)
        assert np.max(abs(np.sin(f)) / (1 + ecc * np.cos(f))) <= 1 / sqrt(1 - ecc ** 2)
        for target in [ecc + 0.004, 1.001]:
            k = paired_area(ecc, target)
            middle = eccentricity_after(ecc, k)
            assert ecc < middle < min(1, target)
            assert eccentricity_after(middle, k) == pytest.approx(target, abs=1e-12)
            assert 2 * k <= sqrt(1 - ecc ** 2) * (target - ecc)


def test_zero_signed_area_schedule_escapes_in_cartesian_coordinates():
    plan = schedule_pairs(4, True)
    assert sum(row["area"] for row in plan) == 0
    result = replay(plan, 0.0001, 2e-12)
    assert result["final"]["energy"] > 0
    assert result["max_h_error"] < 1e-9
    assert all(a["time"] < b["time"] for a, b in zip(plan, plan[1:]))
    coast = coast_after_inward_escape(result["final"], 2e-12)
    assert coast["solver_success"]
    assert coast["pericentre"]["r"] < 1
    assert coast["at_100"]["radial_velocity"] > 0
    assert coast["at_100"]["energy"] == pytest.approx(result["final"]["energy"], abs=2e-10)


@pytest.mark.parametrize("redshift", [0.1, 1.0, 2.0])
def test_lcdm_absolute_tide_handles_both_sides_of_the_sign_change(redshift):
    row = cosmic_epoch(redshift)
    assert row["time_primitive_per_gyr"] == pytest.approx(row["abs_gradient_per_gyr"], abs=1e-13)
    assert row["kepler_final_e_cartesian"] < row["kepler_e_ceiling_at_all_times"]
    assert row["example_budget"] == pytest.approx(kepler_primitive(row["kepler_e_ceiling_at_all_times"]),
                                                 abs=6e-13)
    assert row["all_profile_protected_period_below_gyr"] > row["example_period_gyr"]


def test_no_eccentricity_certificate_above_an_epoch_budget():
    assert cosmic_epoch(1, 500)["kepler_e_ceiling_at_all_times"] is None
