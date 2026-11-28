"""Check the matching conditions and the clock used after the perturbation."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_cosmological_history_pair import History, REFERENCE, weak


def test_background_matches_friedmann_kinematics_and_joins():
    history = History(-.003)
    t = np.array([.1,.38,.6,.87])
    dt = 1e-5
    def log_a(s):
        return np.log(REFERENCE.scale_factor(s)) - .003*np.sin(np.pi*s)**4
    np.testing.assert_allclose(history.h(t), (log_a(t+dt)-log_a(t-dt))/(2*dt), atol=1e-9, rtol=0)
    np.testing.assert_allclose(history.h_prime(t), (history.h(t+dt)-history.h(t-dt))/(2*dt), atol=2e-9, rtol=0)
    joins = np.array([-.1, 0, 1, 1.6])
    np.testing.assert_array_equal(history.h(joins), REFERENCE.h(joins))
    np.testing.assert_allclose(history.alpha(joins), REFERENCE.alpha(joins), atol=1e-15, rtol=0)


def test_reference_pair_and_changed_outward_outcome():
    assert weak(History(0.), .05, 1e-10, .04)["label"] == "bound"
    assert weak(History(-.003), .05, 1e-10, .04)["label"] == "escape"
