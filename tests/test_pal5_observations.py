"""Regression checks for the angular masks and the bounded template fits."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import nnls

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from pal5_catalogs import DEST
from test_pal5_clock import FitBank, templates


def test_endpoint_fit_matches_independent_nnls():
    rng = np.random.default_rng(24194)
    shapes = rng.uniform(.05, 3, (31, 9))
    position = np.linspace(1.25, 12.25, 9)
    errors = rng.uniform(.05, 2, 9)
    samples = rng.normal(.2, 1, (12, 9))
    bank = FitBank(shapes, position, errors)
    scores, indices, left, right = bank.best(samples)
    fraction = (position - 1) / 11.5
    endpoints = np.column_stack((1 - fraction, fraction))
    for y, score, index, a, b in zip(samples, scores, indices, left, right):
        target = y / errors
        residuals = [nnls(endpoints * (shape / errors)[:, None], target)[1]
                     for shape in shapes]
        np.testing.assert_allclose(np.linalg.norm((y - bank.prediction(index, a, b)) / errors),
                                   min(residuals), atol=1e-10)
        np.testing.assert_allclose(target @ target - score, min(residuals)**2, atol=1e-10)


def test_archived_forecasts_and_observational_selection():
    histories = templates()
    for name, quiet in (("original", np.arange(7, 15)), ("reversal", np.arange(18, 28))):
        assert len(histories[name]) == 28
        np.testing.assert_array_equal(np.flatnonzero(histories[name] == 0) + 1, quiet)
    observations = json.loads((DEST / "measurements.json").read_text())
    fits = json.loads((DEST / "clock_test.json").read_text())["profiles"]
    assert len({p["gaia_dr2"] for p in observations["rrlyrae"]["members_data"]}) == 27
    for name, count in (("primary", 7), ("near_background", 17)):
        profile = observations["profiles"][name]
        candidates, reference = np.asarray(profile["counts"]).transpose(1, 0, 2)
        keep = np.all(reference >= 40, axis=0)
        assert keep.sum() == count
        np.testing.assert_array_equal(keep, profile["keep"])
        rate = candidates[:, keep] / reference[:, keep]
        excess = rate[0] - rate[1:].mean(axis=0)
        np.testing.assert_allclose(excess, fits[name]["observed"])
        for fit in fits[name]["fits"].values():
            residual = (excess - fit["predicted"]) / fits[name]["error"]
            np.testing.assert_allclose(residual @ residual, fit["chi2"], atol=1e-10)
