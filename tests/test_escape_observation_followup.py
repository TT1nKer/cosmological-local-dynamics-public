"""Check the transferred scores and a hand-computable time dip."""
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from check_other_cluster_times import holm
from check_pleiades_escape_times import histogram, scan


def test_right_closed_times_and_two_flank_requirement():
    _, counts = histogram(np.array([-1., 0., 5., 5.01, 40., 42.]), 5, upper=40)
    np.testing.assert_array_equal(counts, [1, 1, 0, 0, 0, 0, 0, 1])
    sample = np.array([[12, 0, 12, 12], [12, 12, 6, 3]])
    score, start, width = scan(sample)
    np.testing.assert_allclose(score, [np.sqrt(12), 0])
    assert (start[0], width[0]) == (1, 1)
    assert holm({"first":.01, "second":.2, "absent":1}) == {"first":.03, "second":.4, "absent":1.}


def test_transfer_scores_use_disjoint_bins():
    data = json.loads((ROOT / "results/escape_observation_followup/pal5_external.json").read_text())
    cal, held = (np.asarray(data[key]) for key in ("calibration","heldout"))
    assert cal.sum() == 7 and held.sum() == 16 and not (cal & held).any()
    observed = np.asarray(data["profile"])
    for model in data["primary"].values():
        prediction = np.asarray(model["predicted"])
        residual = prediction-observed
        np.testing.assert_allclose(residual[cal] @ prediction[cal], 0, atol=1e-12)
        np.testing.assert_allclose(residual[held] @ residual[held], model["sse"])
        rms = np.sqrt(np.mean(residual[held]**2)) / observed[held].mean()
        np.testing.assert_allclose(rms, model["fractional_rms"])
