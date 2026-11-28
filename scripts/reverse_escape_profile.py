"""Radial basis and the frozen velocity impulse for the reversal experiment."""
from pathlib import Path
import json
import numpy as np

DEST = Path(__file__).resolve().parents[1] / "results/escape_reversal"
CENTERS = np.linspace(.26, .98, 9)
WIDTH = .065


def radial_basis(x, index):
    """Fractional kick rate in units of epsilon, with x=(r/R)^2."""
    return 30*(-np.expm1(-(1-x)/.10))*np.exp(-.5*((x-CENTERS[index])/WIDTH)**2)


def fractional_rate(x, coefficients):
    return sum(c*radial_basis(x, i) for i, c in enumerate(coefficients))


def coefficients_for(mode):
    name = {"reversal": "profile.json", "coarse_candidate": "coarse_candidate.json"}[mode]
    return np.array(json.loads((DEST / name).read_text())["coefficients"])
