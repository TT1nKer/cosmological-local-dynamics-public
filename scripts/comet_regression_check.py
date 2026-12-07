"""Refit the four audit comets of the first cohort and compare with the archive.

The replication registration requires this before any new comet is fitted.
It writes the largest scaled state difference and the largest difference in
the equal-weight and targeted median forecast errors.
"""
import json
import os
import platform
import sys
from datetime import date
from pathlib import Path

import numpy as np
import scipy

import comet_cohort_fit as F
from comet_cohort_data import OUT, load, namefile
from comet_cohort_score import score_forecasts

AUDIT = ["C/2018 R3", "C/2021 S4", "C/2020 J1", "C/2021 A6"]
TOLERANCE = 1e-4


def main():
    F.init_worker(True)
    late = load(OUT / "holdout.json.gz")
    rows = {}
    for des in AUDIT:
        early = F.EARLY[des]
        lines = np.array([i for i, _ in early])
        obs = F.Astrometry(F.PLANETS, [s for _, s in early], F.STATIONS)
        old = load(OUT / "fits" / (namefile(des) + ".json.gz"))["primary"]
        archived = load(OUT / "scores" / (namefile(des) + ".json.gz"))
        new = F.arc_fit(F.PLANETS, obs, np.arange(len(lines)), lines, des, True)
        state = max(float(np.max(np.abs(
            (np.array(new["states"][k]) - np.array(old["states"][k])) * F.SCALE)))
            for k in new["states"])
        later = F.Astrometry(F.PLANETS, [s for _, s in late[des]], F.STATIONS)
        anchor = date.fromisoformat(F.ROSTER[des]["anchor"])
        scored = score_forecasts(F.PLANETS, later, new, anchor)["estimators"]
        rows[des] = {"max_scaled_state_difference": state}
        for name in ("ordinary", "downweight"):
            a = archived["primary"]["estimators"][name]["median"]
            rows[des][name] = {
                "archived_median_arcsec": a,
                "refit_median_arcsec": scored[name]["median"],
                "difference_arcsec": scored[name]["median"] - a}
    worst = max(abs(r[k]["difference_arcsec"]) for r in rows.values()
                for k in ("ordinary", "downweight"))
    result = {
        "cohort": str(OUT.name),
        "ephemeris_start": os.environ.get("COMET_EPHEMERIS_START", "2015-01-01"),
        "python": platform.python_version(), "numpy": np.__version__,
        "scipy": scipy.__version__,
        "registered_tolerance_arcsec": TOLERANCE,
        "largest_median_difference_arcsec": worst,
        "within_registered_tolerance": bool(worst <= TOLERANCE),
        "comets": rows}
    json.dump(result, sys.stdout, indent=1)
    print()
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
