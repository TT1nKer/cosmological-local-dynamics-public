"""Compute linear response columns or directly propagate a proposed radial kick."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile
import json
import numpy as np

from predict_escape_response import ROOT, R, LEVELS, run
from reverse_escape_profile import CENTERS, fractional_rate, coefficients_for, radial_basis

CACHE = ROOT / "tmp/escape_reversal"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", choices=LEVELS, required=True)
    parser.add_argument("--columns", action="store_true")
    parser.add_argument("--missing-columns", action="store_true", help="reuse completed response columns")
    parser.add_argument("--proposal", type=Path)
    parser.add_argument("--tag", default="kick", help="name of a direct profile in the temporary cache")
    parser.add_argument("--sigmas", nargs="+", type=float, required=True)
    parser.add_argument("--last-window", type=int, default=28)
    parser.add_argument("--locked", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    CACHE.mkdir(exist_ok=True, parents=True)
    if args.columns:
        profiles = [(f"g{i}_", lambda r,i=i: radial_basis((r/R)**2, i)) for i in range(len(CENTERS))]
    else:
        coef = (np.array(json.loads(args.proposal.read_text())["coefficients"])
                if args.proposal else coefficients_for("reversal"))
        profiles = [(args.tag+"_", lambda r: fractional_rate((r/R)**2, coef))]
    with tempfile.TemporaryDirectory() as td:
        temp = Path(td)
        exe = temp / "tangent"
        subprocess.run(["c++", "-O3", "-std=c++17", ROOT / "scripts/linear_orbit_response.cpp",
                        "-o", exe], check=True)
        jobs = [(s, name, prof) for name, prof in profiles for s in args.sigmas]
        if args.columns and args.missing_columns:
            jobs = [job for job in jobs if not (CACHE / f"{job[1]}{args.level}_{job[0]:g}.json").is_file()]
        def solve(job):
            sigma, name, prof = job
            run(exe, temp, sigma, args.level, args.locked, profile=prof, prefix=name, output=CACHE, last_window=args.last_window)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(solve, jobs))


if __name__ == "__main__":
    main()
