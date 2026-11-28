"""Run the frozen reversal experiment with the pre-existing live source and tracer solvers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from check_equilibrium_windows import RAW, ROOT, run_case
from freeze_escape_reversal import PRIMARY, WIDTHS
from reverse_escape_profile import DEST


def cases():
    # The three primary widths get a third, independently refined live integration.
    for level in ("fine", "combined", "refined"):
        for s in (.01,.03,.02):
            yield level, "reversal", s, 24 if level=="fine" else 0
    for level in ("fine","combined"):
        for s in (.015,.025):
            yield level, "reversal", s, 24 if level=="fine" else 0
    yield "combined","coarse_candidate",.03,0
    for level,widths in (("fine",WIDTHS),("refined",PRIMARY)):
        for s in widths:
            yield level,"control",s,0


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    forecast=json.loads((DEST/"forecast.json").read_text())
    assert hashlib.sha256((DEST/"profile.json").read_bytes()).hexdigest()==forecast["sha256_profile"]
    RAW.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory() as folder:
        tmp=Path(folder)
        exe=tmp/"source"
        subprocess.run(["c++","-O3","-Wall","-Wextra","-std=c++17",
                        ROOT/"scripts/evolve_warm_escape_source.cpp","-o",exe],check=True)
        def run(case):
            level,mode,sigma,bins=case
            run_case(exe,tmp,(level,mode,sigma,"sheet"),True,0,bins)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(run,cases()))


if __name__=="__main__":
    main()
