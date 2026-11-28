#!/usr/bin/env python3
"""Reproduce the radVP origin-mass issue using its actual C++ routine.

Requirements: Python 3.9+, Git, and g++ on Linux (GNU linker).
Run in a new working directory:

    git clone https://github.com/c-straub/radVP.git
    git -C radVP checkout --detach d748d5c74b0cba221768214a794ba1b9fc18629d
    python3 radvp_origin_mass_reproducer.py ./radVP > origin_mass_results.csv

Only reads the supplied checkout. Builds the original and one-line-corrected
variants in a temporary directory, then removes that directory. No particles,
time evolution, cosmological force, or other project files are involved.
The supplied checkout must match the pinned revision and be unmodified.
"""

import argparse
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

REV = "d748d5c74b0cba221768214a794ba1b9fc18629d"
OLD = "2.*M_PI*dr*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rho.atind(2)/3."
NEW = "2.*M_PI*dr*rloc1*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rloc2*rho.atind(2)/3."
PROBE = r'''
#include <cmath>
#include <iomanip>
#include <iostream>
#include "PIC_general.h"
int main() {
    std::cout << "dr,rho,computed_inner_mass,exact_inner_mass\n";
    for (double h : {.04, .02, .01, .005})
        for (double density : {1., 3.}) {
            Fields fields(h, 101, 0.);
            fields.rho.setallzero();
            for (int k = 0; k < 50; ++k)
                fields.rho.setind(k, density);
            fields.compmass();
            std::cout << std::setprecision(17) << h << ',' << density << ','
                      << fields.mass.atind(1) << ','
                      << 4 * M_PI * density * h * h * h / 3 << '\n';
        }
}
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path, help="path to a pinned radVP checkout")
    args = parser.parse_args()
    source = args.source.resolve(strict=True)
    revision = subprocess.check_output(
        ["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    if revision != REV:
        parser.error(f"expected {REV}; found {revision}")
    status = subprocess.check_output(
        ["git", "-C", str(source), "status", "--porcelain", "--untracked-files=no"],
        text=True)
    if status.strip():
        parser.error("tracked source files are modified; use a clean checkout")
    original = (source / "PIC_general.cpp").read_text()
    if original.count(OLD) != 1:
        raise RuntimeError("expected exactly one origin-mass expression")
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(["variant", "dr", "rho", "computed_inner_mass",
                     "exact_inner_mass", "mass_ratio"])
    with tempfile.TemporaryDirectory(prefix="radvp-origin-probe-") as name:
        build = Path(name)
        probe = build / "probe.cpp"
        probe.write_text(PROBE)
        fixed = build / "PIC_general_fixed.cpp"
        fixed.write_text(original.replace(OLD, NEW))
        for variant, cpp in [("original", source / "PIC_general.cpp"),
                             ("corrected", fixed)]:
            exe = build / variant
            command = ["g++", "-std=c++17", "-O2", "-ffunction-sections",
                       "-fdata-sections", "-I", str(source), str(probe),
                       str(cpp), str(source / "rad_fct.cpp"),
                       "-Wl,--gc-sections", "-o", str(exe)]
            subprocess.run(command, check=True, stdout=sys.stderr)
            raw = subprocess.check_output([str(exe)], text=True)
            rows = list(csv.DictReader(io.StringIO(raw)))
            if len(rows) != 8:
                raise RuntimeError(f"{variant}: expected eight probe cases")
            for row in rows:
                h = float(row["dr"])
                density = float(row["rho"])
                actual = float(row["computed_inner_mass"])
                exact = 4 * math.pi * density * h**3 / 3
                predicted = 5 * math.pi * density * h**2 / 3 if variant == "original" else exact
                if not math.isclose(actual, predicted, rel_tol=1e-12, abs_tol=0):
                    raise RuntimeError(f"{variant}: result disagrees with analytic prediction: {row}")
                ratio = actual / exact
                output.writerow([variant, row["dr"], row["rho"],
                                 row["computed_inner_mass"], row["exact_inner_mass"],
                                 format(ratio, ".17g")])
    print("PASS: 8 original and 8 corrected cases match their analytic predictions.",
          file=sys.stderr)


if __name__ == "__main__":
    main()
