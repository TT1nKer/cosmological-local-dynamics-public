"""Freeze a whole-clock signed forecast before running the finite-impulse solver."""
import gzip
import hashlib
import json

import numpy as np

from reverse_escape_profile import DEST
from reverse_escape_tangent import CACHE

WIDTHS = (.01, .015, .02, .025, .03)
PRIMARY = (.01, .02, .03)


def boundaries(rows):
    cycles = np.array([r["cycle"] for r in rows])
    np.testing.assert_array_equal(cycles, np.arange(1, len(rows)+1))
    quiet = np.array([r["escapes"] == 0 for r in rows])
    cuts = np.diff(np.r_[False, quiet, False].astype(int))
    intervals = [[int(a+1),int(b)] for a,b in zip(np.where(cuts==1)[0],np.where(cuts==-1)[0])]
    bounded = [pair for pair in intervals if 1<pair[0] and pair[1]<len(rows) and pair[1]>pair[0]]
    pair = bounded[0] if bounded and not quiet[0] else None
    return dict(intervals=intervals, closure=pair[0] if pair else None,
                reopening=pair[1]+1 if pair else None,
                trough=int(1+np.argmin([r["peak"] for r in rows])),
                counts=[r["escapes"] for r in rows], peaks=[r["peak"] for r in rows])


def write_gz(path, content):
    raw = json.dumps(content, separators=(",", ":")).encode()
    path.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    return hashlib.sha256(raw).hexdigest()


def main():
    result, signed, finer = {}, {}, {}
    for sigma in WIDTHS:
        key = f"{sigma:g}"
        for level, out in (("fine",finer),("high",result)):
            data = json.loads((CACHE / f"final_{level}_{key}.json").read_text())
            out[key] = boundaries(data["epochs"])
            if level == "high":
                signed[key] = data
    negative = json.loads((CACHE / "selected_high_0.03.json").read_text())
    out = dict(physical_widths=list(WIDTHS), primary_widths=list(PRIMARY),
               predictor="Direct high-grid spherical tangent dynamics applied to the frozen kick; 1,536 cells, 32 eccentric phases, step 0.0015.",
               rule="All intervals are inclusive. First gap has at least two quiet windows and open neighbors. Reopening is first subsequent open window.",
               primary_forecast=result, fine_grid=finer,
               rejected_coarse_candidate_at_3_percent=boundaries(negative["epochs"]),
               live_checks="Fine and combined nonlinear grids for all five widths, extra radial/phase/time refinement for the three primary widths. Matched unforced controls and live negative control.",
               sha256_profile=hashlib.sha256((DEST/"profile.json").read_bytes()).hexdigest(),
               sha256_uncompressed_signed=write_gz(DEST/"forecast_work.json.gz",signed))
    (DEST/"forecast.json").write_text(json.dumps(out, indent=2)+"\n")
    for key, rec in result.items():
        print(key, rec["intervals"],rec["reopening"],rec["trough"])


if __name__=="__main__":
    main()
