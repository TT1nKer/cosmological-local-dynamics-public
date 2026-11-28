"""Record the prespecified equilibrium forecast using the finest tangent grid."""
import gzip
import hashlib
import json

import numpy as np

from predict_escape_response import DEFICIT, PHASES, ROOT, TMP

DEST = ROOT / "results/escape_response_dynamics"


def main():
    inputs = {level: json.loads((TMP / f"{level}_0.025.json").read_bytes())
              for level in ("coarse", "fine", "high", "extra")}
    primary = inputs["extra"]
    signed = json.dumps(primary, separators=(",", ":")).encode() + b"\n"
    name = "forecast_work.json.gz"
    compressed = gzip.compress(signed, compresslevel=9, mtime=0)
    epochs = primary["epochs"]
    refinement = {}
    for level, data in inputs.items():
        rows = data["epochs"]
        refinement[level] = dict(quiet=[r["cycle"] for r in rows if not r["escapes"]],
                                 counts_17_25=[rows[i]["escapes"] for i in (16, 24)],
                                 peak_7_15=[rows[i]["peak"] for i in (6, 14)])
    # A comparator only. These two older nonlinear runs never enter the tangent solver.
    with gzip.open(ROOT / "results/equilibrium_escape_windows/work.json.gz") as f:
        previous = json.load(f)
    lower, upper = [previous[f"fine_A_{s}_sheet_scan"]["epochs"] for s in (0.02, 0.03)]
    fraction = (.025**2-.02**2)/(.03**2-.02**2)
    interpolated = []
    for lo, hi in zip(lower, upper):
        work = (1-fraction)*np.asarray(lo["work"]) + fraction*np.asarray(hi["work"])
        interpolated.append(dict(cycle=lo["cycle"], escapes=int(sum(work > DEFICIT)), peak=float(max(work))))
    output = dict(
        protocol_commit="3e93b95", sigma=primary["sigma"], threshold=DEFICIT,
        phases=len(PHASES), primary_level="extra",
        rule="Finest parameter-free tangent solution. Quiet means zero counts on the unchanged grid.",
        epochs=[{k: row[k] for k in ("cycle", "escapes", "peak")} for row in epochs],
        linear_refinement=refinement, secondary_variance_interpolation=interpolated,
        signed_work_file=name, sha256_uncompressed=hashlib.sha256(signed).hexdigest(),
    )
    (DEST / name).write_bytes(compressed)
    (DEST / "forecast.json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(refinement))


if __name__ == "__main__":
    main()
