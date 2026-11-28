"""Resolve edge-of-scan reopenings for the two intermediate equilibria."""
import argparse
import gzip
import hashlib
import json
import numpy as np

from check_equilibrium_windows import DEFICIT
from freeze_escape_reversal import boundaries, write_gz
from reverse_escape_profile import DEST
from reverse_escape_tangent import CACHE
from check_equilibrium_windows import RAW

WIDTHS = (.02,.025)


def freeze():
    rows = {f"{s:g}":json.loads((CACHE/f"extended_high_{s:g}.json").read_text())["epochs"]
            for s in WIDTHS}
    primary = json.loads(gzip.decompress((DEST/"forecast_work.json.gz").read_bytes()))
    for key, epochs in rows.items():
        np.testing.assert_allclose([e["work"] for e in epochs[:28]],
                                   [e["work"] for e in primary[key]["epochs"]], rtol=0, atol=1e-13)
    summary = {key:boundaries(epochs) for key,epochs in rows.items()}
    (DEST/"extension_forecast.json").write_text(json.dumps({
        "signed_sha256": write_gz(DEST/"extension_forecast_work.json.gz",rows),
        "reason":"On the fine tangent grid the 2% and 2.5% gaps reached the original right edge. Extend the identical clock to 40 for those two widths. The original comparisons in 1..28 remain primary.",
        "high_grid":summary, "method":"Continuation of the frozen tangent dynamics; the first 28 signed windows are verified unchanged.",
        "verification":"Compare the independently evolved combined and refined nonlinear grids at 2 and 2.5 percent."},indent=2)+"\n")
    return summary


def verify(package):
    archive=DEST/"extension_work.json.gz"
    cases={} if package else json.loads(gzip.decompress(archive.read_bytes()))
    primary=json.loads(gzip.decompress((DEST/"verification.json.gz").read_bytes()))["live"]
    frozen=json.loads((DEST/"extension_forecast.json").read_text())
    raw=gzip.decompress((DEST/"extension_forecast_work.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest()==frozen["signed_sha256"]
    assert {s:boundaries(r) for s,r in json.loads(raw).items()}==frozen["high_grid"]
    for s in WIDTHS:
        levels = ("combined","refined","fine") if s==.025 else ("combined","refined")
        for level in levels:
            case=f"{level}_reversal_{s:g}_sheet_scan_to40"
            if package:
                cases[case]=json.loads((RAW/(case+".json")).read_text())["epochs"]
            rows=cases[case]
            assert len(rows)==40
            w=np.array([e["work"] for e in rows])
            assert w.shape==(40,384)
            np.testing.assert_array_equal((w>DEFICIT).sum(axis=1),[e["escapes"] for e in rows])
            if level in ("fine","combined") or s==.02:
                suffix = "_bins24" if level=="fine" else ""
                base=primary[case.replace("_to40","")+suffix]["epochs"]
                np.testing.assert_allclose(w[:28], [e["work"] for e in base],atol=1e-13,rtol=0)
    if package:
        write_gz(archive,cases)
    report={case:boundaries(rows) for case,rows in cases.items()}
    (DEST/"extension_checks.json").write_text(json.dumps(report,indent=2)+"\n")
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--package",action="store_true",help="package new live runs for verification")
    args=p.parse_args()
    result=verify(args.package) if args.verify or args.package else freeze()
    print({key:value["intervals"] for key,value in result.items()})
