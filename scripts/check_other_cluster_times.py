"""Apply the registered traceback trough screen to four additional Gaia catalogs."""
import json

import numpy as np

from check_pleiades_escape_times import run_scan, SEED
from compare_pal5_external import DEST, RAW, verify_sources

CLUSTERS = {"IC_2391": "IC 2391", "IC_2602": "IC 2602",
            "NGC_2451A": "NGC 2451 A", "alpha_Persei_cluster": "alpha Persei cluster"}


def holm(pvalues):
    ordered = sorted(pvalues, key=pvalues.get)
    adj = np.maximum.accumulate([pvalues[key]*(len(ordered)-i) for i,key in enumerate(ordered)])
    return {key:min(1., float(p)) for key,p in zip(ordered, adj)}


def main():
    from astropy.io import fits
    verify_sources()
    vaher = (RAW / "vaher-table4.dat").read_bytes().splitlines()
    rng = np.random.default_rng(SEED+1000)
    comparisons = {}
    for filename, label in CLUSTERS.items():
        with fits.open(RAW / f"final_{filename}.fits") as hdus:
            data = hdus[1].data
            current = data["current"]
            lookback = -data["tmin"][~current]
            source_ids = data["source_id"][~current]
            assert len(np.unique(data["source_id"])) == len(data)
            assert np.all(lookback[np.isfinite(lookback)] >= 0)
            row = dict(rows=len(data), current=int(current.sum()), past=int((~current).sum()),
                       finite_tmin_all=int(np.isfinite(data["tmin"]).sum()))
        common = {int(line[:19]) for line in vaher
                  if line[74:94].strip().decode() == label
                  and float(line[64:68]) < .10 and float(line[69:73]) >= .10}
        within = (lookback > 0) & (lookback <= 40)
        matched = np.isin(source_ids, list(common)) & within
        row.update(vaher_selected=len(common), overlap_in_40=int(matched.sum()),
                   valid_in_40=int(within.sum()))
        if not np.any(within):
            row["status"] = "No released past-member times in interval"
        else:
            row["primary"] = run_scan(lookback, 5, rng, upper=40)
            row["fine"] = run_scan(lookback, 2.5, rng, upper=40)
            row["at_pleiades_interval"] = row["primary"]["counts"][4:7]
            row["vaher_overlap_times_myr"] = lookback[matched].tolist()
        comparisons[label] = row
    pvalues = {"Pleiades":json.loads((DEST / "pleiades.json").read_text())["primary"]["scan_p"]}
    # An untestable family member cannot create a discovery. Include p=1 in family size only.
    pvalues.update({k:row.get("primary",{}).get("scan_p",1.) for k,row in comparisons.items()})
    output = dict(clusters=comparisons, holm_family=holm(pvalues),
                  absent_assigned_one_only_for_multiplicity=[k for k,row in comparisons.items() if "primary" not in row])
    (DEST / "multicluster.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    for label,row in comparisons.items():
        print(label, row["valid_in_40"], row.get("primary",{}).get("scan_p"), row.get("at_pleiades_interval"),
              row["overlap_in_40"])
    print(output["holm_family"])


if __name__ == "__main__":
    main()
