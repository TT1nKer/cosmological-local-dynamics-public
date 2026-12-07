"""Screen a registered candidate list with the first cohort's rules and split early from later rows.

The directory named by COMET_COHORT_DIR must hold protocol.json with its ordered "candidates".
Every candidate is screened and every one meeting the coverage rules is selected. The coverage
rules, row filters, anchor date and data cutoff are those of comet_cohort_data.classify, unchanged.
"""

from collections import Counter
import hashlib

from comet_cohort_data import CACHE, OUT, classify, load, raw, save, session, terrestrial_stations


def main():
    protocol = load(OUT/"protocol.json")
    names = [c["designation"] for c in protocol["candidates"]]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate designation in the registered candidate list")
    first = load(OUT.parent/"comet_weighting/roster.json")
    if set(names) & set(first["selected"]) or "C/2024 L5" in names:
        raise ValueError("A registered candidate was already used")
    sitepath = CACHE/"stations.html"
    if hashlib.sha256(sitepath.read_bytes()).hexdigest() != first["station_table_sha256"]:
        raise ValueError("The archived observatory table has changed")
    stations = terrestrial_stations(sitepath.read_text())
    client = session()
    roster, training, holdout = {}, {}, {}
    for count, item in enumerate(protocol["candidates"], 1):
        des = item["designation"]
        lines = raw(des, client)
        record, train, future = classify(des, lines, stations)
        roster[des] = {**{k: v for k, v in item.items() if k != "designation"}, **record,
                       "mpc_raw_sha256": hashlib.sha256(("\n".join(lines)+"\n").encode()).hexdigest()}
        if train:
            training[des], holdout[des] = train, future
        if count % 10 == 0:
            print("screened", count, "selected", len(training), flush=True)
    used = {r[77:80] for data in (training, holdout) for rows in data.values() for _, r in rows}
    save(OUT/"roster.json", {"protocol_sha256": hashlib.sha256((OUT/"protocol.json").read_bytes()).hexdigest(),
                             "station_table_sha256": first["station_table_sha256"],
                             "candidates": roster, "selected": list(training)})
    save(OUT/"stations.json", {c: stations[c] for c in sorted(used)})
    save(OUT/"training.json.gz", training)
    save(OUT/"holdout.json.gz", holdout)
    print("Selected", len(training), "of", len(roster), Counter(r["status"] for r in roster.values()), flush=True)


if __name__ == "__main__":
    main()
