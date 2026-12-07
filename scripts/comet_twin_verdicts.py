"""Registered noise-baseline tests N1-N4 from the twin summaries of one sample.

Reads <twins>/<prefix>gaussian/summary.json and <twins>/<prefix>permute/summary.json
as written by comet_twin_summary.py and applies the definitions registered in
results/comet_weighting_extension/protocol.json without change.
"""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def arc(summary, key):
    block = summary[key]
    twin, error = block["twin_cohorts"], block["median_error_arcsec"]
    return {"n": block["n"], "real_gain": block["real"]["gain"], "real_harm": block["real"]["harm"],
            "twin_gain_q025_q50_q975": twin["gain_q025_q50_q975"],
            "twin_harm_q025_q50_q975": twin["harm_q025_q50_q975"],
            "p_gain_at_least_real": twin["p_gain_at_least_real"],
            "p_harm_at_least_real": twin["p_harm_at_least_real"],
            "p_harm_at_most_real": twin["p_harm_at_most_real"],
            "real_median_error_arcsec": [error["real_ordinary"], error["real_downweight"]],
            "twin_median_error_arcsec": [error["twin_ordinary_q025_q50_q975"][1],
                                         error["twin_downweight_q025_q50_q975"][1]]}


def verdicts(gaussian, permute):
    out = {"gaussian": {}, "permute": {}}
    for label, key in (("82", "primary"), ("34", "short")):
        g = out["gaussian"][label] = arc(gaussian, key)
        g["N1_gains_above_twin_q975"] = bool(g["real_gain"] > g["twin_gain_q025_q50_q975"][2])
        real, twin = g["real_median_error_arcsec"], g["twin_median_error_arcsec"]
        g["N3_real_smaller_with_downweight"] = bool(real[1] < real[0])
        g["N3_twin_larger_with_downweight"] = bool(twin[1] > twin[0])
        g["N3_held"] = g["N3_real_smaller_with_downweight"] and g["N3_twin_larger_with_downweight"]
        p = out["permute"][label] = arc(permute, key)
        gain, harm = p["twin_gain_q025_q50_q975"], p["twin_harm_q025_q50_q975"]
        if label == "82":
            p["N4_more_gains_than_twin_median"] = bool(p["real_gain"] > gain[1])
            p["N4_fewer_harms_than_twin_median"] = bool(p["real_harm"] < harm[1])
            p["N4_held"] = p["N4_more_gains_than_twin_median"] and p["N4_fewer_harms_than_twin_median"]
        else:
            p["N4_gain_inside_central95"] = bool(gain[0] <= p["real_gain"] <= gain[2])
            p["N4_harm_inside_central95"] = bool(harm[0] <= p["real_harm"] <= harm[2])
            p["N4_held"] = p["N4_gain_inside_central95"] and p["N4_harm_inside_central95"]
    short = out["gaussian"]["34"]
    short["N2_harms_at_or_below_twin_q975"] = bool(short["real_harm"] <= short["twin_harm_q025_q50_q975"][2])
    n1_82, n1_34 = (out["gaussian"][k]["N1_gains_above_twin_q975"] for k in ("82", "34"))
    n2 = short["N2_harms_at_or_below_twin_q975"]
    if not n1_82 or not n2:
        baseline = "noise_baseline_failed"
    elif n1_34:
        baseline = "noise_baseline_replicated"
    else:
        baseline = "noise_baseline_partial"
    out["noise_baseline"] = baseline
    out["cost_benefit"] = {k: out["gaussian"][k]["N3_held"] for k in ("82", "34")}
    out["timing"] = {k: out["permute"][k]["N4_held"] for k in ("82", "34")}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--twins", default=str(ROOT/"results/comet_weighting_twins"))
    parser.add_argument("--prefix", default="", help="Variant prefix, for example 'replication_'")
    args = parser.parse_args()
    base = Path(args.twins)
    result = verdicts(*(json.loads((base/(args.prefix+m)/"summary.json").read_text()) for m in ("gaussian", "permute")))
    (base/(args.prefix+"verdicts.json")).write_text(json.dumps(result, indent=1)+"\n")
    print(args.prefix or "first cohort", result["noise_baseline"], "N3", result["cost_benefit"], "N4", result["timing"])


if __name__ == "__main__":
    main()
