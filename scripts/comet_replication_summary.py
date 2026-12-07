"""Registered tests R1-R4 and their verdicts for a replication cohort (COMET_COHORT_DIR)."""

import numpy as np
from scipy.stats import binomtest, fisher_exact

from comet_cohort_data import OUT, load, namefile, save
from comet_cohort_summary import proportion, records

FIRST = {"n": 96, "gain": 40, "harm": 9}


def stratum(des):
    year = int(des[2:6])
    return "2024" if year >= 2024 else "2021-2023 remainder" if year >= 2021 else \
        "2018-2020 remainder" if year >= 2018 else "2010-2017"


def tests(names, rows, same):
    """names: every selected comet. rows: those with a primary fit. same: same-row comparisons."""
    n = len(names)
    gain, harm = sum(r["practical_gain"] for r in rows), sum(r["practical_harm"] for r in rows)
    out = {"selected": n, "primary_fit_failures": n-len(rows),
           "practical_gain": proportion(gain, n), "practical_harm": proportion(harm, n), "smaller_change": n-gain-harm,
           "strong_gain": sum(bool(r["strong_gain"]) for r in rows), "strong_harm": sum(bool(r["strong_harm"]) for r in rows)}
    informative = n >= 30 and gain+harm >= 12
    r1 = float(binomtest(gain, gain+harm, .5, alternative="greater").pvalue) if gain+harm else 1.
    r2 = {key: float(fisher_exact([[k, n-k], [FIRST[key], FIRST["n"]-FIRST[key]]])[1])
          for key, k in (("gain", gain), ("harm", harm))}
    compatible = min(r2.values()) >= .05
    if gain <= harm or not compatible:
        verdict = "incidence_failed"
    elif not informative or r1 >= .05:
        verdict = "incidence_undetermined"
    else:
        verdict = "incidence_replicated"
    if not informative and verdict == "incidence_failed":
        verdict = "incidence_undetermined"
    out.update(R1_one_sided_binomial_p=r1, R2_fisher_two_sided_p=r2, R1_R2_informative=informative, incidence=verdict)
    matched = [r for r in rows if "short" in r]
    short_only = sum(r["short"]["practical_harm"] and not r["practical_harm"] for r in matched)
    long_only = sum(r["practical_harm"] and not r["short"]["practical_harm"] for r in matched)
    short_harm, long_harm = (sum(r["short"]["practical_harm"] for r in matched), sum(r["practical_harm"] for r in matched))
    r3 = float(binomtest(short_only, short_only+long_only, .5, alternative="greater").pvalue) if short_only+long_only else 1.
    if short_harm <= long_harm:
        arc = "short_arc_harm_failed"
    elif short_only+long_only >= 8 and r3 < .05:
        arc = "short_arc_harm_replicated"
    else:
        arc = "short_arc_harm_direction_only"
    out.update(matched=len(matched), short_arc_harm=proportion(short_harm, len(matched)),
               long_arc_harm_matched=proportion(long_harm, len(matched)), short_only=short_only, long_only=long_only,
               R3_one_sided_mcnemar_p=r3, short_arc=arc)
    pairs = [same[r["designation"]] for r in matched if r["designation"] in same]
    if pairs:
        ratios = np.array([p["displacement34"]/p["displacement82"] for p in pairs if p["displacement82"] > 0])
        larger = sum(p["displacement34"] > p["displacement82"] for p in pairs)
        rng = np.random.default_rng(20261206)
        boot = np.quantile(np.median(rng.choice(ratios, size=(10000, len(ratios))), axis=1), [.025, .975])
        ok = larger/len(pairs) >= 2/3 and np.median(ratios) >= 2
        out.update(same_row_pairs=len(pairs), larger_short_displacement=proportion(larger, len(pairs)),
                   median_paired_ratio=float(np.median(ratios)), median_paired_ratio_bootstrap95=boot.tolist(),
                   same_row="same_row_sensitivity_undetermined" if len(pairs) < 20 else
                   "same_row_sensitivity_replicated" if ok else "same_row_sensitivity_failed")
    return out


def main():
    names = load(OUT/"roster.json")["selected"]
    rows = records()
    same_path = OUT/"same_rows_scores.json"
    same = load(same_path)["comets"] if same_path.exists() else {}
    groups = sorted({stratum(d) for d in names})
    result = {"all": tests(names, rows, same),
              "by_stratum": {g: tests([d for d in names if stratum(d) == g],
                                      [r for r in rows if stratum(r["designation"]) == g], same) for g in groups}}
    save(OUT/"replication_summary.json", result)
    a = result["all"]
    print(a["selected"], "gain", a["practical_gain"]["count"], "harm", a["practical_harm"]["count"], a["incidence"],
          a["short_arc"], a.get("same_row"))


if __name__ == "__main__":
    main()
