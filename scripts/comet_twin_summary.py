"""Compare real down-weighting outcomes with their noise-only twins, one vote per comet."""

import argparse
from pathlib import Path

import numpy as np

from comet_cohort_data import ROOT, load, namefile, save
from comet_twin import ARCS, classify

BINS = (0.05, 0.5)


def wilson(k, n):
    if not n:
        return None
    z, p = 1.959963984540054, k/n
    c, h = (p+z*z/(2*n))/(1+z*z/n), z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return [float(c-h), float(c+h)]


def upper(real, twin):
    """One-sided Monte Carlo p-value that a twin value is at least the real one."""
    twin = np.asarray(twin)
    return float((1+np.sum(twin >= real))/(1+len(twin)))


def summarize(rows, draws):
    real = np.array([r["real"]["class"] for r in rows])
    cls = np.array([classify(np.array(r["twin"]["ordinary"][:draws]), np.array(r["twin"]["downweight"][:draws]))
                    for r in rows])
    gains, harms = (cls == 1).sum(0), (cls == -1).sum(0)
    q = lambda v: [float(x) for x in np.quantile(v, [.025, .5, .975])]
    out = {"n": len(rows), "draws": int(draws),
           "real": {"gain": int((real == 1).sum()), "harm": int((real == -1).sum()), "smaller": int((real == 0).sum())},
           "real_minus_twin_mean": {"gain": float((real == 1).sum()-gains.mean()),
                                    "harm": float((real == -1).sum()-harms.mean())},
           "twin_cohorts": {"gain_mean": float(gains.mean()), "gain_q025_q50_q975": q(gains),
                            "harm_mean": float(harms.mean()), "harm_q025_q50_q975": q(harms),
                            "gain_minus_harm_q025_q50_q975": q(gains-harms),
                            "gain_min_max": [int(gains.min()), int(gains.max())],
                            "harm_min_max": [int(harms.min()), int(harms.max())],
                            "p_gain_at_least_real": upper((real == 1).sum(), gains),
                            "p_harm_at_least_real": upper((real == -1).sum(), harms),
                            "p_harm_at_most_real": upper(-(real == -1).sum(), -harms),
                            "p_gain_minus_harm_at_least_real": upper((real == 1).sum()-(real == -1).sum(), gains-harms)},
           "median_error_arcsec": {
               "real_ordinary": float(np.median([r["real"]["ordinary"] for r in rows])),
               "real_downweight": float(np.median([r["real"]["downweight"] for r in rows])),
               "twin_ordinary_q025_q50_q975": q(np.median([r["twin"]["ordinary"][:draws] for r in rows], axis=0)),
               "twin_downweight_q025_q50_q975": q(np.median([r["twin"]["downweight"][:draws] for r in rows], axis=0))},
           "comets_with_error_above_twin_q975": {
               key: int(sum(upper(r["real"][key], r["twin"][key][:draws]) <= .025 for r in rows))
               for key in ("ordinary", "downweight")},
           "median_displacement_arcsec": {
               "real": float(np.median([r["real"]["displacement"] for r in rows])),
               "twin_q025_q50_q975": q(np.median([r["twin"]["displacement"][:draws] for r in rows], axis=0))}}
    table = {}
    for key in ("displacement_one_year", "displacement", "top_median_residual"):
        p = np.array([r["p"][key] for r in rows])
        groups = {}
        edges = (0,)+BINS+(1.0000001,)
        for low, high in zip(edges[:-1], edges[1:]):
            pick = (p > low) & (p <= high) if low else (p <= high)
            g, h = int((real[pick] == 1).sum()), int((real[pick] == -1).sum())
            groups[f"p<={high:.2f}" if high <= 1 else f"p>{low:.2f}"] = {
                "n": int(pick.sum()), "gain": g, "harm": h, "smaller": int(pick.sum())-g-h,
                "gain_fraction_wilson95": wilson(g, int(pick.sum())), "harm_fraction_wilson95": wilson(h, int(pick.sum()))}
        table[key] = groups
    out["real_outcome_by_twin_p_value"] = table
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant", default="gaussian", help="gaussian, gaussian_x1.6 or permute")
    parser.add_argument("--source", default=str(ROOT/"results/comet_weighting"))
    parser.add_argument("--out", default=str(ROOT/"results/comet_weighting_twins"))
    args = parser.parse_args()
    names = load(Path(args.source)/"roster.json")["selected"]
    data = {d: load(ROOT/"tmp/comet_twins"/args.variant/(namefile(d)+".json.gz")) for d in names}
    first = next(iter(data.values()))
    comets, summary = [], {"comets": len(names), "model": first.get("model", "gaussian"),
                           "sigma_scale": first.get("sigma_scale", 1.), "failures": {}}
    for label in ARCS:
        rows = []
        for des, item in data.items():
            if label+"_failure" in item:
                summary["failures"].setdefault(label, []).append(des)
            if label not in item:
                continue
            row = dict(item[label], designation=des)
            row["p"] = {k: upper(row["real"][k], row["twin"][k])
                        for k in ("displacement_one_year", "displacement", "top_median_residual")}
            rows.append(row)
            comets.append({"designation": des, "arc": label, "arc_days": ARCS[label], "n": row["n"], "k": row["k"],
                           "exposure_sigma_arcsec": row["exposure_sigma_arcsec"],
                           "night_sigma_arcsec": row["night_sigma_arcsec"], "draws": row["draws"],
                           "twin_failures": row["failures"], **{"real_"+k: v for k, v in row["real"].items()},
                           **{"p_"+k: v for k, v in row["p"].items()},
                           "twin_median_displacement": float(np.median(row["twin"]["displacement"])),
                           "twin_gain_fraction": float(np.mean(classify(np.array(row["twin"]["ordinary"]),
                                                                        np.array(row["twin"]["downweight"])) == 1)),
                           "twin_harm_fraction": float(np.mean(classify(np.array(row["twin"]["ordinary"]),
                                                                        np.array(row["twin"]["downweight"])) == -1))})
        draws = min(r["draws"] for r in rows)
        summary[label] = dict(arc_days=ARCS[label], **summarize(rows, draws))
        matched = [r for r in rows if "short" in data[r["designation"]]]
        if label != "short" and len(matched) != len(rows):
            summary[label+"_matched_short"] = dict(arc_days=ARCS[label], **summarize(matched, draws))
    out = Path(args.out)/args.variant
    out.mkdir(parents=True, exist_ok=True)
    save(out/"summary.json", summary)
    save(out/"by_comet.json", comets)
    for label in ARCS:
        s = summary[label]
        print(label, s["n"], "real", s["real"], "twin gain", s["twin_cohorts"]["gain_q025_q50_q975"],
              "harm", s["twin_cohorts"]["harm_q025_q50_q975"], "p", s["twin_cohorts"]["p_gain_at_least_real"],
              s["twin_cohorts"]["p_harm_at_least_real"])


if __name__ == "__main__":
    main()
