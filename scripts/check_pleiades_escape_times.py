"""Test reconstructed Pleiades escape times for an interior deficit and recovery."""
import json

import numpy as np
from scipy.optimize import root
from scipy.special import softmax
from scipy.ndimage import gaussian_filter1d

from compare_pal5_external import DEST, RAW, verify_sources

DRAWS = 50000
SEED = 20261121


def read_catalogs():
    rows = (RAW / "heyl-table5.dat").read_bytes().splitlines()
    ids = np.array([int(row[:19]) for row in rows], dtype=np.int64)
    t = np.array([float(row[135:140]) for row in rows])
    speed = np.array([float(row[130:134]) for row in rows])
    assert len(set(ids)) == len(rows)
    dr3 = {}
    for row in (RAW / "vaher-table4.dat").read_bytes().splitlines():
        if row[74:94].strip() != b"Pleiades":
            continue
        key = int(row[:19])
        assert key not in dr3
        dr3[key] = (float(row[64:68]), float(row[69:73]))
    fugitives = {key for key,(member,fugitive) in dr3.items() if member < .10 and fugitive >= .10}
    match = np.isin(ids, list(fugitives))
    return ids, t, speed, match, dr3, fugitives


def histogram(t, width, lower=0, upper=100):
    edges = np.arange(lower, upper+width/2, width)
    inside = t[(t > lower) & (t <= upper)]
    labels = np.searchsorted(edges[1:], inside, side="left")
    return edges, np.bincount(labels, minlength=len(edges)-1)


def smooth_null(counts, degree=2):
    # Condition on the total. Fit the log-intensity moments on equally spaced bins.
    x = np.linspace(-1., 1., len(counts))
    features = np.column_stack([x**k for k in range(1, degree+1)])
    moments = counts @ features / counts.sum()
    fit = root(lambda beta: softmax(features @ beta) @ features - moments, np.zeros(degree))
    if not fit.success:
        raise RuntimeError(fit.message)
    return softmax(features @ fit.x)


def scan(samples):
    prefix = np.pad(np.cumsum(samples, axis=1), ((0,0),(1,0)))
    best = np.zeros(len(samples))
    winning_start = np.full(len(samples), -1)
    winning_width = np.zeros(len(samples), dtype=int)
    for width in (1, 2, 3):
        for start in range(width, samples.shape[1] - 2*width + 1):
            left = prefix[:,start] - prefix[:,start-width]
            middle = prefix[:,start+width] - prefix[:,start]
            right = prefix[:,start+2*width] - prefix[:,start+width]
            # Require a dip on both sides and prevent a single high flank from dominating.
            statistic = np.minimum((left-middle)/np.sqrt(np.maximum(left+middle, 1)),
                                   (right-middle)/np.sqrt(np.maximum(right+middle, 1)))
            better = statistic > best
            winning_start[better] = start
            winning_width[better] = width
            best = np.maximum(best, statistic)
    return best, winning_start, winning_width


def run_scan(t, width, rng, injection=False, lower=0, degree=2, upper=100):
    edges, counts = histogram(t, width, lower, upper)
    result = dict(edges=edges.tolist(), counts=counts.tolist(), total=int(counts.sum()))
    if counts.sum() < 10:
        return result
    prob = smooth_null(counts, degree)
    stat, idx, span = scan(counts[None,:])
    peak = float(stat[0])
    result["statistic"] = peak
    if span[0]:
        i, w = idx[0], span[0]
        result["trough_myr"] = [edges[i], edges[i+w]]
        result["flanks_and_trough_counts"] = [int(counts[a:a+w].sum()) for a in (i-w,i,i+w)]
    null_stats = scan(rng.multinomial(counts.sum(), prob, size=DRAWS))[0]
    extreme = int((null_stats >= peak-1e-12).sum())
    result.update(null_expected=(counts.sum()*prob).tolist(), exceedances=extreme,
                  scan_p=(1+extreme)/(1+DRAWS))
    if injection or lower or degree != 2:
        def deviance(hist, p):
            keep = hist > 0
            return float(2 * (hist[keep] @ np.log(hist[keep] / (hist.sum()*p[keep]))))
        dev = deviance(counts, prob)
        check_rng = np.random.default_rng(SEED + 100 + int(lower) + degree)
        gof_mocks = check_rng.multinomial(counts.sum(), prob, size=3000)
        tail = sum(deviance(h, smooth_null(h, degree)) >= dev-1e-12 for h in gof_mocks)
        result.update(global_deviance=dev, refitted_deviance_p=(1+tail)/(1+len(gof_mocks)))
    if injection:
        # Illustrative power at a chosen 10-Myr window in the middle of the survey.
        # Blur the injected deficit in age, with the external smooth trend held fixed.
        power = []
        for depth in (.5, 1.):
            for scatter in (0, 5):
                fine_age = np.arange(.05, 100, .1)
                missing = ((fine_age >= 45) & (fine_age < 55)).astype(float)*depth
                if scatter:
                    missing = gaussian_filter1d(missing, scatter/.1, mode="constant")
                surviving = (1-missing).reshape(len(counts),-1).mean(axis=1)
                p = prob*surviving
                stats = scan(rng.multinomial(counts.sum(), p/p.sum(), size=5000))[0]
                null = np.sort(null_stats)
                pvals = (1+DRAWS-np.searchsorted(null, stats-1e-12))/(DRAWS+1)
                power.append(dict(depth=depth,blur_myr=scatter,detection_rate=float((pvals<.05).mean())))
        result["conditional_injection_power"] = power
    return result


def main():
    verify_sources()
    ids, t, speed, match, dr3, fugitives = read_catalogs()
    inside = (t > 0) & (t <= 100)
    split = np.median(speed[inside])
    rng = np.random.default_rng(SEED)
    results = dict(draws=DRAWS, seed=SEED, heyl_rows=len(ids), vaher_pleiades=len(dr3),
                   vaher_threshold_count=len(fugitives), common_ids=int(np.isin(ids,list(dr3)).sum()),
                   selected_common=int(match.sum()), selected_in_100=int((match&inside).sum()),
                   speed_split_kms=float(split), primary=run_scan(t, 5, rng, injection=True),
                   secondary={})
    samples = [("2.5_myr", t, 2.5), ("10_myr", t, 10), ("slow", t[speed<=split], 5),
               ("fast", t[speed>split], 5), ("rv_traceback", t[match], 5)]
    for key, ages, width in samples:
        results["secondary"][key] = run_scan(ages, width, rng)
    results["secondary"]["omit_recent_10_myr"] = run_scan(t, 5, rng, lower=10)
    results["secondary"]["smooth_quartic"] = run_scan(t, 5, rng, degree=4)
    results["matched_objects"] = [dict(gaia_id=str(key), closest_approach_myr=float(age),
                                       pmemb=dr3[key][0], pfug=dr3[key][1])
                                  for key, age in zip(ids[match], t[match])]
    (DEST / "pleiades.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    for name, res in dict(primary=results["primary"], **results["secondary"]).items():
        print(name, res["total"], res.get("trough_myr"), res.get("flanks_and_trough_counts"),res.get("scan_p"))
    print(results["primary"]["conditional_injection_power"])


if __name__ == "__main__":
    main()
