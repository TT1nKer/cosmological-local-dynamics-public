"""Noise-only twins of each comet's early arc.

For one comet and one arc length, take the early-only robust orbit as the truth of an
artificial world. Draw positions at the real times and observatories with Gaussian
station-night and exposure errors whose sizes are estimated robustly from the early
residuals. No drawn record is wrong. Run the unchanged selection and down-weighting on
each draw. The spread of outcomes says how far targeted down-weighting moves a forecast,
and how often it passes the practical thresholds, when there is nothing to find.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
from datetime import date
import hashlib
from multiprocessing import get_context
from pathlib import Path
import traceback

import numpy as np

from atlas_l5_orbit import ARCSEC, C, DAY, EPOCH, Planets
from comet_cohort_data import ROOT, coverage, enough, load, namefile, save
from comet_cohort_orbit import Arc, Trajectories, evaluate
from fit_atlas_l5 import Astrometry

ARCS = {"primary": 82, "inner": 55, "short": 34}
MAD = 1.482602218505602


def select(arc, base, lines):
    """The pilot, ranking and weights of comet_cohort_fit.arc_fit, from a given equal-weight orbit."""
    pilot = arc.fit(base, group=True, robust=True)
    pres, _ = arc.ordinary_data(pilot, False)
    pn = np.linalg.norm(pres, axis=1)
    k = min(5, max(1, len(arc.indices)//20))
    order = np.lexsort((lines[arc.indices], -pn))[:k]
    w = np.ones(len(arc.indices))
    w[order] = .1
    return pilot, pres, order, w


def scales(arc, pres):
    """Robust per-axis exposure and station-night error sizes about the pilot, in arcsec."""
    means = arc.means(pres)
    n = arc.count[arc.inv]
    multi = n > 1
    total = MAD*np.median(np.abs(means))
    if multi.sum() < 4:
        return 0., float(total)
    within = (pres-means[arc.inv])[multi]/np.sqrt((n[multi]-1)/n[multi])[:, None]
    sw = MAD*np.median(np.abs(within))
    return float(sw), float(np.sqrt(max(0., total**2-sw**2*np.mean(1/arc.count))))


def night_means(arc, values):
    """Station-night means of an array whose second axis runs over exposures."""
    return arc.means(np.moveaxis(values, 1, 0)).swapaxes(0, 1)


def model_directions(obs, idx, offsets):
    """Unit vectors of the model sky positions, given offsets in each observed tangent frame."""
    tan = np.tan(offsets/ARCSEC)
    u = obs.observed[idx]+tan[:, :1]*obs.east[idx]+tan[:, 1:]*obs.north[idx]
    return u/np.linalg.norm(u, axis=1)[:, None]


def frame(u):
    east = np.stack([-u[:, 1], u[:, 0], np.zeros(len(u))], axis=1)
    east /= np.linalg.norm(east, axis=1)[:, None]
    return east, np.cross(u, east)


def draw_noise(rng, inv, groups, sw, sb):
    return rng.normal(0, sb, (groups, 2))[inv]+rng.normal(0, sw, (len(inv), 2))


def synthetic(obs, idx, model, noise):
    """A copy of the astrometry whose rows idx are the model directions displaced by noise."""
    east, north = frame(model)
    u = model+(noise[:, :1]*east+noise[:, 1:]*north)/ARCSEC
    u /= np.linalg.norm(u, axis=1)[:, None]
    twin = copy.copy(obs)
    twin.observed, twin.east, twin.north = obs.observed.copy(), obs.east.copy(), obs.north.copy()
    twin.observed[idx] = u
    twin.east[idx], twin.north[idx] = frame(u)
    return twin


def one_year(planets, epoch, states, anchor):
    """Geocentric directions at UTC noon 365 days after the anchor, as in the registered gate."""
    utc = anchor.toordinal()+1721424.5+365.5
    tt = utc+69.184/DAY
    g = np.deg2rad(357.53+.9856003*(tt-2451545))
    tdb = tt+(.001657*np.sin(g)+.000022*np.sin(2*g))/DAY
    t = np.array([tdb-EPOCH])
    earth = planets.direct(399, tdb)[0]
    out = []
    for start in range(0, len(states), 12):
        chunk = states[start:start+12]
        tr = Trajectories(planets, epoch, chunk, t)
        for j in range(len(chunk)):
            emit = t.copy()
            for _ in range(5):
                rel = tr.at(emit, j)[0, :3]-earth
                emit = t-np.linalg.norm(rel)/C
            out.append(rel/np.linalg.norm(rel))
    return np.array(out)


def separation(u, v):
    return ARCSEC*np.arctan2(np.linalg.norm(np.cross(u, v), axis=-1), np.sum(u*v, axis=-1))


def later_offsets(planets, late, epoch, states):
    ix = np.arange(len(late.t))
    out = []
    for start in range(0, len(states), 12):
        out.append(evaluate(planets, late, ix, epoch, states[start:start+12], tol=4e-12)[0])
    return np.concatenate(out)


def classify(e0, ew):
    gain = (e0 >= 1.25*ew) & (e0-ew >= 1)
    harm = (ew >= 1.25*e0) & (ew-e0 >= 1)
    return np.where(gain, 1, np.where(harm, -1, 0))


def twin_arc(planets, obs, late, ix, lines, anchor, des, label, real, draws, model="gaussian", scale=1.):
    epoch = real["epoch_jd_tdb"]-EPOCH
    arc = Arc(planets, obs, ix, epoch)
    e0_real, ew_real = np.array(real["states"]["ordinary"]), np.array(real["states"]["downweight"])
    truth, pres, order, _ = select(arc, e0_real, lines)
    sw, sb = (scale*v for v in scales(arc, pres))
    latearc = Arc(planets, late, np.arange(len(late.t)), epoch)
    # The default model keeps the seed of the first run; every variant has its own stream.
    variant = "" if (model, scale) == ("gaussian", 1.) else f"|{model}|{scale:g}"
    seed = int(hashlib.sha256(("twin|"+des+"|"+label+variant).encode()).hexdigest()[:16], 16)
    rng = np.random.Generator(np.random.PCG64(seed))
    night = arc.means(pres)
    within = pres-night[arc.inv]

    def errors(target, early):
        if model == "gaussian":
            return draw_noise(rng, target.inv, len(target.labels), sw, sb)
        # The comet's own early residuals, reassigned at random: the same sizes, no timing.
        if early:
            return scale*(night[rng.permutation(len(night))][target.inv]+within[rng.permutation(len(within))])
        return scale*(night[rng.integers(len(night), size=len(target.labels))][target.inv]
                      + within[rng.integers(len(within), size=len(target.inv))])
    early_model = model_directions(obs, ix, arc.ordinary_data(truth, False)[0])
    states, top, failures = [], [], 0
    late_noise = []
    for _ in range(draws):
        noise = errors(arc, True)
        late_noise.append(errors(latearc, False))
        twin = synthetic(obs, ix, early_model, -noise)
        tarc = Arc(planets, twin, ix, epoch)
        try:
            base = tarc.fit(truth)
            _, tres, torder, w = select(tarc, base, lines)
            states += [base, tarc.fit(base, weights=w)]
            top.append(float(np.median(np.linalg.norm(tres, axis=1)[torder])))
        except (RuntimeError, ValueError, FloatingPointError):
            failures += 1
            late_noise.pop()
    every = np.array([e0_real, ew_real, truth]+states)
    f = later_offsets(planets, late, epoch, every)
    median_norm = lambda values: np.median(np.linalg.norm(night_means(latearc, values), axis=-1), axis=-1)
    real_e = median_norm(f[:2])
    real_d = float(median_norm(f[1:2]-f[0:1])[0])
    pair = f[3:].reshape(-1, 2, len(late.t), 2)
    target = f[2][None]+np.array(late_noise).reshape(-1, len(late.t), 2)
    twin_e0, twin_ew = median_norm(pair[:, 0]-target), median_norm(pair[:, 1]-target)
    twin_d = median_norm(pair[:, 1]-pair[:, 0])
    year = one_year(planets, epoch, every, anchor)
    year_pair = year[3:].reshape(-1, 2, 3)
    return {"n": len(ix), "groups": len(arc.labels), "k": len(order), "later_groups": len(latearc.labels),
            "exposure_sigma_arcsec": sw, "night_sigma_arcsec": sb, "draws": len(late_noise), "failures": failures,
            "real": {"ordinary": float(real_e[0]), "downweight": float(real_e[1]),
                     "class": int(classify(real_e[0], real_e[1])), "displacement": real_d,
                     "displacement_one_year": float(separation(year[0], year[1])),
                     "top_median_residual": float(np.median(np.linalg.norm(pres, axis=1)[order]))},
            "twin": {"ordinary": twin_e0.tolist(), "downweight": twin_ew.tolist(), "displacement": twin_d.tolist(),
                     "displacement_one_year": separation(year_pair[:, 0], year_pair[:, 1]).tolist(),
                     "top_median_residual": top}}


def init(source, out, draws, model="gaussian", scale=1.):
    global PLANETS, EARLY, LATE, STATIONS, ROSTER, SOURCE, OUT, DRAWS, MODEL, SCALE
    SOURCE, OUT, DRAWS, MODEL, SCALE = Path(source), Path(out), draws, model, scale
    PLANETS = Planets(last="2026-12-01")
    EARLY, LATE = load(SOURCE/"training.json.gz"), load(SOURCE/"holdout.json.gz")
    STATIONS, ROSTER = load(SOURCE/"stations.json"), load(SOURCE/"roster.json")["candidates"]


def twin_one(des):
    path = OUT/(namefile(des)+".json.gz")
    if path.exists():
        return des, "cached"
    fit = load(SOURCE/"fits"/(namefile(des)+".json.gz"))
    if fit["status"] != "fit":
        return des, fit["status"]
    rows = EARLY[des]
    obs = Astrometry(PLANETS, [s for _, s in rows], STATIONS)
    late = Astrometry(PLANETS, [s for _, s in LATE[des]], STATIONS)
    lines = np.array([i for i, _ in rows])
    anchor = date.fromisoformat(ROSTER[des]["anchor"])
    days = np.array([(date.fromisoformat(s)-anchor).days for s in obs.nights])
    frozen = {"primary": fit["primary"], "short": fit.get("short"), "inner": fit["gate"].get("inner_fit")}
    result = {"designation": des, "draws_requested": DRAWS, "model": MODEL, "sigma_scale": SCALE}
    for label, last in ARCS.items():
        if frozen[label] is None:
            continue
        try:
            result[label] = twin_arc(PLANETS, obs, late, np.flatnonzero(days <= last), lines, anchor, des, label,
                                     frozen[label], DRAWS, MODEL, SCALE)
        except Exception:
            result[label+"_failure"] = traceback.format_exc()
    save(path, result)
    return des, " ".join(k for k in result if k in ARCS or k.endswith("failure"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", default=str(ROOT/"results/comet_weighting"))
    parser.add_argument("--out", default=str(ROOT/"tmp/comet_twins/gaussian"),
                        help="directory for the raw draws, which are regenerated from the seeds and not archived")
    parser.add_argument("--draws", type=int, default=200)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--model", choices=("gaussian", "permute"), default="gaussian",
                        help="gaussian: robust error sizes; permute: the comet's own early residuals in random order")
    parser.add_argument("--scale", type=float, default=1., help="multiply every drawn error by this factor")
    parser.add_argument("--shard", default="0/1", help="i/n: process every n-th object starting at i")
    parser.add_argument("objects", nargs="*")
    args = parser.parse_args()
    Path(args.out).mkdir(parents=True, exist_ok=True)
    names = args.objects or load(Path(args.source)/"roster.json")["selected"]
    i, n = map(int, args.shard.split("/"))
    names = names[i::n]
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn"), initializer=init,
                             initargs=(args.source, args.out, args.draws, args.model, args.scale)) as pool:
        jobs = [pool.submit(twin_one, d) for d in names]
        for j, f in enumerate(as_completed(jobs), 1):
            print(j, len(names), *f.result(), flush=True)


if __name__ == "__main__":
    main()
