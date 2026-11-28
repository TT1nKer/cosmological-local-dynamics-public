"""Test the registered cold clock windows with dispersion in the gravitating source."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

from check_live_escape_modes import DEFICIT, K, L, OM, PERIOD, R, ROOT, follow, geometry

DEST = ROOT / "results/warm_escape_windows"
RAW = ROOT / "tmp/warm_escape_windows/runs"
PROTOCOL = json.loads((DEST / "protocol.json").read_text())
FIXED = PROTOCOL["fixed_inputs"]
ETA, EPS = FIXED["eta"], FIXED["coherent_amplitude"]
BAND = np.array([FIXED["squared_pericentre_over_R2"]])
PHASES = 2*np.pi*np.arange(FIXED["uniform_launch_clocks"])/FIXED["uniform_launch_clocks"]
WINDOWS = FIXED["windows"]
# cells, velocity nodes, source dt, source steps per stored frame, tracer dt
LEVELS = {"coarse": (512, 5, .004, 2, .001),
          "fine": (1024, 9, .002, 3, .0005),
          "radial": (1536, 9, .002, 3, .0005),
          "velocity": (1024, 17, .002, 3, .0005),
          "time": (1024, 9, .001, 3, .00025)}


def initial_rates(pair, mode, sigma, cells, nodes, epsilon, jeans, balanced):
    a = np.linspace(0, R, cells+1)
    x = a*a
    coherent = np.zeros_like(a)
    if mode != "control":
        g = CubicSpline(np.square(pair["radius"]), pair["profiles"][{"A":0, "B":1}[mode]])
        coherent = -2*epsilon*OM*(g(x, 1)-g(L, 1))/(K*(3*(1+ETA)-5*ETA*x/L))
    z, weights = roots_legendre(nodes)
    circular_rate = np.sqrt(K*(1+ETA*(1-x/L))-1)
    spread = sigma*circular_rate*(1-x/L)/(1-BAND[0])
    rates = coherent[None,:]+np.sqrt(3)*z[:,None]*spread
    correction = np.zeros_like(a)
    if jeans or balanced:
        u = x/L
        scale = (sigma/(1-BAND[0]))**2
        underlying = circular_rate**2
        H = scale*underlying*(1-u)**2
        dH = scale*(-K*ETA*(1-u)**2-2*underlying*(1-u))
        correction = 4*H + 2*u*(dH-H*5*ETA/(3*(1+ETA)-5*ETA*u))
    correction = np.broadcast_to(correction, rates.shape)
    weights = weights/2
    if balanced:
        # At fixed radius, d(j_c)/dr = r^3*kappa^2. The two equal signs
        # retain the existing uniform radial marginal and zero w-j covariance.
        kappa = np.sqrt(4*underlying-2*K*ETA*u)
        width = np.sqrt(1.5*(1-z*z))[:,None]*kappa*spread
        correction = np.concatenate((correction+width, correction-width))
        rates = np.tile(rates, (2,1))
        weights = np.tile(weights/2, 2)
    if np.min(circular_rate**2+correction) <= 0:
        raise ValueError("angular momentum squared must be positive")
    return weights, rates, correction


def one_run(exe, tmp, pair, case):
    level, mode, sigma, multiple, jeans, balanced, direct = case
    epsilon = multiple*EPS
    cells, nv, dt, stride, orbit_dt = LEVELS[level]
    nv = nv if sigma else 1
    key = f"{level}_{mode}_{sigma:.8g}"
    if jeans:
        key += "_jeans"
    if balanced:
        key += "_balanced"
    if direct:
        key += "_direct"
    if multiple != 1:
        key += f"_eps{multiple:g}"
    field_dt = stride*dt
    tau = geometry(BAND[0], ETA)[2]
    windows = [(int(np.floor((c*PERIOD-tau)/field_dt))-1,
                int(np.ceil(((c+1)*PERIOD+2.2*tau)/field_dt))+3) for c in WINDOWS]
    weights, rates, correction = initial_rates(pair, mode, sigma, cells, nv, epsilon, jeans, balanced)
    header = [cells, len(weights), stride, *windows[0], *windows[1], dt, ETA, epsilon, int(direct)]
    stream = " ".join(map(str, header))+"\n"+" ".join(map(repr_float, weights))+"\n"
    stream += " ".join(map(repr_float, correction.ravel()))+"\n"+" ".join(map(repr_float, rates.ravel()))
    path = tmp / f"{key}.bin"
    sim = subprocess.run([exe, path], input=stream, text=True, capture_output=True)
    if sim.returncode:
        raise RuntimeError(f"{key} source failed: {sim.stderr.strip()}")
    diagnostics = json.loads(sim.stdout)
    if diagnostics["max_total_mass_residual"] > 1e-10:
        raise ValueError("edge mass drift")
    frames = np.memmap(path, np.float64, mode="r").reshape(-1, cells+1)
    epochs = []
    offset = 0
    for (lo, hi), cycle in zip(windows, WINDOWS):
        count = hi-lo+1
        measured = follow(frames[offset:offset+count], lo*field_dt, field_dt,
                          orbit_dt, ETA, epsilon, cycle, BAND, PHASES)
        if measured["energy_classification_disagreements"] or measured["max_scaled_energy_residual"] > 1e-6:
            raise ValueError(f"{key} inconsistent outgoing energies")
        work = np.array(measured["kicks"][0])
        epochs.append(dict(cycle=cycle, escapes=int(np.sum(work>DEFICIT)),
                           max_work=float(work.max()), min_work=float(work.min()),
                           scaled_energy_residual=measured["max_scaled_energy_residual"],
                           work=work.tolist()))
        offset += count
    if offset != len(frames):
        raise ValueError("source frame count mismatch")
    del frames
    path.unlink()
    out = dict(level=level, mode=mode, sigma=sigma, epsilon=epsilon, jeans=jeans, balanced=balanced, direct=direct, streams=len(weights), radial_cells=cells, velocity_nodes=nv,
               source_dt=dt, field_dt=field_dt, tracer_dt=orbit_dt, diagnostics=diagnostics,
               epochs=epochs)
    # Write only complete outputs; preserve independent runs when a different case fails.
    target = RAW / f"{key}.json"
    pending = target.with_suffix(".partial")
    pending.write_text(json.dumps(out, separators=(",", ":"))+"\n")
    pending.replace(target)
    print(key, [(e["escapes"], round(e["max_work"], 5)) for e in epochs],
          "minJac", round(diagnostics["min_sheet_jacobian"],4), flush=True)


def repr_float(x):
    return repr(float(x))


def suite_cases():
    primary = PROTOCOL["primary_widths_sigma_over_local_circular_speed_at_focus"]
    cases = [(l, m, s, 1, False, False, False) for l in ("coarse","fine")
             for m in ("A","B","control") for s in primary]
    cases.extend((l, "A", s, 1, False, False, False) for l in ("coarse","fine")
                 for s in (.0022,.0024))
    cases.extend((l, "A", s, 1, False, False, False) for l in ("radial","time","velocity")
                 for s in (.001,.003))
    cases.extend(("fine", m, s, 1, False, False, True) for m in ("A","control")
                 for s in (.003,.01))
    cases.extend((l, "A", s, 4, False, False, True) for l in ("coarse","fine")
                 for s in (.0044,.0048))
    cases.extend((l, m, s, 1, True, False, l=="fine" and m=="A" and s==.01) for l in ("coarse","fine")
                 for m in ("A","control") for s in (.003,.01))
    cases.extend((l, m, s, 1, False, True, True) for l in ("coarse","fine")
                 for m in ("A","control") for s in (.003,.01))
    cases.extend(("radial", "A", s, 1, False, True, True) for s in (.003,.01))
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", nargs="+", default=["coarse","fine"], choices=list(LEVELS))
    parser.add_argument("--modes", nargs="+", default=["A","B","control"], choices=["A","B","control"])
    parser.add_argument("--sigmas", nargs="+", type=float, default=PROTOCOL["primary_widths_sigma_over_local_circular_speed_at_focus"])
    parser.add_argument("--suite", action="store_true", help="reproduce all reported production configurations")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--amplitude-factor", type=float, default=1)
    parser.add_argument("--jeans", action="store_true")
    parser.add_argument("--balanced", action="store_true")
    parser.add_argument("--direct", action="store_true")
    args = parser.parse_args()
    if args.jeans and args.balanced:
        parser.error("choose a single supplementary preparation")
    RAW.mkdir(parents=True, exist_ok=True)
    pair = json.loads((ROOT/"results/escape_inverse/checks.json").read_text())["ambiguities"][-1]
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        exe = tmp / "warm_source"
        subprocess.run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra",
                        ROOT/"scripts/evolve_warm_escape_source.cpp", "-o", exe], check=True)
        cases = [(lev, m, s, args.amplitude_factor, args.jeans, args.balanced, args.direct) for lev in args.levels for s in args.sigmas for m in args.modes]
        if args.suite:
            cases = suite_cases()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(lambda c: one_run(exe, tmp, pair, c), cases))


if __name__ == "__main__":
    main()
