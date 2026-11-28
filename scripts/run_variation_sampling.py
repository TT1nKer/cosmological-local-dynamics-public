"""Exact stationary-source experiment for noncommuting variation limits."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from cosmolocal.variation_sampling import (
    iid_stationary_kurth, crossing_phases, binned_negative_variation,
    outward_flux, poisson_variation_rate, event_work_per_period,
    cic_current_variance,
)
from cosmolocal.spherical_vlasov import kurth_radial_sample

OUT = ROOT/'results/variation_sampling'


def save_csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def snapshot_discrepancy(q, v):
    n = len(q)
    right = np.arange(1, n+1)/n
    left = np.arange(n)/n
    errors = []
    for phase in np.linspace(0, np.pi, 9, endpoint=False):
        r = np.sort(np.linalg.norm(q*np.cos(phase)+v*np.sin(phase), axis=1))
        target = r**3
        errors.append(max(np.max(abs(right-target)), np.max(abs(left-target))))
    return max(errors)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true')
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    started = time.perf_counter()
    start_utc = datetime.now(timezone.utc).isoformat()
    powers = [8, 10, 12] if args.quick else [8, 10, 12, 14, 16, 18]
    replicates = 4 if args.quick else 24
    ensemble_replicates = 16 if args.quick else 512
    rows, checks, currents = [], [], []
    for method in ['iid', 'sobol']:
        for power in powers:
            n = 2**power
            for replicate in range(replicates):
                seed = 821000+replicate
                if method == 'iid':
                    q, v = iid_stationary_kurth(n, seed)
                else:
                    q, v, _ = kurth_radial_sample(power, seed=seed, R0=1., U0=0., C=1.)
                checks.append(dict(method=method, n=n, replicate=replicate, seed=seed,
                                   max_snapshot_cdf_error=snapshot_discrepancy(q, v),
                                   exact_event_work=event_work_per_period(q, v),
                                   annular_event_work=event_work_per_period(q, v, .1, 1.)))
                for radius in [.25, .5, .75, .9]:
                    out, inside, crossing = crossing_phases(q, v, radius)
                    configs = [('fixed_time', 128), ('consistent', round(np.sqrt(n))),
                               ('critical', n), ('event_limit', n*n)]
                    configs += [(f'kappa_{kappa:g}', max(1, round(np.pi*n/kappa)))
                                for kappa in [.01, .1, 1., 10., 100., 1000.]]
                    for path, bins in configs:
                        value = binned_negative_variation(out, inside, n, bins)
                        kappa = n*np.pi/bins
                        rows.append(dict(method=method, n=n, replicate=replicate, seed=seed,
                            radius=radius, path=path, bins=bins, delta_theta=np.pi/bins,
                            kappa=kappa, measured_loss=value, exact_event_loss=float(crossing.mean()),
                            continuum_loss=0., gross_prediction=np.pi*float(outward_flux(radius)),
                            poisson_prediction=np.pi*float(poisson_variation_rate(radius, kappa))))
            print(json.dumps(dict(stage='crossings', method=method, n=n,
                                  replicates=replicates, elapsed_seconds=time.perf_counter()-started)), flush=True)
    save_csv(OUT/'crossing_runs.csv', rows)
    save_csv(OUT/'snapshot_checks.csv', checks)

    # IID ensemble measurements of the derivative of the exact CIC kernel.
    # Independent replicates are the uncertainty unit. This is an instantaneous
    # expectation, equal to the expected period-integrated rate by stationarity.
    for power in powers:
        n = 2**power
        for replicate in range(ensemble_replicates):
            seed = 932000+replicate
            q, v = iid_stationary_kurth(n, seed)
            r, vr = q[:, 0], v[:, 0]
            for radius in [.5, .75]:
                configs = [('fixed_width', 1/64), ('consistent', 1/np.sqrt(n))]
                configs += [(f'Nh_{kappa:g}', kappa/n) for kappa in [.5, 2., 8., 32.]]
                for path, h in configs:
                    if h >= 2*min(radius, 1-radius):
                        continue
                    shell = abs(r-radius) < h/2
                    current = float(vr[shell].sum()/(n*h))
                    variance = cic_current_variance(radius, h, n)
                    currents.append(dict(n=n, replicate=replicate, seed=seed, radius=radius,
                        path=path, dr=h, Nh=n*h, current=current, positive_current=max(current, 0),
                        variance_prediction=variance, gaussian_positive_prediction=np.sqrt(variance/(2*np.pi)),
                        positive_rate_upper_bound=.5*np.sqrt(variance),
                        gross_rate=float(outward_flux(radius))))
        print(json.dumps(dict(stage='cic_current', n=n, replicates=ensemble_replicates,
                              elapsed_seconds=time.perf_counter()-started)), flush=True)
    save_csv(OUT/'cic_current_runs.csv', currents)
    receipt = dict(started_utc=start_utc, finished_utc=datetime.now(timezone.utc).isoformat(),
        elapsed_seconds=time.perf_counter()-started, arguments=vars(args), powers=powers,
        crossing_replicates=replicates, current_replicates=ensemble_replicates,
        crossing_rows=len(rows), snapshot_rows=len(checks), current_rows=len(currents),
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        baseline_git_commit=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        source_hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in [Path(__file__), ROOT/'src/cosmolocal/variation_sampling.py',
                                 ROOT/'src/cosmolocal/spherical_vlasov.py']},
        data_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.glob('*.csv')},
        scope='Exact characteristics of a stationary continuum source; no interacting particles or numerical force integration.')
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    main()
