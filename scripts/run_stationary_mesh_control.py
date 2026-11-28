"""Feed exact stationary characteristics to the existing confinement diagnostic.

This isolates observation/deposition error from force and trajectory error.
The continuum has zero enclosed-mass variation and zero coherent residual.
"""
from pathlib import Path
import csv
import hashlib
import json
import sys
import time
from datetime import datetime, timezone

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from cosmolocal.spherical_vlasov import kurth_radial_sample, RadialMassMesh
from cosmolocal.coherent_profiles import KineticBudgetDiagnostic


def main():
    out = ROOT/'results/variation_sampling/stationary_mesh'
    out.mkdir(exist_ok=True)
    R, C, T = .4, .3744, 4.
    omega = np.sqrt(C)/R**2
    configs = [('base', 15, .002, .001, 7103),
               ('half_time', 15, .002, .0005, 7103),
               ('half_space', 15, .001, .001, 7103),
               ('double_particles', 16, .002, .001, 7103),
               ('fine', 16, .001, .0005, 7103),
               ('fine_seed', 16, .001, .0005, 7104)]
    summaries = []
    started = time.perf_counter()
    started_utc = datetime.now(timezone.utc).isoformat()
    for name, power, dr, dt, seed in configs:
        case_start = time.perf_counter()
        q0, v0, weights = kurth_radial_sample(power, seed=seed, R0=R, U0=0., C=C)
        diagnostic = KineticBudgetDiagnostic(q0, v0, weights, lambda t:(R, 0., C),
                                             radial_step=min(.001, dr/2))
        steps = round(T/dt)
        max_density_error = 0.
        for k in range(steps+1):
            t = k*dt
            cosine, sine = np.cos(omega*t), np.sin(omega*t)
            q = q0*cosine+v0/omega*sine
            v = -omega*q0*sine+v0*cosine
            mesh = RadialMassMesh.deposit(np.linalg.norm(q, axis=1), weights, dr)
            diagnostic(t, q, v, mesh)
            if k % round(.1/dt) == 0 or k == steps:
                diagnostic.evaluate()
                target = np.minimum((diagnostic.rgrid/R)**3, 1.)
                max_density_error = max(max_density_error,
                    float(np.max(abs(mesh.enclosed(diagnostic.rgrid)-target))))
        with (out/f'{name}.csv').open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(diagnostic.snapshots[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(diagnostic.snapshots)
        summary = dict(name=name, n=len(q0), dr=dr, dt=dt, seed=seed,
            horizon=T, radius=R, C=C, omega=omega, alpha=1.,
            actual_continuum_erosion=0., actual_continuum_coherent_residual=0.,
            actual_continuum_support_bound=R,
            initial=diagnostic.snapshots[0], final=diagnostic.snapshots[-1],
            max_sampled_mesh_cdf_error=max_density_error,
            elapsed_seconds=time.perf_counter()-case_start)
        summaries.append(summary)
        (out/'summary.json').write_text(json.dumps(summaries, indent=2)+'\n')
        print(json.dumps(summary), flush=True)
    receipt = dict(started_utc=started_utc, finished_utc=datetime.now(timezone.utc).isoformat(),
        elapsed_seconds=time.perf_counter()-started, cases=len(configs),
        source_hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
            [Path(__file__), ROOT/'src/cosmolocal/spherical_vlasov.py', ROOT/'src/cosmolocal/coherent_profiles.py']},
        data_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.glob('*.csv')},
        scope='Exact stationary continuum characteristics; mesh/source diagnostics only. Finite-particle self-consistency is not assumed.')
    (out/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    main()
