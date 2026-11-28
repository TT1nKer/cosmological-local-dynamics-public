"""Pre-specified full-phase test of a near-barrier escape population law."""
from pathlib import Path
import hashlib
import json
import time

import numpy as np
from scipy.optimize import brentq

from cosmolocal.escape_population import (PeriodicSource, first_pass,
    asymptotic_phase_fraction, positive_cosine_moment)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/escape_population'
COEFFICIENT_FILE = 'results/periodic_escape/small_amplitude_128.json'


def main():
    start = time.perf_counter()
    OUT.mkdir(exist_ok=True)
    vals = json.loads((ROOT/COEFFICIENT_FILE).read_text())['values']
    mid = lambda name: (vals[name]['lower']+vals[name]['upper'])/2
    A, tp = mid('coefficient'), mid('pericentre_time')
    amplitudes = [.01, .005, .0025, .00125, .000625]
    phases = np.linspace(-np.pi, np.pi, 128, endpoint=False)
    qs = [0., .25, .5, .75, 1., 1.25, 1.5]
    blocks, controls = [], []
    for eps in amplitudes:
        source = PeriodicSource(eps, tp)
        cache = {}
        def run(phi, q):
            key = (float(phi), float(q))
            if key not in cache:
                cache[key] = first_pass(source, phi, eps*A*q)
            return cache[key]
        qcrit = []
        monotonic_max = -np.inf
        full_deficit_qs = sorted(set(qs + list(np.linspace(1.5, .2/(eps*A), 9))))
        for phi in phases:
            gaps = np.array([run(phi, q)['gap'] for q in qs])
            full_gaps = np.array([run(phi, q)['gap'] for q in full_deficit_qs])
            monotonic_max = max(monotonic_max, np.max(np.diff(full_gaps)))
            if np.max(full_gaps[len(qs)-1:]) >= 0:
                raise RuntimeError('Escape found outside proposed boundary layer')
            if gaps[-1] >= 0:
                raise RuntimeError('Pre-specified q=1.5 upper bracket failed')
            if gaps[0] <= 0:
                qc = 0.
            else:
                k = next(k for k in range(1, len(qs)) if gaps[k] <= 0)
                qc = brentq(lambda q: run(phi, q)['gap'], qs[k-1], qs[k], xtol=2e-8)
            qcrit.append(float(qc))
        phase_fractions = []
        for q in [.25, .5, .75]:
            grid = np.r_[phases, np.pi]
            roots = []
            for x, y in zip(grid[:-1], grid[1:]):
                if run(x, q)['gap']*run(y, q)['gap'] < 0:
                    roots.append(brentq(lambda p: run(p, q)['gap'], x, y, xtol=2e-8))
            if len(roots) != 2 or run(0., q)['gap'] <= 0:
                raise RuntimeError('Expected single heating window was not found')
            phase_fractions.append(dict(q=q, fraction=(roots[1]-roots[0])/(2*np.pi),
                predicted=float(asymptotic_phase_fraction(q)), roots=roots))
        gains = np.array([run(phi, .5)['gain'] for phi in phases])
        residual = gains/eps-A*np.cos(phases)
        population = []
        # A normalized incoming energy density proportional to deficit**beta
        # on [0,D]. D is fixed, not shrunk with epsilon. These first-pass
        # estimates use the numerically monotone q threshold, not a mass-
        # carrying source population or an all-future retained fraction.
        D = .2
        qc = np.array(qcrit)
        for beta in [0., 1., 2.]:
            power = beta+1
            observed = float(np.mean((eps*A*qc/D)**power))
            predicted = float((eps*A/D)**power*positive_cosine_moment(power))
            coarse = float(np.mean((eps*A*qc[::2]/D)**power))
            population.append(dict(beta=beta, D=D, fraction=observed,
                prediction=predicted, ratio=observed/predicted,
                phase64_fraction=coarse))
        escaped = [v for v in cache.values() if v['gap'] > 1e-8]
        block = dict(epsilon=eps, period=float(source.period),
            source_energy_error=source.energy_error, source_closure_error=source.closure_error,
            max_phase_map_residual=float(np.max(np.abs(residual))),
            mean_gain=float(np.mean(gains)),
            cosine_coefficient=float(2*np.mean(gains/eps*np.cos(phases))),
            sine_coefficient=float(2*np.mean(gains/eps*np.sin(phases))),
            max_work_error=max(abs(v['work_error']) for v in cache.values()),
            minimum_escape_no_recapture_margin=min(v['no_recapture_margin'] for v in escaped),
            max_adjacent_q_gap_difference=float(monotonic_max),
            full_deficit_q_grid=full_deficit_qs,
            qcrit=qcrit, phase_fractions=phase_fractions, population=population,
            runs=list(cache.values()))
        blocks.append(block)
        print(json.dumps({k:block[k] for k in ['epsilon','max_phase_map_residual',
            'mean_gain','max_work_error','phase_fractions','population']}), flush=True)
        # Independent implicit integrator and Cartesian equations, covering
        # heating, cooling and a phase-window edge on two amplitudes.
        if eps in (.01, .000625):
            for phi in [0., np.pi, float(np.pi/3), -.7]:
                baseline = run(phi, .5)
                for name, kw in [('tight',dict(rtol=2e-13,step=.004)),
                    ('radau',dict(rtol=2e-12,step=.006,method='Radau')),
                    ('cartesian',dict(rtol=2e-12,step=.006,cartesian=True))]:
                    result = first_pass(source, phi, eps*A/2, **kw)
                    controls.append(dict(epsilon=eps, method=name, baseline=baseline,
                        result=result, gain_difference=result['gain']-baseline['gain']))
    result = dict(coefficient=A, pericentre_time=tp, phases=phases.tolist(),
        q_grid=qs, blocks=blocks, controls=controls,
        scope='Floating first-pass tests. Population estimates assume uniform incoming phase and a prescribed energy density. No backreaction, observational fit, or retained-fate claim.')
    path = OUT/'experiment.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    inputs = [COEFFICIENT_FILE, 'src/cosmolocal/escape_population.py',
              'scripts/run_escape_population.py']
    receipt = dict(elapsed_seconds=time.perf_counter()-start,
        input_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in inputs},
        output_sha256={str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()})
    (OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('completed', receipt['elapsed_seconds'], 'seconds', flush=True)


if __name__ == '__main__':
    main()
