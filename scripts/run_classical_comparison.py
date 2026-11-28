"""Matched-information comparison, with rigorous radial-cell quadrature."""
from pathlib import Path
import csv
import hashlib
import json
import platform
import time
import numpy as np
from cosmolocal.classical_comparison import certify_classical
from cosmolocal.cold_shells import certify_tracers
from run_warm_shell_enclosure import tracer_grid

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/classical_comparison'
INPUT = ROOT/'results/warm_volterra/interval_runs.json'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    sources = json.loads(INPUT.read_text())
    grid = tracer_grid()
    summaries, owned = [], []
    specs = [(name, n, 128) for name in ('same_horizon_.25', 'horizon_.5', 'horizon_.75', 'main_1')
             for n in (128, 512, 2048)]
    specs += [('main_1', 512, 192), ('fine_1', 2048, 128)]
    for name, n, precision in specs:
        source = next(q for q in sources if q['name'] == name)
        label = f'{name}_r{n}_p{precision}'
        then = time.perf_counter()
        old = certify_tracers(*grid, source)['certified']
        old_elapsed = time.perf_counter()-then
        then = time.perf_counter()
        result = certify_classical(*grid, source, radial_cells=n, precision=precision)
        elapsed = time.perf_counter()-then
        mask = result['certified']
        for row, previous in zip(result['states'], old):
            row['prior_certified'] = bool(previous)
        csvname = label+'_states.csv'
        with (OUT/csvname).open('w') as f:
            writer = csv.DictWriter(f, fieldnames=list(result['states'][0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(result['states'])
        owned.append(csvname)
        summary = dict(name=label, source_name=name, horizon=source['horizon'],
            radial_cells=n, precision_bits=precision, work_upper=source['work_upper'],
            prior_count=int(old.sum()), classical_count=int(mask.sum()),
            added_count=int(np.sum(mask & ~old)), lost_count=int(np.sum(old & ~mask)),
            boundary_barriers=sum(q['method'] == 'boundary_barrier' for q in result['states']),
            interior_barriers=sum(q['method'] == 'interior_barrier' for q in result['states']),
            flight_time_certificates=sum(q['method'] == 'flight_time' for q in result['states']),
            unresolved_count=int(np.sum(~mask)),
            min_certified_time_margin=min(q['time_margin_lower'] for q in result['states'] if q['method'] == 'flight_time'),
            old_classifier_seconds=old_elapsed, classical_classifier_seconds=elapsed,
            source_generation_cost='Shared existing source/work enclosure; excluded from both classifier timings.',
            states_file=csvname)
        summaries.append(summary)
        print(label, 'prior', summary['prior_count'], 'classical', summary['classical_count'],
              'barriers', summary['boundary_barriers']+summary['interior_barriers'],
              'flight', summary['flight_time_certificates'], 'seconds', round(elapsed, 2), flush=True)
    (OUT/'runs.json').write_text(json.dumps(summaries, indent=2)+'\n')
    # Exclude wall-clock values from deterministic scientific-output hashes.
    scientific = [{k: v for k, v in q.items() if not k.endswith('_seconds')} for q in summaries]
    (OUT/'scientific_summary.json').write_text(json.dumps(scientific, indent=2)+'\n')
    owned += ['scientific_summary.json']
    paths = ['src/cosmolocal/classical_comparison.py', 'src/cosmolocal/cold_shells.py',
             'scripts/run_classical_comparison.py', 'scripts/run_warm_shell_enclosure.py']
    import flint
    receipt = dict(python=platform.python_version(), numpy=np.__version__, flint=flint.__version__,
        elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        input_sha256={str(INPUT.relative_to(ROOT)): hashlib.sha256(INPUT.read_bytes()).hexdigest()},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned},
        scope='Same 2907 initial states, model, horizon and source work bound. No particle trajectories used as proof inputs.')
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('elapsed', round(receipt['elapsed_seconds'], 2), flush=True)


if __name__ == '__main__':
    main()
