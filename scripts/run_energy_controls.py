"""Reordered particle controls, independent of the interval source proof."""
from pathlib import Path
import csv
import hashlib
import json
import time
import numpy as np
from cosmolocal.cold_shells import ShellModel
from run_warm_shell_enclosure import numerical_control, write_csv

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/energy_bootstrap'


def main():
    source = json.loads((OUT/'extended_2.6_source.json').read_text())
    start = time.perf_counter()
    summaries, owned = [], []
    # Source and tracer formulas differ from the affine-sheet diagnostics.
    for name, ns, nv, dt in [('coarse', 128, 3, .001), ('medium', 256, 5, .0005),
                              ('dt_control', 256, 5, .00025), ('fine', 512, 7, .00025)]:
        then = time.perf_counter()
        q, rows, tracers = numerical_control(ShellModel(kick='.015'), 2.6, .005, .0005, ns, nv, dt, source)
        q.update(name=name, seconds=time.perf_counter()-then)
        summaries.append(q)
        for suffix, data in [('timeseries', rows), ('tracers', tracers)]:
            filename = f'particle_{name}_{suffix}.csv'
            write_csv(OUT/filename, data); owned.append(filename)
        print(name, q['gross_work_reference'], q['certified_crossings'], q['source_min_radius'], q['source_max_radius'], flush=True)
    with (OUT/'extended_2.6_r2048_states.csv').open() as f:
        mask = np.array([q['certified'] == 'True' for q in csv.DictReader(f)])
    for q in summaries:
        name = q['name']
        with (OUT/f'particle_{name}_tracers.csv').open() as f:
            maximum = np.array([float(r['max_radius']) for r in csv.DictReader(f)])
        q['classical_certified_count'] = int(mask.sum())
        q['classical_certified_crossings'] = int(np.sum(mask & (maximum >= .9)))
        q['classical_max_certified_radius'] = float(maximum[mask].max())
    (OUT/'particle_runs.json').write_text(json.dumps(summaries, indent=2)+'\n')
    scientific = [{k: v for k, v in q.items() if k != 'seconds'} for q in summaries]
    (OUT/'particle_science.json').write_text(json.dumps(scientific, indent=2)+'\n'); owned.append('particle_science.json')
    paths = ['scripts/run_energy_controls.py', 'scripts/run_warm_shell_enclosure.py',
             'src/cosmolocal/warm_shells.py', 'src/cosmolocal/cold_shells.py']
    inputs = ['extended_2.6_source.json', 'extended_2.6_r2048_states.csv']
    receipt = dict(elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        input_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in inputs},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned})
    (OUT/'particle_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('elapsed', receipt['elapsed_seconds'])


if __name__ == '__main__':
    main()
