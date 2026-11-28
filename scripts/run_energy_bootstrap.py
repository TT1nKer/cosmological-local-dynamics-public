"""Validated physical-source first-exit closure and matched tracer decisions."""
from pathlib import Path
import csv
import hashlib
import json
import platform
import time
import numpy as np
from cosmolocal.cold_shells import ShellModel, certify_tracers
from cosmolocal.energy_bootstrap import validate_energy_source
from cosmolocal.classical_comparison import certify_classical
from run_warm_shell_enclosure import tracer_grid

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/energy_bootstrap'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    specs = [
        ('coarse_2.4', '2.4', 128, 128, 128, {}),
        ('main_2.4', '2.4', 1024, 1024, 128, {}),
        ('precision_2.4', '2.4', 1024, 1024, 192, {}),
        ('fine_2.4', '2.4', 4096, 2048, 128, {}),
        ('extended_2.6', '2.6', 4096, 2048, 128, {}),
        ('fine_2.6', '2.6', 8192, 4096, 128, {}),
        ('rejected_2.7', '2.7', 4096, 2048, 128, {}),
        ('rejected_wide_annulus', '2.4', 1024, 1024, 128, {'outer_boundary': '.9'}),
        ('rejected_double_kick', '2.4', 1024, 1024, 128, {'model': ShellModel(kick='.03')}),
        ('matched_1', '1', 1024, 1024, 128, {}),
        ('matched_.25', '.25', 1024, 1024, 128, {})]
    sources, owned, timings = [], [], []
    for name, T, ns, nq, precision, kwargs in specs:
        then = time.perf_counter()
        q = validate_energy_source(horizon=T, s_cells=ns, q_cells=nq, precision=precision, **kwargs)
        q['name'] = name
        sources.append(q)
        timings.append(dict(name=name, seconds=time.perf_counter()-then))
        filename = name+'_source.json'
        (OUT/filename).write_text(json.dumps(q, indent=2)+'\n'); owned.append(filename)
        print(name, q['certified_source'], q['reason'], 'margin', q.get('outward_margin_lower'), flush=True)
    compact = [{k: v for k, v in q.items() if k not in ('label_cell_bounds', 'norm_cell_bounds')} for q in sources]
    (OUT/'sources.json').write_text(json.dumps(compact, indent=2)+'\n'); owned.append('sources.json')
    grid = tracer_grid()
    classifications = []
    for name, radial_cells in [('main_2.4', 512), ('main_2.4', 2048), ('extended_2.6', 2048), ('matched_1', 2048)]:
        source = next(q for q in sources if q['name'] == name)
        then = time.perf_counter()
        result = certify_classical(*grid, source, radial_cells=radial_cells)
        elapsed = time.perf_counter()-then
        fixed = certify_tracers(*grid, source)['certified']
        for row, old in zip(result['states'], fixed):
            row['fixed_boundary_certified'] = bool(old)
        filename = f'{name}_r{radial_cells}_states.csv'
        with (OUT/filename).open('w') as f:
            writer = csv.DictWriter(f, fieldnames=list(result['states'][0]), lineterminator='\n')
            writer.writeheader(); writer.writerows(result['states'])
        owned.append(filename)
        summary = dict(source_name=name, radial_cells=radial_cells,
            classical_count=int(result['certified'].sum()), fixed_boundary_count=int(fixed.sum()),
            lost_fixed_boundary_count=int(np.sum(fixed & ~result['certified'])),
            source_generation_seconds=next(q['seconds'] for q in timings if q['name'] == name),
            classifier_seconds=elapsed, states_file=filename)
        classifications.append(summary)
        print('tracers', name, radial_cells, summary['classical_count'], 'fixed', summary['fixed_boundary_count'], flush=True)
    (OUT/'classifications.json').write_text(json.dumps(classifications, indent=2)+'\n')
    scientific = [{k: v for k, v in q.items() if not k.endswith('_seconds')} for q in classifications]
    (OUT/'classification_science.json').write_text(json.dumps(scientific, indent=2)+'\n')
    owned.append('classification_science.json')
    (OUT/'source_timings.json').write_text(json.dumps(timings, indent=2)+'\n')
    paths = ['src/cosmolocal/energy_bootstrap.py', 'src/cosmolocal/cold_shells.py',
        'src/cosmolocal/classical_comparison.py', 'scripts/run_energy_bootstrap.py',
        'scripts/run_warm_shell_enclosure.py']
    import flint
    receipt = dict(python=platform.python_version(), numpy=np.__version__, flint=flint.__version__,
        elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned},
        scope='Whole-label/norm Arb enclosures. No trajectory input; optimization exploration excluded.')
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('elapsed', receipt['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
