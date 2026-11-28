"""Repeat the two headline classifications and compare every output byte."""
from pathlib import Path
import csv
import hashlib
import io
import json
import time
from cosmolocal.classical_comparison import certify_classical
from cosmolocal.cold_shells import certify_tracers
from run_warm_shell_enclosure import tracer_grid

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/classical_comparison'


def main():
    start = time.perf_counter()
    sources = json.loads((ROOT/'results/warm_volterra/interval_runs.json').read_text())
    grid = tracer_grid()
    outputs = {}
    for name in ('same_horizon_.25', 'main_1'):
        source = next(q for q in sources if q['name'] == name)
        result = certify_classical(*grid, source, radial_cells=2048)
        old = certify_tracers(*grid, source)['certified']
        for row, previous in zip(result['states'], old):
            row['prior_certified'] = bool(previous)
        text = io.StringIO()
        writer = csv.DictWriter(text, fieldnames=list(result['states'][0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(result['states'])
        data = text.getvalue().encode()
        filename = name+'_r2048_p128_states.csv'
        if data != (OUT/filename).read_bytes():
            raise AssertionError('reproduction changed '+filename)
        outputs[filename] = hashlib.sha256(data).hexdigest()
        print('identical', filename, outputs[filename], flush=True)
    receipt = dict(output_sha256=outputs, elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in
            ('scripts/reproduce_classical_headlines.py', 'src/cosmolocal/classical_comparison.py')},
        scope='Both headline CSVs reproduced byte for byte; other runs have refinement and precision checks.')
    (OUT/'reproduction_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')


if __name__ == '__main__':
    main()
