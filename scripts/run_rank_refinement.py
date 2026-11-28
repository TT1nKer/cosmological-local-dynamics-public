"""Additional high-resolution reference control; preserve the original receipt."""
from pathlib import Path
import csv
import hashlib
import json
import time
import numpy as np
from run_edge_reference import reference_case

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/phase_response'


def main():
    start = time.perf_counter()
    summary, rows, arrays = reference_case('fine')
    with (OUT/'reference_fine_timeseries.csv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
    np.savez_compressed(OUT/'reference_fine_final.npz', **arrays)
    (OUT/'rank_refinement.json').write_text(json.dumps(summary, indent=2)+'\n')
    receipt = dict(elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in
            ['scripts/run_rank_refinement.py', 'scripts/run_edge_reference.py',
             'src/cosmolocal/affine_source.py', 'src/cosmolocal/cold_shells.py']},
        input_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in
            ['numerical_runs.json', 'fine_final.npz']},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in
            ['reference_fine_timeseries.csv', 'reference_fine_final.npz', 'rank_refinement.json']})
    (OUT/'rank_refinement_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(summary, indent=2))
    print('elapsed', receipt['elapsed_seconds'])


if __name__ == '__main__':
    main()
