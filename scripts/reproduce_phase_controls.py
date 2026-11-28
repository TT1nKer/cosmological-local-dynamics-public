"""Repeat one physical and one rank-reference run without replacing artifacts."""
from pathlib import Path
import csv
import hashlib
import io
import json
import time
import numpy as np
from run_phase_response import run_case
from run_edge_reference import reference_case

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/phase_response'


def main():
    start = time.perf_counter()
    physical = run_case(256, 5, .0005)
    reference = reference_case('medium')
    results = []
    for name, (summary, rows, arrays) in [('medium', physical), ('reference_medium', reference)]:
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
        data = buf.getvalue().encode()
        expected = (OUT/(name+'_timeseries.csv')).read_bytes()
        saved = np.load(OUT/(name+'_final.npz'))
        same = all(np.array_equal(value, saved[key]) for key, value in arrays.items())
        assert data == expected and same, name
        results.append(dict(name=name, csv_byte_identical=True, arrays_bit_identical=True,
            csv_sha256=hashlib.sha256(data).hexdigest(), compared_arrays=list(arrays)))
    output = dict(checks=results, elapsed_seconds=time.perf_counter()-start,
                  note='NPZ arrays compared directly; ZIP timestamps are irrelevant.')
    (OUT/'reproduction_receipt.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
