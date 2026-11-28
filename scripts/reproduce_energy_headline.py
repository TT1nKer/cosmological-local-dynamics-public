"""Repeat two whole-source enclosures and the T=2.6 tracer headline."""
from pathlib import Path
import csv
import hashlib
import io
import json
import time
from cosmolocal.energy_bootstrap import validate_energy_source
from cosmolocal.classical_comparison import certify_classical
from run_warm_shell_enclosure import tracer_grid

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/energy_bootstrap'


def main():
    start = time.perf_counter(); checks = []
    for name, T, ns, nq in [('main_2.4', '2.4', 1024, 1024), ('extended_2.6', '2.6', 4096, 2048)]:
        q = validate_energy_source(horizon=T, s_cells=ns, q_cells=nq); q['name'] = name
        raw = (json.dumps(q, indent=2)+'\n').encode()
        fn = name+'_source.json'
        assert raw == (OUT/fn).read_bytes()
        checks.append(dict(file=fn, byte_identical=True, sha256=hashlib.sha256(raw).hexdigest()))
    result = certify_classical(*tracer_grid(), q, radial_cells=2048)
    fn = 'extended_2.6_r2048_states.csv'
    with (OUT/fn).open() as f:
        saved = list(csv.DictReader(f))
    for row, old in zip(result['states'], saved):
        row['fixed_boundary_certified'] = old['fixed_boundary_certified'] == 'True'
    buf = io.StringIO(); writer = csv.DictWriter(buf, fieldnames=list(result['states'][0]), lineterminator='\n')
    writer.writeheader(); writer.writerows(result['states'])
    raw = buf.getvalue().encode()
    assert raw == (OUT/fn).read_bytes()
    checks.append(dict(file=fn, byte_identical=True, sha256=hashlib.sha256(raw).hexdigest()))
    receipt = dict(checks=checks, elapsed_seconds=time.perf_counter()-start,
        scope='Full source JSONs and classical decisions recomputed; existing fixed-boundary flags retained.')
    (OUT/'reproduction_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
