"""Arithmetic proof receipts for periodic-source escape and its small limit."""
from pathlib import Path
import hashlib
import json
import time
from cosmolocal.periodic_escape import certify_scattering, small_amplitude_coefficient

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/periodic_escape'


def main():
    start = time.perf_counter()
    OUT.mkdir(exist_ok=True)
    box = dict(r_interval=('.599', '.601'), v_interval=('-.101', '-.099'),
               j_interval=('.099', '.101'))
    cases = [('point_128', dict(point_quadrature=True)),
             ('point_192', dict(point_quadrature=True, precision=192)),
             ('point_riemann', dict()),
             ('box_4096', box), ('box_8192', box | dict(cells=8192)),
             ('box_192', box | dict(precision=192)),
             ('coarse_box', box | dict(cells=16)),
             ('wide_box', dict(r_interval=('.595', '.605'),
                 v_interval=('-.105', '-.095'), j_interval=('.095', '.105')))]
    outputs = []
    for name, arguments in cases:
        result = certify_scattering(**arguments)
        path = OUT/f'{name}.json'
        path.write_text(json.dumps(result, indent=2)+'\n')
        outputs.append(path)
        print(name, result['certified'], result['values']['escape_gap'], flush=True)
    for prec in (128, 192):
        path = OUT/f'small_amplitude_{prec}.json'
        result = small_amplitude_coefficient(prec)
        path.write_text(json.dumps(result, indent=2)+'\n')
        outputs.append(path)
        print('small amplitude', prec, result['values']['coefficient'], flush=True)
    inputs = ['src/cosmolocal/periodic_escape.py', 'scripts/run_periodic_escape.py']
    receipt = dict(elapsed_seconds=time.perf_counter()-start,
        input_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in inputs},
        output_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in outputs})
    (OUT/'proof_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')


if __name__ == '__main__':
    main()
