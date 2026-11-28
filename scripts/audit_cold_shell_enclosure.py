"""Artifact consistency checks; these are not additional physical experiments."""
from pathlib import Path
import hashlib
import json
import numpy as np
from cosmolocal.cold_shells import certify_tracers

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/cold_shell_enclosure'


def main():
    checks = 0
    receipt = json.loads((OUT/'execution_receipt.json').read_text())
    for name, expected in receipt['source_sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == expected
        checks += 1
    for name, expected in receipt['output_sha256'].items():
        assert hashlib.sha256((OUT/name).read_bytes()).hexdigest() == expected
        checks += 1
    for name, expected in json.loads((OUT/'analysis_receipt.json').read_text()).items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == expected
        checks += 1
    runs = json.loads((OUT/'interval_runs.json').read_text())
    refs = json.loads((OUT/'numerical_references.json').read_text())
    for run in runs:
        if not run['certified_source']:
            assert 'work_upper' not in run
            checks += 1; continue
        assert run['p_lower'] > 0 and 0 <= run['work_lower'] <= run['work_upper']
        checks += 1
        cells = np.genfromtxt(OUT/f"{run['run_id']}_cells.csv", delimiter=',', names=True)
        assert len(cells) == run['s_cells']
        assert cells['p_lower'].min() == run['p_lower']
        assert np.all(cells['stiffness_lower'] > 0)
        checks += 3
        for ref in refs:
            if float(ref['kick']) != float(run['model']['kick']) or ref['horizon'] != float(run['horizon']):
                continue
            assert run['work_lower'] < ref['work_reference'] < run['work_upper']
            assert ref['min_p_sampled'] > run['p_lower']
            if run['approximation_order'] == 2:
                assert ref['second_order_max_radius_error'] < run['radius_error_upper']
                assert ref['second_order_max_velocity_error'] < run['velocity_error_upper']
            checks += 4
    main_run = next(r for r in runs if r['run_id'] == 'kick.015_T4_s256_t512_o2_p128')
    for path in sorted(OUT.glob('tracers_*.csv')):
        rows = np.genfromtxt(path, delimiter=',', names=True, dtype=None, encoding=None)
        result = certify_tracers(rows['initial_radius'], rows['initial_radial_velocity'],
                                  rows['initial_tangent_velocity'], main_run)
        assert np.array_equal(result['certified'], rows['certified'])
        assert np.array_equal(result['margin_lower'], rows['margin_lower'])
        assert np.all(rows['max_radius_sampled'][result['certified']] < .9)
        checks += 3
    result = dict(status='passed', artifact_consistency_checks=checks,
                  scope='Hashes, independent reference containment and label consistency; not a formal proof or new simulations.')
    (OUT/'artifact_audit.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
