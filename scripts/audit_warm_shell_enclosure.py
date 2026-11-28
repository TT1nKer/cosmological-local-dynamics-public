"""Independent saved-artifact consistency checks; not a replacement for proof."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
from cosmolocal.cold_shells import initial_depth, ShellModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/warm_shell_enclosure'


def main():
    checks = []
    def check(condition, label):
        if not condition:
            raise AssertionError(label)
        checks.append(label)
    runs = json.loads((OUT/'interval_runs.json').read_text())
    proof = next(q for q in runs if q['name']=='main_128')
    for q in runs:
        if not q['certified_source']:
            check('work_upper' not in q and 'certified_count' not in q, q['name']+' rejects certificate')
            continue
        check(q['radius_error_upper'] < float(q['transport_tube']), q['name']+' strict tube')
        check(q['cold_p_lower'] > 0, q['name']+' ordered reference')
        check(q['support_lower'] > .2 and q['support_upper'] < .9, q['name']+' support')
        check(q['work_lower']==0 and q['work_upper'] >= 0, q['name']+' net work lower bound')
        check(q['work_upper'] <= q['gross_transport_work_upper'], q['name']+' transport work')
        if 'gross_energy_work_upper' in q:
            check(q['radial_stiffness_lower']>0 and q['work_upper']<=q['gross_energy_work_upper'], q['name']+' energy work')
    high = next(q for q in runs if q['name']=='precision_192')
    check(high['certified_count']==proof['certified_count'], 'precision label count')
    check(abs(high['work_upper']-proof['work_upper'])<1e-10, 'precision work endpoint')
    controls = json.loads((OUT/'numerical_controls.json').read_text())
    for q in controls:
        check(q['source_min_radius'] > .2, q['name']+' no numerical core overlap')
        check(q['max_mass_reassignment'] > 0, q['name']+' enclosed mass actually reorders')
        check(q['max_energy_drift'] < 1e-7, q['name']+' Hamiltonian drift diagnostic')
        if q['horizon'] != .25:
            check('certified_count' not in q, q['name']+' no long-time proof inferred')
            continue
        check(q['gross_work_reference'] < proof['work_upper'], q['name']+' gross diagnostic fits')
        check(q['max_sampled_radius_difference'] < proof['radius_error_upper'], q['name']+' position diagnostic fits')
        check(q['max_sampled_velocity_difference'] < proof['velocity_error_upper'], q['name']+' velocity diagnostic fits')
        check(q['certified_crossings']==0, q['name']+' no certified numerical crossing')
        with (OUT/(q['name']+'_tracers.csv')).open() as f:
            tr = list(csv.DictReader(f))
        r = np.array([float(a['initial_radius']) for a in tr])
        vr = np.array([float(a['radial_velocity']) for a in tr])
        vt = np.array([float(a['tangent_velocity']) for a in tr])
        G = .5*(vr*vr+vt*vt)-r*r*vt*vt/(2*.9**2)-initial_depth(r,.9,ShellModel(kick='.015'))+.5*(.9**2-r*r)
        check(all((a['certified']=='True')==(g+proof['work_upper']<0) for a,g in zip(tr,G)), q['name']+' independent energy labels')
        with (OUT/(q['name']+'_timeseries.csv')).open() as f:
            ts = list(csv.DictReader(f))
        check(max(float(a['radial_kinetic']) for a in ts) < proof['radial_kinetic_upper'], q['name']+' kinetic cap diagnostic fits')
    medium = next(q for q in controls if q['name']=='warm_medium')
    dt = next(q for q in controls if q['name']=='warm_dt_control')
    check(abs(medium['gross_work_reference']-dt['gross_work_reference']) < 2e-7, 'fixed quadrature time step control')
    receipt = json.loads((OUT/'execution_receipt.json').read_text())
    for path, expected in receipt['source_sha256'].items():
        check(hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected, 'source hash '+path)
    for path, expected in receipt['output_sha256'].items():
        check(hashlib.sha256((OUT/path).read_bytes()).hexdigest()==expected, 'output hash '+path)
    analysis = json.loads((OUT/'analysis_receipt.json').read_text())
    check(hashlib.sha256((ROOT/'scripts/analyze_warm_shell_enclosure.py').read_bytes()).hexdigest()
          ==analysis['source_sha256'], 'analysis script hash')
    for path, expected in analysis['input_sha256'].items():
        check(hashlib.sha256((OUT/path).read_bytes()).hexdigest()==expected, 'analysis input '+path)
    for path, expected in analysis['output_sha256'].items():
        check(hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected, 'analysis output '+path)
    summary = json.loads((OUT/'analysis.json').read_text())
    baseline = summary['elementary_acceleration_baseline']
    check(baseline['certified_count']==371, 'elementary acceleration comparison')
    check(baseline['certified_count'] < proof['certified_count'], 'main certificate exceeds elementary comparison')
    result = dict(passed=len(checks), checks=checks,
                  scope='Consistency and numerical cross-checks; mathematical claims require the documented proof.')
    (OUT/'audit.json').write_text(json.dumps(result, indent=2)+'\n')
    print('passed',len(checks),'artifact checks')


if __name__ == '__main__':
    main()
