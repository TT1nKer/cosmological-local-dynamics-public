"""Check conservation, independent controls, and pre-stated asymptotic tests."""
from pathlib import Path
import hashlib
import json

import numpy as np
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/escape_population'


def main():
    result = json.loads((OUT/'experiment.json').read_text())
    receipt = json.loads((OUT/'receipt.json').read_text())
    checks = []
    def check(name, value):
        checks.append(dict(name=name, passed=bool(value)))
    for group in ('input_sha256', 'output_sha256'):
        for path, sha in receipt[group].items():
            check('hash '+path, hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==sha)
    blocks = result['blocks']
    A = result['coefficient']
    mp.mp.dps = 55
    period_controls = []
    for b in blocks:
        eps = b['epsilon']
        upper = mp.mpf('0.4')+mp.mpf(str(eps))
        source_c = mp.mpf(234)/625
        source_e = source_c/(2*upper**2)-1/upper-upper**2/2
        # Divide the known turning-point root out of the source quartic.
        # This is independent of the ODE period/event determination.
        d,a,c = sorted(mp.polyroots([1,upper,upper**2+2*source_e,
                                    upper**3+2*source_e*upper+2]))
        def time_density(phi):
            radius = a+(upper-a)*mp.sin(phi)**2
            return 2*radius/mp.sqrt((c-radius)*(radius-d))
        period = mp.quad(time_density, [0,mp.pi/2,mp.pi])
        period_controls.append(dict(epsilon=eps, quadrature_period=str(period),
            difference=float(period-b['period'])))
        check(f'{eps} independent source period', abs(period-b['period']) < 2e-10)
        check(f'{eps} source energy', b['source_energy_error'] < 2e-11)
        check(f'{eps} source closure', b['source_closure_error'] < 2e-10)
        check(f'{eps} energy-work', b['max_work_error'] < 5e-9)
        check(f'{eps} no recapture', b['minimum_escape_no_recapture_margin'] > 1)
        check(f'{eps} grid monotonicity', b['max_adjacent_q_gap_difference'] < 0)
        for row in b['runs']:
            check(f'{eps} ordered crossings {row["phase"]} {row["deficit"]}',
                  0 < row['entry_time'] < row['time'] < 1.6 and row['radial_velocity'] > 0)
        for p in b['population']:
            check(f'{eps} phase quadrature beta={p["beta"]}',
                  abs(p['phase64_fraction']/p['fraction']-1) < .002)
        for f in b['phase_fractions']:
            check(f'{eps} fraction range q={f["q"]}', 0<f['fraction']<.5)
    for control in result['controls']:
        name=f'{control["epsilon"]} {control["method"]} {control["result"]["phase"]}'
        check(name+' energy', abs(control['gain_difference']) < 5e-9)
        check(name+' work', abs(control['result']['work_error']) < 5e-9)
        check(name+' angular momentum', abs(control['result']['angular_error']) < 1e-10)
    residuals = np.array([b['max_phase_map_residual'] for b in blocks])
    check('uniform-grid phase residual decreases by approximately two',
          np.all(residuals[1:]/residuals[:-1] < .6))
    means = np.array([abs(b['mean_gain']/b['epsilon']) for b in blocks])
    check('mean first-order gain tends to zero', np.all(means[1:]/means[:-1] < .6))
    slopes = []
    for index,beta in enumerate((0,1,2)):
        fractions = np.array([b['population'][index]['fraction'] for b in blocks])
        eps = np.array([b['epsilon'] for b in blocks])
        local = np.log(fractions[:-1]/fractions[1:])/np.log(eps[:-1]/eps[1:])
        slopes.append(dict(beta=beta, measured_slopes=local.tolist(), prediction=beta+1))
        check(f'beta={beta} final exponent', abs(local[-1]-(beta+1)) < .02)
        check(f'beta={beta} final coefficient', abs(blocks[-1]['population'][index]['ratio']-1)<.01)
    for i,q in enumerate((.25,.5,.75)):
        errors = [abs(b['phase_fractions'][i]['fraction']-b['phase_fractions'][i]['predicted']) for b in blocks]
        check(f'q={q} phase fraction convergence', np.all(np.diff(errors)<0))
        check(f'q={q} final phase fraction error', errors[-1]<.001)
    check('final cosine coefficient', abs(blocks[-1]['cosine_coefficient']/A-1)<.005)
    audit = dict(passed=all(c['passed'] for c in checks),
        checks=checks, number_of_checks=len(checks),
        numerical_passages=sum(len(b['runs']) for b in blocks),
        independent_controls=len(result['controls']), measured_exponents=slopes,
        independent_periods=period_controls,
        max_work_error=max(b['max_work_error'] for b in blocks),
        max_control_difference=max(abs(c['gain_difference']) for c in result['controls']),
        scope='Numerical/model checks, not a proof of novel physics or an interval certificate.')
    (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps({k:v for k,v in audit.items() if k!='checks'},indent=2))
    if not audit['passed']:
        for c in checks:
            if not c['passed']: print('FAILED',c['name'])
        raise SystemExit(1)


if __name__ == '__main__':
    main()
