"""Independent saved-data audit of the classical comparison.

Arb supplies certificates in the production calculation. Independent mpmath
and SciPy checks below challenge identities/results; they are not substitutes
for outward rounding and are not external peer review.
"""
from pathlib import Path
import csv
import hashlib
import json
import math
import mpmath as mp
import numpy as np
from scipy.integrate import quad
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/classical_comparison'


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    count = 0
    def check(value, label):
        nonlocal count
        if not value:
            raise AssertionError(label)
        count += 1
    mp.mp.dps = 80
    exact = lambda x: mp.mpf(float(x))
    receipt = json.loads((OUT/'execution_receipt.json').read_text())
    for group, base in [('source_sha256', ROOT), ('input_sha256', ROOT), ('output_sha256', OUT)]:
        for p, digest in receipt[group].items():
            check(hashlib.sha256((base/p).read_bytes()).hexdigest() == digest, group+' '+p)
    r, b, j, H, W, mass, alpha, D = sp.symbols('r b j H W M alpha D')
    Ub = j/(2*b*b)-mass/b-alpha*b*b/2
    energy = H-D-mass/b-alpha*r*r/2+W
    old_gap = H-j/(2*b*b)-D+alpha*(b*b-r*r)/2+W
    check(sp.simplify(energy-Ub-old_gap) == 0, 'old test is the boundary energy barrier')
    runs = json.loads((OUT/'runs.json').read_text())
    states, timings = {}, []
    a, c, core = map(mp.mpf, ('.35', '.45', '.2'))
    mc, ms, b = mp.mpf('.5'), mp.mpf('.5'), mp.mpf('.9')
    def potential(x):
        # Independently separate the fixed core and the uniform-in-radius shell.
        pc = -mc/x if x >= core else -mc*(3*core**2-x*x)/(2*core**3)
        if x <= a:
            ps = -ms/(c-a)*mp.log(c/a)
        elif x >= c:
            ps = -ms/x
        else:
            ps = -ms/(c-a)*((x-a)/x+mp.log(c/x))
        return pc+ps
    high_precision = []
    for run in runs:
        name = run['name']
        rows = read_csv(OUT/run['states_file'])
        states[name] = rows
        check(len(rows) == 2907, name+' grid size')
        check(sum(q['certified'] == 'True' for q in rows) == run['classical_count'], name+' count')
        check(run['lost_count'] == 0, name+' no prior certificate lost')
        T, work = mp.mpf(run['horizon']), exact(run['work_upper'])
        for row in rows:
            idx = int(row['index'])
            ri, vi, ti = map(exact, (row['initial_radius'], row['radial_velocity'], row['tangent_velocity']))
            ji = (ri*ti)**2
            ei = (vi*vi+ti*ti)/2+potential(ri)-ri*ri/2+work
            check(exact(row['energy_cap_upper']) >= ei, name+f' energy upper {idx}')
            boundary_margin = ji/(2*b*b)-1/b-b*b/2-ei
            check((row['prior_certified'] == 'True') == (boundary_margin > 0), name+f' prior membership {idx}')
            if row['method'] in ('boundary_barrier', 'interior_barrier'):
                x = b if row['method'] == 'boundary_barrier' else ri+(b-ri)*(mp.mpf(row['cells_evaluated'])-mp.mpf('.5'))/run['radial_cells']
                margin = ji/(2*x*x)-1/x-x*x/2-ei
                check(row['certified'] == 'True' and margin >= exact(row['barrier_margin_lower']) > 0, name+f' barrier {idx}')
                continue
            lower = float(row['flight_time_lower'])
            check(lower >= 0 and (row['certified'] == 'True') == (exact(lower) > T), name+f' strict time decision {idx}')
            # Independent unvalidated quadrature challenges every saved lower sum.
            rf, jf, ef = map(float, (ri, ji, ei))
            Q = lambda x: 2*ef-jf/(x*x)+2/x+x*x
            xx = np.linspace(rf, .9, 1025)
            if min(Q(xx)) > 1e-9:
                ref, err = quad(lambda x: 1/math.sqrt(Q(x)), rf, .9, epsabs=2e-11, epsrel=2e-11)
                check(lower <= ref+max(20*err, 1e-10), name+f' independent quadrature {idx}')
            # Check all newly certified T=1 states and near-threshold failures
            # in the main refined run at 80 decimal digits.
            if name == 'main_1_r2048_p128' and ((row['certified'] == 'True' and row['prior_certified'] == 'False')
                    or abs(lower-float(T)) < .02):
                Qmp = lambda x: 2*ei-ji/(x*x)+2/x+x*x
                knots = [ri+(b-ri)*k/16 for k in range(17)]
                check(min(Qmp(x) for x in knots) > 0, f'high precision positive integrand {idx}')
                ref = mp.quad(lambda x: 1/mp.sqrt(Qmp(x)), knots)
                check(exact(lower) <= ref, f'high precision lower sum {idx}')
                if row['certified'] == 'True':
                    check(ref > T, f'high precision time margin {idx}')
                high_precision.append(dict(index=idx, certified=row['certified'] == 'True',
                    stored_lower=lower, reference_time=mp.nstr(ref, 40)))
        timings.append(dict(name=name, old_seconds=run['old_classifier_seconds'],
                            classical_seconds=run['classical_classifier_seconds']))
    for source in ('same_horizon_.25', 'horizon_.5', 'horizon_.75', 'main_1'):
        sets = [{int(r['index']) for r in states[f'{source}_r{n}_p128'] if r['certified'] == 'True'} for n in (128, 512, 2048)]
        check(sets[0] <= sets[1] <= sets[2], source+' refinement preserves membership')
    for key in ('certified', 'method'):
        check([r[key] for r in states['main_1_r512_p128']] == [r[key] for r in states['main_1_r512_p192']], 'precision preserves '+key)
    mask = lambda name: {int(r['index']) for r in states[name] if r['certified'] == 'True'}
    check(mask('main_1_r2048_p128') <= mask('fine_1_r2048_p128'), 'finer source preserves membership')
    check(mask('main_1_r2048_p128') <= mask('horizon_.75_r2048_p128') <= mask('horizon_.5_r2048_p128') <= mask('same_horizon_.25_r2048_p128'), 'horizon membership nests')
    controls = []
    validation_inputs = {}
    for case in ('coarse', 'medium', 'dt_control', 'fine'):
        path = ROOT/f'results/warm_volterra/{case}_tracers.csv'
        rows = read_csv(path)
        validation_inputs[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        check(len(rows) == 2907, case+' full numerical grid')
        for proofname in ('main_1_r2048_p128', 'fine_1_r2048_p128'):
            cert = states[proofname]
            check(all(int(x['index']) == int(y['index']) and x['initial_radius'] == y['initial_radius']
                      and x['radial_velocity'] == y['radial_velocity'] and x['tangent_velocity'] == y['tangent_velocity']
                      for x, y in zip(rows, cert)), case+' numerical grid matches '+proofname)
            maxima = [float(x['max_radius']) for x, y in zip(rows, cert) if y['certified'] == 'True']
            check(max(maxima) < .9, case+' no newly certified crossings '+proofname)
            controls.append(dict(case=case, proof=proofname, count=len(maxima), max_radius=max(maxima), crossings=0))
    path = ROOT/'results/warm_shell_enclosure/warm_fine_tracers.csv'
    rows = read_csv(path)
    validation_inputs[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    check(len(rows) == 2907, 'short horizon full numerical grid')
    cert = states['same_horizon_.25_r2048_p128']
    check(all(x['initial_radius'] == y['initial_radius'] and x['radial_velocity'] == y['radial_velocity']
              and x['tangent_velocity'] == y['tangent_velocity'] for x, y in zip(rows, cert)), 'short horizon numerical grid matches')
    maxima = [float(x['max_radius']) for x, y in zip(rows, cert) if y['certified'] == 'True']
    check(max(maxima) < .9, 'short horizon no newly certified crossings')
    controls.append(dict(case='warm_fine', proof='same_horizon_.25_r2048_p128', count=len(maxima), max_radius=max(maxima), crossings=0))
    reproduction = json.loads((OUT/'reproduction_receipt.json').read_text())
    for p, digest in reproduction['output_sha256'].items():
        check(receipt['output_sha256'][p] == digest, 'headline reproduction '+p)
    for p, digest in reproduction['source_sha256'].items():
        check(hashlib.sha256((ROOT/p).read_bytes()).hexdigest() == digest, 'reproduction source '+p)
    analysis = json.loads((OUT/'analysis_receipt.json').read_text())
    check(hashlib.sha256((ROOT/'scripts/analyze_classical_comparison.py').read_bytes()).hexdigest() == analysis['source_sha256'], 'analysis source hash')
    check(hashlib.sha256((OUT/'runs.json').read_bytes()).hexdigest() == analysis['input_sha256'], 'analysis input hash')
    for p, digest in analysis['output_sha256'].items():
        check(hashlib.sha256((ROOT/p).read_bytes()).hexdigest() == digest, 'figure hash '+p)
    result = dict(passed=count, high_precision_flight_checks=high_precision,
        numerical_controls=controls, timings=timings,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        numerical_input_sha256=validation_inputs,
        scope='Independent formulas, high-precision checks and numerical counterexample search; no external peer review.')
    (OUT/'audit.json').write_text(json.dumps(result, indent=2)+'\n')
    print('passed', count, 'checks;', len(high_precision), 'high-precision flight integrals', flush=True)


if __name__ == '__main__':
    main()
