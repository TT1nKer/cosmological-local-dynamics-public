"""Artifact/provenance checks, separate from physical experiments and unit tests."""
from pathlib import Path
import csv
import hashlib
import json
import math

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/variation_sampling'
checks = 0


def check(condition, description):
    global checks
    if not condition:
        raise AssertionError(description)
    checks += 1


for folder in [OUT, OUT/'stationary_mesh']:
    receipt = json.loads((folder/'execution_receipt.json').read_text())
    for path, digest in receipt['source_hashes'].items():
        check(hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest, f'source hash: {path}')
    for name, digest in receipt['data_hashes'].items():
        check(hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest, f'data hash: {name}')

rows = list(csv.DictReader((OUT/'crossing_runs.csv').open()))
check(len(rows)==11520, 'complete crossing sweep')
groups = {}
for row in rows:
    loss, event = float(row['measured_loss']), float(row['exact_event_loss'])
    check(0 <= loss <= event <= 1, 'sampled variation lies between zero and gross crossings')
    check(float(row['continuum_loss'])==0, 'exact stationary continuum')
    check(math.isclose(float(row['kappa']), int(row['n'])*float(row['delta_theta']), rel_tol=2e-15), 'joint-resolution parameter')
    key = row['method'], row['n'], row['replicate'], row['radius']
    groups.setdefault(key, {})[row['path']] = loss
for values in groups.values():
    check(values['consistent']<=values['critical']<=values['event_limit'], 'nested partitions cannot reduce sampled variation')

summary = json.loads((OUT/'summary.json').read_text())
check(abs(summary['gross_work_per_period']-math.pi/2)<1e-15, 'analytic integrated work')
for row in summary['snapshot_summaries']:
    check('exact_event_work_sem' not in row, 'no invalid SEM for infinite-variance origin work')

stationary = json.loads((OUT/'stationary_mesh/summary.json').read_text())
check(len(stationary)==6, 'complete stationary mesh controls')
for case in stationary:
    check(abs(case['C']-(case['radius']-case['alpha']*case['radius']**4))<1e-15, 'stationary scale condition')
    check(case['actual_continuum_erosion']==case['actual_continuum_coherent_residual']==0, 'zero physical budgets')
    check(case['initial']['variation_candidate_mass']==1, 'all states initially pass sampled static variation condition')
    saved = list(csv.DictReader((OUT/'stationary_mesh'/f"{case['name']}.csv").open()))
    check(len(saved)==41, 'declared stationary snapshot count')
    for row in saved:
        check(int(row['coherent_observed_violation_count'])==int(row['variation_observed_violation_count'])==0,
              'no observed candidate violation')
    check(float(saved[-1]['erosion_from_origin'])==case['final']['erosion_from_origin'], 'summary matches CSV')

report = dict(passed=True, checks=checks,
              scope='Artifact identities and provenance checks; not new simulations, tests of priority, or continuum validation.')
(OUT/'artifact_audit.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report))
