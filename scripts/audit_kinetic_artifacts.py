"""Cross-check stored summaries against raw records without rerunning dynamics."""
from pathlib import Path
import csv,hashlib,json,subprocess
import numpy as np
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'results/kinetic_pilots';D=ROOT/'results/kinetic_diagnostics'
read=lambda p:list(csv.DictReader(p.open()))
checks=[]


def check(name,condition):
    if not condition:raise AssertionError(name)
    checks.append(name)


def main():
    original={x['name']:x for x in json.loads((P/'radvp_comparison.json').read_text())}
    fixed={x['name']:x for x in json.loads((P/'origin_fix/radvp_comparison.json').read_text())}
    check('Five matched external cases',len(original)==len(fixed)==5 and original.keys()==fixed.keys())
    for name,x in fixed.items():
        check(f'{name}: same initial particle hash',x['initial_sha256']==original[name]['initial_sha256'])
        check(f'{name}: explicit independent-output reuse',x['independent_reused'] and x['independent']==original[name]['independent'])
        for folder,summary in [(P,original[name]),(P/'origin_fix',x)]:
            rows=read(folder/name/'moments.csv');z=np.load(folder/name/'external_final.npz')['state']
            check(f'{folder.name}/{name}: end time',abs(float(rows[-1]['time'])-summary['horizon'])<1e-12)
            check(f'{folder.name}/{name}: saved particle mass',abs(z[:,3].sum()-summary['external_final_mass'])<1e-14)
            check(f'{folder.name}/{name}: rank-energy summary',abs(max(abs(float(r['total_rank_energy'])-float(rows[0]['total_rank_energy'])) for r in rows)-summary['external_rank_energy_change'])<1e-13)
        check(f'{name}: no corrected deletion',len(np.load(P/'origin_fix'/name/'external_final.npz')['state'])==x['particles'])
    for x in json.loads((D/'summary.json').read_text()):
        name=x['name'];folder=D/name;rows=read(folder/'moments.csv');budgets=read(folder/'budget_diagnostics.csv')
        z=np.load(folder/'final.npz');N=x['particles']
        check(f'{name}: mass and endpoint size',len(z['q'])==N and abs(z['weights'].sum()-1)<1e-14)
        check(f'{name}: observed scale summary',abs(max(abs(float(r['scale_error'])) for r in rows)-x['max_scale_error'])<1e-14)
        check(f'{name}: observed CDF summary',abs(max(float(r['cdf_error']) for r in rows)-x['max_cdf_error'])<1e-14)
        check(f'{name}: no observed candidate violations',all(int(r['coherent_observed_violation_count'])==int(r['variation_observed_violation_count'])==0 for r in budgets))
        for kind in ['coherent','variation']:
            count=int(np.sum(z[kind+'_mask']))
            check(f'{name}: {kind} endpoint mask count',count==x['budget'][kind+'_candidate_count'])
            check(f'{name}: {kind} endpoint mass',abs(count/N-x['budget'][kind+'_candidate_mass'])<1e-14)
    check('Resolution wrapper exited successfully',json.loads((D/'resolution_receipt.json').read_text())['exit_code']==0)
    check('Full test wrapper exited successfully',json.loads((P/'full_tests_receipt.json').read_text())['exit_code']==0)
    check('93 tests passed','93 passed' in (P/'full_tests.log').read_text())
    probe=json.loads((P/'mass_probe_reproduction.json').read_text())
    for x,path in zip(probe['runs'],[P/'upstream_mass_probe.csv',P/'origin_fix/mass_probe.csv']):
        check(f'{x["variant"]}: rebuilt probe byte hash',hashlib.sha256(path.read_bytes()).hexdigest()==x['output_sha256'])
    source=ROOT/'tmp/kinetic/radVP'
    if source.exists():
        check('Pinned source checkout remains pristine',subprocess.check_output(['git','status','--porcelain'],cwd=source,text=True)=='')
        check('Pinned source revision',subprocess.check_output(['git','rev-parse','HEAD'],cwd=source,text=True).strip()==probe['commit'])
    (D/'artifact_audit.json').write_text(json.dumps(dict(checks_passed=len(checks),checks=checks,
        scope='Stored-artifact consistency audit; not a new trajectory integration, continuum error enclosure or independent physical experiment.'),indent=2)+'\n')
    print(f'{len(checks)} stored-artifact consistency checks passed.')


if __name__=='__main__':main()
