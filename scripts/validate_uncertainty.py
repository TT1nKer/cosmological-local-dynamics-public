"""Ball-arithmetic audit of every positive third-cycle candidate."""
from pathlib import Path
import sys,csv,json,time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
# Local task-only installation; ordinary reproduction may install the extra.
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
import flint
import numpy as np
from cosmolocal.validated import check_candidate
from run_uncertainty import budget_for,SCALE,K0,OUT


def main():
    start=time.perf_counter();states=np.loadtxt(OUT/'mock_states.csv',delimiter=',',skiprows=1)
    rows=[]
    with (OUT/'certificates.csv').open() as f:
        for c in csv.DictReader(f):
            if c['certified']!='True':continue
            i=int(c['id']);B=budget_for(states[i],c['scenario'])
            candidate=dict(route=c['route'],inner_radius=float(c['inner_radius']),outer_radius=float(c['outer_radius']))
            v=check_candidate(states[i],SCALE,K0,B,candidate)
            rows.append(dict(scenario=c['scenario'],id=i,method=c['method'],**v))
    with (OUT/'ball_validation.jsonl').open('w') as f:
        for r in rows:f.write(json.dumps(r)+'\n')
    counts={}
    for r in rows:
        key=r['scenario']+'/'+r['method'];counts[key]=counts.get(key,0)+r['positive']
    result=dict(python_flint=flint.__version__,precision_bits=128,positive_candidates=len(rows),
                validated=sum(r['positive'] for r in rows),not_validated=sum(not r['positive'] for r in rows),
                scope='Arithmetic enclosure for fixed candidate spheres and stated budgets; not a machine-checked proof or ODE enclosure',
                counts=counts,seconds=time.perf_counter()-start)
    (OUT/'ball_validation_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
