"""Controlled-resolution self-gravity runs and conditional-bound diagnostics."""
from pathlib import Path
import sys,json,csv,time,argparse
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.spherical_vlasov import kurth_radial_sample,evolve_spherical
from cosmolocal.coherent_profiles import KineticBudgetDiagnostic
OUT=ROOT/'results/kinetic_diagnostics';OUT.mkdir(exist_ok=True)
parser=argparse.ArgumentParser();parser.add_argument('--cases',nargs='*');args=parser.parse_args()


def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def main():
    C=.3744;R0=.4;U0=np.sqrt(719/15000);T=4.
    refsol=solve_ivp(lambda t,z:[z[1],C/z[0]**3-1/z[0]**2+z[0]],(0,T),[R0,U0],
                     rtol=2e-12,atol=2e-14,dense_output=True,max_step=.01)
    ref=lambda t:(*refsol.sol(t),C)
    configs=[('pilot',13,.004,.002,.05,7103),
             ('base',15,.002,.001,0.,7103),('base_time',15,.002,.0005,0.,7103),
             ('base_space',15,.001,.001,0.,7103),('base_sample',16,.002,.001,0.,7103),
             ('kick',15,.002,.001,.05,7103),('kick_fine',16,.001,.0005,.05,7103),
             ('kick_seed',16,.001,.0005,.05,7104)]
    summary_path=OUT/'summary.json';summaries=json.loads(summary_path.read_text()) if summary_path.exists() else []
    for name,power,dr,dt,kick,seed in configs:
        if args.cases and name not in args.cases:continue
        folder=OUT/name;folder.mkdir(exist_ok=True)
        q,v,w=kurth_radial_sample(power,seed=seed,R0=R0,U0=U0,C=C,kick=kick)
        budget=KineticBudgetDiagnostic(q,v,w,ref,radial_step=min(.001,dr/2))
        samples=[];next_sample=[0.];counter=[0]
        def observer(t,q,v,mesh):
            budget(t,q,v,mesh)
            if t+1e-10>=next_sample[0] or t>=T-1e-12:
                counter[0]+=1;next_sample[0]=counter[0]*.1
                row=budget.evaluate()
                samples.append(dict(time=t,residual_integrals=budget.B.tolist(),negative_mass_variation=budget.loss.tolist()))
                if row['coherent_observed_violation_count'] or row['variation_observed_violation_count']:
                    raise RuntimeError('Candidate violated; inspect sampling and proof before continuing')
        started=time.perf_counter()
        run=evolve_spherical(q,v,w,T,dt,dr=dr,reference=ref,sample_every=max(1,round(.02/dt)),observer=observer)
        elapsed=time.perf_counter()-started
        save(folder/'moments.csv',run['history']);save(folder/'budget_diagnostics.csv',budget.snapshots)
        (folder/'budget_arrays.json').write_text(json.dumps(dict(normalized_inner_grid=budget.ag.tolist(),physical_radial_grid=budget.rgrid.tolist(),samples=samples))+'\n')
        np.savez_compressed(folder/'final.npz',q=run['q'],v=run['v'],weights=w,
                            coherent_mask=budget.coherent_mask,variation_mask=budget.variation_mask)
        summary=dict(name=name,power=power,seed=seed,kick=kick,elapsed_seconds=elapsed,
                     **run['summary'],budget=budget.snapshots[-1])
        summaries=[x for x in summaries if x['name']!=name];summaries.append(summary)
        summary_path.write_text(json.dumps(summaries,indent=2)+'\n')
        print(json.dumps(summary),flush=True)


if __name__=='__main__':main()
