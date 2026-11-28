"""Same-assumptions comparison with a classical nonlinear scalar estimate.

The old linear work ceiling and the integrated comparison use identical state
sets, mass budgets, force envelopes, angular bounds and candidate radii.
This is not a benchmark of an external SOS or reachability software package.
"""
from pathlib import Path
import sys,csv,json,time
from dataclasses import replace
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.robust import certify,integrate_forced
from cosmolocal.validated import check_candidate
from cosmolocal.recession import companion_integral_upper
from run_companion import CONFIGS as FINITE,budget as finite_budget,bound_function
from run_recession import budget as future_budget
from run_uncertainty import MASS,SCALE,stressed_state

OUT=ROOT/'results/nonlinear_comparison';OUT.mkdir(parents=True,exist_ok=True)


def save(name,rows):
    if not rows:return
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def make_budget(y,c,future):
    B=future_budget(y,c) if future else finite_budget(y,c)
    return replace(B,mass_loss=.05*MASS,mass_upper=1.3*MASS) if c.get('loss') else B


def main():
    start=time.perf_counter();K=np.zeros((3,3))
    states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    future_configs=json.loads((ROOT/'results/recession/summary.json').read_text())['configs']
    cases=[(f'finite_{n}',c,False) for n,c in {**FINITE,'evolving_equal':dict(mu=1,d=3,T=1,error=True,loss=True)}.items()]
    cases += [(f'future_{n}',c,True) for n,c in future_configs.items()]
    reference={}
    for file,prefix in [('coupled','finite_'),('recession','future_')]:
        for r in csv.DictReader((ROOT/f'results/{file}/certificates.csv').open()):
            if r['route']=='coupled_barrier':reference[prefix+r['scenario'],int(r['id'])]=r['certified']=='True'
    rows=[];coverage=[];checks=[];challenges=[];times={'linear':0.,'nonlinear':0.}
    for name,c,future in cases:
        local=[];gains=[];proofs={}
        for i,y in enumerate(states):
            B=make_budget(y,c,future)
            options=dict(outer_radii=np.geomspace((np.linalg.norm(y[:3])+B.position_error)*(1+1e-8),1,128),
                         forcing_bound=bound_function(c,'sharp'),full_angular=True)
            companion=dict(mass=c['mu'],distance_lower=c['d'],kind='sharp')
            if future:
                options.update(all_future=True,force_integral=lambda b:companion_integral_upper(b,c['mu'],c['d'],c['rate']))
                companion['recession_rate']=c['rate']
            pair=[]
            for method,route in [('linear','coupled_barrier'),('nonlinear','coupled_bihari')]:
                t0=time.perf_counter()
                p=certify(y,SCALE,K,B,route=route,**options)
                times[method]+=time.perf_counter()-t0
                rows.append(dict(scenario=name,id=i,method=method,**p));pair.append(p)
                if method=='nonlinear' and p['certified']:
                    check=check_candidate(y,SCALE,K,B,p,companion=companion)
                    checks.append(dict(scenario=name,id=i,**check))
                    if not check['positive']:raise RuntimeError(f'Arb check failed: {checks[-1]}')
            old,new=pair
            if old['certified']!=reference[name,i]:raise RuntimeError('Historical linear baseline changed')
            if old['certified'] and not new['certified']:raise RuntimeError('Nonlinear comparison lost a positive state')
            gained=new['certified'] and not old['certified']
            local.append(dict(linear=old['certified'],nonlinear=new['certified'],gained=gained))
            if gained:gains.append(i);proofs[i]=new
        coverage.append(dict(scenario=name,all_future=future,states=len(states),
            **{key:sum(r[key] for r in local) for key in ['linear','nonlinear','gained']},lost=0))
        # Checkpoint after each scenario rather than retaining the whole run only in memory.
        save('coverage.csv',coverage);save('certificates.csv',rows)
        with (OUT/'ball_validation.jsonl').open('w') as f:
            for check in checks:f.write(json.dumps(check)+'\n')
        print('comparison',coverage[-1],flush=True)
        selected=sorted(gains,key=lambda i:proofs[i]['margin'])[:8]
        for i in selected:
            B=make_budget(states[i],c,future);y=stressed_state(states[i],B);p=proofs[i];b=p['outer_radius']
            def forcing(t,q,v):
                d=c['d']*np.exp(c['rate']*t) if future else c['d']
                eps=c['mu']*(2*d-b)/(d*d*(d-b)**2)
                w=v-np.cross(np.cross(q,v),q)/(b*b)
                return eps*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
            mass=lambda t:B.mass_initial_min-B.mass_loss*(1-np.exp(-t/.08))
            md=lambda t:-B.mass_loss/.08*np.exp(-t/.08)
            run=integrate_forced(y,SCALE,K,mass,md,forcing,horizon=12 if future else B.horizon,
                                 boundary=b,rtol=2e-11,atol=2e-13,max_step=.025)
            satisfied=not run['exited'] and run['min_radius']>p['inner_radius']-1e-7
            challenges.append(dict(scenario=name,id=i,margin=p['margin'],satisfied=satisfied,
                                   **{k:v for k,v in run.items() if k!='solution'}))
            if not satisfied:raise RuntimeError(f'Newly certified state violated the claim: {challenges[-1]}')
        save('challenges.csv',challenges)
        print('challenged new positives',name,len(selected),flush=True)
    summary=dict(date='2026-11-06',coverage=coverage,new_positive_candidate_checks=len(checks),
        arb_positive=sum(r['positive'] for r in checks),gains=sum(r['gained'] for r in coverage),lost=0,
        challenges=len(challenges),violations=0,max_work_error=max(r['energy_work_error'] for r in challenges),
        evaluation_seconds=times,total_seconds=time.perf_counter()-start,
        scope='Classical nonlinear comparison applied to the same specialized scalar inequality; not new physics or a benchmark of an external solver.')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    fig,axes=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
    for ax,future in zip(axes,[False,True]):
        subset=[r for r in coverage if r['all_future']==future];yy=np.arange(len(subset))
        for key,offset,color in [('linear',-.18,'#597e9b'),('nonlinear',.18,'#25816f')]:
            bars=ax.barh(yy+offset,[r[key] for r in subset],height=.34,label=key.capitalize(),color=color)
            ax.bar_label(bars,padding=3,fontsize=8)
        ax.set(yticks=yy,yticklabels=[r['scenario'].split('_',1)[1].replace('_',' ') for r in subset],
               xlim=(0,1050),xlabel='Certified states / 1024',title='All future' if future else 'Finite horizon')
        ax.invert_yaxis();ax.legend(loc='lower right',fontsize=8)
    fig.savefig(ROOT/'figures/nonlinear_comparison.png',dpi=180)
    fig.savefig(ROOT/'figures/nonlinear_comparison.pdf')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
