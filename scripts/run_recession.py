"""All-future analytical candidates, with finite numerical attempts at falsification.

Infinite-time status comes from the integrable envelope, never from the finite
challenge horizon. The pair closure is a reciprocal softened Newtonian model.
"""
from pathlib import Path
import sys,csv,json,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.robust import Budget,integrate_forced
from cosmolocal.recession import (certify_receding,recession_rate_lower,
    integrate_pair,softened_companion_force,companion_integral_upper)
from cosmolocal.validated import check_candidate,check_recession_premise
from cosmolocal.model import LCDM
from run_uncertainty import MASS,SCALE,stressed_state

OUT=ROOT/'results/recession';OUT.mkdir(parents=True,exist_ok=True)
CONFIGS={
    'isolated':dict(mu=0,d=3,rate=1),
    'prescribed_near':dict(mu=1,d=3,rate=1),
    'pair_near':dict(mu=1,d=3,pair=True),
    'pair_massive':dict(mu=10,d=5,pair=True),
    'pair_uncertain':dict(mu=1,d=3,pair=True,error=True),
    'slow_recession':dict(mu=1,d=3,rate=.1),
}


def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def budget(y,c):
    error=c.get('error',False)
    return Budget(0,MASS*(.9 if error else 1),MASS*(1.1 if error else 1),
        position_error=.01*np.linalg.norm(y[:3]) if error else 0,
        velocity_error=.01*np.linalg.norm(y[3:]) if error else 0)


def main():
    start=time.perf_counter();bg=LCDM();K=np.zeros((3,3));challenge_T=12
    states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    rows=[];summaries=[];lookup={};balls=[];premises=[]
    for name,c in CONFIGS.items():
        c['rate']=c.get('rate') or float(recession_rate_lower(budget(states[0],c).mass_upper,c['mu'],c['d']))
        if c.get('pair'):
            premise=check_recession_premise(budget(states[0],c).mass_upper,c['mu'],c['d'],bg.h(0)*c['d'],c['rate'])
            premises.append(dict(scenario=name,**premise))
            if not premise['positive']:raise RuntimeError(f'Unproved recession premise {name}')
        count=0
        for i,y in enumerate(states):
            B=budget(y,c);rhi=np.linalg.norm(y[:3])+B.position_error
            p=certify_receding(y,SCALE,B,c['mu'],c['d'],c['rate'],
                               outer_radii=np.geomspace(rhi*(1+1e-8),1,128))
            rows.append(dict(scenario=name,id=i,**p));lookup[name,i]=p;count+=p['certified']
            if p['certified']:
                check=check_candidate(y,SCALE,K,B,p,companion=dict(mass=c['mu'],distance_lower=c['d'],recession_rate=c['rate']))
                balls.append(dict(scenario=name,id=i,**check))
                if not check['positive']:raise RuntimeError(f'All-future scalar inequality not validated: {balls[-1]}')
        summaries.append(dict(scenario=name,states=len(states),certified=count,rate=c['rate'],
                              scope='all_future_conditional',recession_premise='pair_comparison' if c.get('pair') else 'prescribed'))
        print('recession coverage',summaries[-1],flush=True)
    save('certificates.csv',rows);save('coverage.csv',summaries)
    (OUT/'premise_checks.json').write_text(json.dumps(premises,indent=2)+'\n')
    with (OUT/'ball_validation.jsonl').open('w') as f:
        for row in balls:f.write(json.dumps(row)+'\n')
    challenges=[];pair_checks=[]
    for name,c in CONFIGS.items():
        if c['mu']==0:continue
        positive=[i for i in range(len(states)) if lookup[name,i]['certified']]
        selected=sorted(positive,key=lambda i:lookup[name,i]['margin'])[:12]
        R0=np.array([0.,0.,c['d']]);vr=float(bg.h(0))*c['d']
        if c.get('pair'):
            pair=integrate_pair(R0,[.4*vr,0,vr],budget(states[0],c).mass_initial_min+c['mu'],horizon=challenge_T)
            if not pair.success:raise RuntimeError(pair.message)
            ts=np.linspace(0,challenge_T,1001)
            ratio=np.linalg.norm(pair.sol(ts)[:3],axis=0)/(c['d']*np.exp(c['rate']*ts))
            pair_checks.append(dict(scenario=name,min_recession_ratio=float(ratio.min()),
                                    final_distance=float(np.linalg.norm(pair.y[:3,-1]))))
            if ratio.min()<1-1e-10:raise RuntimeError('Pair violates exponential comparison')
            position=lambda t:pair.sol(t)[:3]
        else:
            position=lambda t:c['d']*np.exp(c['rate']*t)*np.array([np.cos(3*t),np.sin(3*t),0.])
        for i in selected:
            B=budget(states[i],c);y=stressed_state(states[i],B);p=lookup[name,i];b=p['outer_radius']
            for mode in ['full_companion','joint_work']:
                def forcing(t,q,v):
                    if mode=='full_companion':return softened_companion_force(q,position(t),c['mu'],SCALE)
                    distance=c['d']*np.exp(c['rate']*t)
                    eps=c['mu']*(2*distance-b)/(distance*distance*(distance-b)**2)
                    w=v-np.cross(np.cross(q,v),q)/(b*b)
                    return eps*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
                run=integrate_forced(y,SCALE,K,lambda t:B.mass_initial_min,lambda t:0,forcing,
                    horizon=challenge_T,boundary=b,max_step=.04,rtol=2e-11,atol=2e-13)
                satisfied=not run['exited'] and run['min_radius']>p['inner_radius']-1e-7
                residual=float(companion_integral_upper(b,c['mu'],c['d']*np.exp(c['rate']*challenge_T),c['rate']))
                challenges.append(dict(scenario=name,id=i,mode=mode,satisfied=satisfied,
                    certificate_margin=p['margin'],remaining_force_integral_upper=residual,
                    **{k:v for k,v in run.items() if k!='solution'}))
                if not satisfied:raise RuntimeError(f'All-future candidate contradicted: {challenges[-1]}')
        save('challenges.csv',challenges)
        print('recession finite challenges',name,len(selected)*2,flush=True)
    save('pair_checks.csv',pair_checks)
    summary=dict(date='2026-11-06',configs=CONFIGS,coverage=summaries,
        positive_candidates=len(balls),ball_validated=len(balls),pair_premises=len(premises),
        positive_pair_premises=sum(p['positive'] for p in premises),
        finite_challenges=len(challenges),challenge_horizon=challenge_T,violations=0,
        max_work_error=max(r['energy_work_error'] for r in challenges),
        scope='All-future theorem in declared Newtonian model; finite integrations are falsification checks only',
        seconds=time.perf_counter()-start)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
