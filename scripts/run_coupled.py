"""Compare joint energy/angular-momentum barriers with the preceding experiment.

Reuses the already computed full companion trajectories, then runs additional
state-dependent disturbances chosen to maximize instantaneous joint work.
"""
from pathlib import Path
import sys,csv,json,time
from dataclasses import replace
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.robust import certify,integrate_forced,pumping_tensor
from cosmolocal.validated import check_candidate
from run_companion import CONFIGS,budget,bound_function
from run_uncertainty import MASS,SCALE,stressed_state

OUT=ROOT/'results/coupled';OUT.mkdir(parents=True,exist_ok=True)


def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def main():
    start=time.perf_counter();K=np.zeros((3,3))
    states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    prior=list(csv.DictReader((ROOT/'results/companion/certificates.csv').open()))
    baseline={(r['scenario'],int(r['id'])):r['certified']=='True' for r in prior if r['method']=='sharp_fullL'}
    configs={**CONFIGS,'evolving_equal':dict(mu=1,d=3,T=1,error=True,mass_loss=.05)}
    rows=[];summaries=[];lookup={};validation=[];minimum_gap=float('inf')
    for name,c in configs.items():
        counts=dict(amplitude=0,coupled=0,coupled_barrier=0,union=0,new_vs_amplitude=0)
        for i,y in enumerate(states):
            B=budget(y,c)
            if 'mass_loss' in c:B=replace(B,mass_loss=c['mass_loss']*MASS,mass_upper=1.3*MASS)
            spheres=np.geomspace((np.linalg.norm(y[:3])+B.position_error)*(1+1e-8),1,128)
            if (name,i) not in baseline:
                p=certify(y,SCALE,K,B,outer_radii=spheres,route='amplitude',full_angular=True,
                          forcing_bound=bound_function(c,'sharp'))
                baseline[name,i]=p['certified']
                rows.append(dict(scenario=name,id=i,**p))
            flags=[baseline[name,i]];counts['amplitude']+=flags[0]
            for route in ['coupled','coupled_barrier']:
                p=certify(y,SCALE,K,B,outer_radii=spheres,route=route,full_angular=True,
                          forcing_bound=bound_function(c,'sharp'))
                rows.append(dict(scenario=name,id=i,**p));lookup[name,i,route]=p
                flags.append(p['certified']);counts[route]+=p['certified']
                if p['certified']:
                    minimum_gap=min(minimum_gap,p['margin'])
                    ball=check_candidate(y,SCALE,K,B,p,companion=dict(mass=c['mu'],distance_lower=c['d'],kind='sharp'))
                    validation.append(dict(scenario=name,id=i,route=route,**ball))
                    if not ball['positive']:raise RuntimeError(f'Positive floating candidate failed ball check: {validation[-1]}')
            counts['union']+=any(flags);counts['new_vs_amplitude']+=any(flags) and not flags[0]
        summaries.append(dict(scenario=name,states=len(states),**counts))
        print('coupled coverage',summaries[-1],flush=True)
    save('certificates.csv',rows);save('coverage.csv',summaries)
    with (OUT/'ball_validation.jsonl').open('w') as f:
        for r in validation:f.write(json.dumps(r)+'\n')
    # Same integrations, different proposed annuli: do not count as new orbits.
    checks=[]
    for row in csv.DictReader((ROOT/'results/companion/challenges.csv').open()):
        name=row['scenario'];i=int(row['id'])
        for route in ['coupled','coupled_barrier']:
            p=lookup[name,i,route]
            satisfied=not p['certified'] or (row['exited']=='False' and
                float(row['min_radius'])>p['inner_radius']-1e-7 and float(row['max_radius'])<p['outer_radius']+1e-7)
            checks.append(dict(scenario=name,id=i,motion=row['motion'],route=route,certified=p['certified'],satisfied=satisfied))
            if not satisfied:raise RuntimeError(f'Previously integrated orbit contradicts new proof: {checks[-1]}')
    save('reused_companion_checks.csv',checks)
    stresses=[]
    for name,c in configs.items():
        if c['mu']==0:continue
        positive=[i for i in range(len(states)) if lookup[name,i,'coupled_barrier']['certified']]
        weak=sorted(positive,key=lambda i:lookup[name,i,'coupled_barrier']['margin'])[:12]
        gains=[i for i in positive if not baseline[name,i]]
        select=sorted(set(weak+[gains[j] for j in np.linspace(0,len(gains)-1,min(12,len(gains)),dtype=int)]))
        for i in select:
            B=budget(states[i],c)
            if 'mass_loss' in c:B=replace(B,mass_loss=c['mass_loss']*MASS,mass_upper=1.3*MASS)
            p=lookup[name,i,'coupled_barrier'];b=p['outer_radius'];eps=p['forcing_amplitude']
            y=stressed_state(states[i],B)
            mass=lambda t:B.mass_initial_min-B.mass_loss*(1-np.exp(-t/.08))
            mass_prime=lambda t:-B.mass_loss/.08*np.exp(-t/.08)
            for mode in ['joint_work','energy_work']:
                def forcing(t,q,v):
                    if mode=='energy_work':return pumping_tensor(q,v,eps)
                    w=v-np.cross(np.cross(q,v),q)/(b*b)
                    return eps*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
                run=integrate_forced(y,SCALE,K,mass,mass_prime,forcing,horizon=B.horizon,
                                     boundary=b,max_step=.02,rtol=2e-11,atol=2e-13)
                satisfied=not run['exited'] and run['min_radius']>p['inner_radius']-1e-7
                stresses.append(dict(scenario=name,id=i,mode=mode,margin=p['margin'],
                                     gained=not baseline[name,i],satisfied=satisfied,
                                     **{k:v for k,v in run.items() if k!='solution'}))
                if not satisfied:raise RuntimeError(f'Adversarial coupled challenge failed: {stresses[-1]}')
        save('stress_challenges.csv',stresses)
        print('coupled stress completed',name,len(select)*2,flush=True)
    summary=dict(date='2026-11-06',configs=configs,coverage=summaries,states=len(states),
                 positive_candidates=len(validation),ball_validated=sum(v['positive'] for v in validation),
                 minimum_positive_margin=minimum_gap,reused_companion_orbits=len(checks)//2,
                 reused_checks=len(checks),stress_trajectories=len(stresses),violations=0,
                 max_work_error=max(r['energy_work_error'] for r in stresses),seconds=time.perf_counter()-start)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
