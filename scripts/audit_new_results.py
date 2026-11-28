"""Final audit after checker hardening, plus independent controls on actual exits.

The initial 18 Radau selections happened to contain only non-exiting orbits.
This selection explicitly adds exit events and the largest work residuals.
"""
from pathlib import Path
import sys,csv,json,time
from collections import Counter
from dataclasses import replace
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.validated import check_candidate
from cosmolocal.robust import certify,integrate_driven
import run_uncertainty as u
import run_companion as c
import run_recession as r

OUT=ROOT/'results/final_audit';OUT.mkdir(parents=True,exist_ok=True)


def read(path):return list(csv.DictReader((ROOT/path).open()))


def candidate(row):
    answer={}
    for k,v in row.items():
        if v in ['True','False']:answer[k]=v=='True'
        elif v=='':answer[k]=None
        else:
            try:answer[k]=float(v)
            except ValueError:answer[k]=v
    return answer


def main():
    start=time.perf_counter();states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    counts=Counter();failures=[];K=np.zeros((3,3))
    rec=json.loads((ROOT/'results/recession/summary.json').read_text())['configs']
    for group in ['uncertainty','companion','coupled','recession']:
        for raw in read(f'results/{group}/certificates.csv'):
            p=candidate(raw)
            if not p['certified']:continue
            y=states[int(p['id'])];name=p['scenario'];companion=None;nominal=K
            if group=='uncertainty':B=u.budget_for(y,name);nominal=u.K0
            elif group=='recession':
                config=rec[name];B=r.budget(y,config)
                companion=dict(mass=config['mu'],distance_lower=config['d'],recession_rate=config['rate'])
            else:
                config=c.CONFIGS[name] if name!='evolving_equal' else dict(mu=1,d=3,T=1,error=True)
                B=c.budget(y,config)
                if name=='evolving_equal':B=replace(B,mass_loss=.05*u.MASS,mass_upper=1.3*u.MASS)
                kind='hessian' if p.get('method','').startswith('hessian') else 'sharp'
                companion=dict(mass=config['mu'],distance_lower=config['d'],kind=kind)
            checked=check_candidate(y,u.SCALE,nominal,B,p,companion=companion)
            counts[group]+=1
            if not checked['positive']:failures.append(dict(group=group,scenario=name,id=int(p['id']),check=checked))
        print('rechecked',group,counts[group],flush=True)
    for row in read('results/uncertainty/search_audit.csv'):
        if row['old_label']!='False' or row['dense_label']!='True':continue
        y=states[int(row['id'])];B=u.budget_for(y,row['scenario']);radius=np.linalg.norm(y[:3])
        a=np.r_[0,np.geomspace(u.SCALE*.001,(radius-B.position_error)*(1-1e-8),256)]
        b=np.geomspace((radius+B.position_error)*(1+1e-8),1,512)
        p=certify(y,u.SCALE,u.K0,B,route=u.ROUTES[row['method']][0],outer_radii=b,inner_radii=a)
        checked=check_candidate(y,u.SCALE,u.K0,B,p);counts['dense_search_gains']+=1
        if not p['certified'] or not checked['positive']:failures.append(dict(group='dense_search_gains',id=int(row['id']),check=checked))
    if failures:raise RuntimeError(json.dumps(failures))
    rotating=read('results/uncertainty/rotating_challenges.csv');selected=[]
    for scenario,n in [('ideal',1),('loss10',1),('fast_tide',2),('combined_moderate',2),('combined_long',2)]:
        exits=[row for row in rotating if row['scenario']==scenario and row['exited']=='True']
        selected+=exits[:n]
    selected+=sorted(rotating,key=lambda row:float(row['energy_work_error']),reverse=True)[:3]
    selected=list({(row['scenario'],row['id']):row for row in selected}.values())
    audits=[]
    for old in selected:
        i=int(old['id']);name=old['scenario'];B=u.budget_for(states[i],name)
        H=u.rotating_history(B,name,i);y=u.stressed_state(states[i],B)
        run=integrate_driven(y,u.SCALE,H,horizon=B.horizon,method='Radau',rtol=2e-12,atol=2e-14,max_step=.01)
        row=dict(scenario=name,id=i,baseline_exited=old['exited']=='True',radau_exited=run['exited'],
            end_time_difference=abs(float(old['end_time'])-run['end_time']),
            min_radius_difference=abs(float(old['min_radius'])-run['min_radius']),
            max_radius_difference=abs(float(old['max_radius'])-run['max_radius']),
            old_work_error=float(old['energy_work_error']),new_work_error=run['energy_work_error'])
        audits.append(row)
        if row['baseline_exited']!=row['radau_exited']:raise RuntimeError(f'Exit disagreement: {row}')
        print('Radau audit',name,i,'exit',row['radau_exited'],flush=True)
    with (OUT/'targeted_radau.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(audits[0]));writer.writeheader();writer.writerows(audits)
    summary=dict(date='2026-11-06',counts=dict(counts),validated_total=sum(counts.values()),failures=failures,
        additional_radau_cases=len(audits),exit_cases=sum(row['radau_exited'] for row in audits),
        exit_disagreements=0,max_exit_time_difference=max(row['end_time_difference'] for row in audits),
        max_radial_extremum_difference=max(max(row['min_radius_difference'],row['max_radius_difference']) for row in audits),
        max_new_work_error=max(row['new_work_error'] for row in audits),seconds=time.perf_counter()-start,
        reason='Revalidate after explicit custom-envelope guards and threshold-crossing checks; cover actual exit events absent from the first 18 selections')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
