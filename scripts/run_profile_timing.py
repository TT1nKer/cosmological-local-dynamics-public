"""Matched timing/ramp-duration challenges following the profile-budget audit.

Pericentre timing is selected from the unperturbed orbit separately for each
tracer. This is a worst-case probe, not one common population history or a
causal model of feedback tracking individual stars.
"""
from pathlib import Path
import sys,json,csv,time
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.model import LCDM
from cosmolocal.robust import Budget
from cosmolocal.profile_evolution import ShapeBudget,certify_profile,integrate_profile
from cosmolocal.validated_profiles import check_profile_candidate
from run_profile_evolution import make_core,radial_control,MASS
OUT=ROOT/'results/profile_timing';OUT.mkdir(parents=True,exist_ok=True)


def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def main():
    started=time.perf_counter();bg=LCDM()
    original=json.loads((ROOT/'results/profile_evolution/summary.json').read_text())
    states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    ids=original['selected_ids'];rows=[];checks=[];audits=[];metadata=[]
    previous=list(csv.DictReader((ROOT/'results/profile_evolution/lost_label_challenges.csv').open()))
    independent_exit_cases=0
    for i in ids:
        y=states[i];r=np.linalg.norm(y[:3]);vr=y[:3]@y[3:]/r;j=np.linalg.norm(np.cross(y[:3],y[3:]))**2
        def peri(t,z):return z[1]
        peri.terminal=True;peri.direction=1
        base=solve_ivp(lambda t,z:[z[1],j/z[0]**3-MASS*z[0]/(z[0]**2+.05**2)**1.5+bg.alpha(t)*z[0]],
                       (0,20),[r,vr],rtol=2e-12,atol=2e-14,max_step=.02,events=peri)
        if not base.success or len(base.t_events[0])!=1:raise RuntimeError('No resolved first pericentre')
        tp=float(base.t_events[0][0]);metadata.append(dict(id=i,pericentre_time=tp,pericentre_radius=float(base.y[0,-1])))
        for name,duration,onset in [('early_fast',.002,.2),('pericentre_fast',.002,max(0,tp-.001)),
                                    ('pericentre_slow',.1,max(0,tp-.05))]:
            core=make_core(.06,start=onset,duration=duration);T=max(8,onset+duration+4)
            run=integrate_profile(y,lambda t:MASS,lambda t:0,lambda t:core(t)[0],lambda t:core(t)[1],
                                  horizon=T,max_step=.01,rtol=5e-12,atol=5e-14)
            last=run['solution'].y[:6,-1];t=run['end_time'];rr=np.linalg.norm(last[:3]);outward=last[:3]@last[3:]>0
            outcome='unresolved'
            if run['exited'] and outward and rr>(MASS/bg.alpha(t))**(1/3):outcome='escape'
            elif not run['exited']:
                shape=ShapeBudget(.06,.06,.06);B=Budget(0,MASS,MASS)
                p=certify_profile(last,B,shape,tau=t)
                if p['certified']:
                    check=check_profile_candidate(last,B,shape,p,tau=t)
                    if not check['positive']:raise RuntimeError('Tail arithmetic failure')
                    checks.append(dict(id=i,history=name,tau=t,state=last.tolist(),candidate=p,**check));outcome='retained'
            row=dict(id=i,history=name,expansion_start=onset,expansion_duration=duration,
                     outcome=outcome,horizon=T,**{k:v for k,v in run.items() if k!='solution'})
            rows.append(row)
            # Check the first two escaping timed cases and one retained case
            # in independently reduced radial coordinates with implicit Radau.
            if (outcome=='escape' and independent_exit_cases<2) or (i==ids[0] and name=='early_fast'):
                control=radial_control(y,lambda t:MASS,core,bg,horizon=T)
                ts=np.linspace(0,min(t,float(control.t[-1])),1201)
                delta=float(np.max(abs(np.linalg.norm(run['solution'].sol(ts)[:3],axis=0)-control.sol(ts)[0])))
                agreement=run['exited']==bool(len(control.t_events[0]))
                audits.append(dict(id=i,history=name,exit_agreement=agreement,max_radius_difference=delta,
                                   end_time_difference=abs(t-float(control.t[-1]))))
                if not agreement or delta>2e-6:raise RuntimeError('Independent timed control disagrees')
                if outcome=='escape':independent_exit_cases+=1
        save('challenges.csv',rows);save('pericentre_times.csv',metadata)
        print('timing',i,[r['outcome'] for r in rows[-3:]],flush=True)

    # The one exit in the earlier untimed run was not among its two audited
    # state IDs. Validate that event independently without repeating the grid.
    for old in previous:
        if old['outcome']!='escape':continue
        i=int(old['id']);name=old['history']
        core=make_core(.06,start=2. if name=='late' else .2,return_start=2. if name=='closed' else None)
        control=radial_control(states[i],lambda t:MASS,core,bg)
        agreement=bool(len(control.t_events[0]))
        audits.append(dict(id=i,history='previous_'+name,exit_agreement=agreement,
                           max_radius_difference=None,end_time_difference=abs(float(old['end_time'])-float(control.t[-1]))))
        if not agreement:raise RuntimeError('Earlier exit did not reproduce')
    save('independent_radial_controls.csv',audits)
    with (OUT/'terminal_certificates.jsonl').open('w') as f:
        for c in checks:f.write(json.dumps(c)+'\n')
    totals={}
    for name in ['early_slow_reused','early_fast','pericentre_slow','pericentre_fast']:
        source=[r for r in previous if r['history']=='early'] if name.endswith('reused') else [r for r in rows if r['history']==name]
        totals[name]={k:sum(r['outcome']==k for r in source) for k in ['retained','escape','unresolved']}
    changes=[]
    for i in ids:
        for duration,names in [(.002,('early_fast','pericentre_fast')),(.1,('early','pericentre_slow'))]:
            before=next(r['outcome'] for r in (previous if duration==.1 else rows) if int(r['id'])==i and r['history']==names[0])
            after=next(r['outcome'] for r in rows if r['id']==i and r['history']==names[1])
            if before!=after:changes.append(dict(id=i,duration=duration,early_outcome=before,pericentre_outcome=after))
    summary=dict(selected_ids=ids,new_challenges=len(rows),reused_challenges=24,reused_counted_as_new=False,
                 baseline_pericentre_integrations=len(metadata),outcomes=totals,paired_outcome_changes=changes,
                 terminal_ball_checks=len(checks),independent_radial_controls=len(audits),
                 max_work_error=max(r['energy_work_error'] for r in rows),
                 max_relative_work_error=max(r['relative_work_error'] for r in rows),
                 elapsed_seconds=time.perf_counter()-started,
                 scope='Per-tracer targeted timing; prescribed profiles, no population frequency inference or interval ODE validation')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('summary',json.dumps(summary),flush=True)


if __name__=='__main__':main()
