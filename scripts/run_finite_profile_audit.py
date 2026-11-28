"""Regularize the prescribed Plummer histories; audit a known kinetic family.

The cutoff scan imposes a necessary bulk-kinetic floor only. Kurth is a
separate exact self-consistent family, not a validation of those histories.
"""
from pathlib import Path
import sys,csv,json,time
import numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.finite_profiles import TruncatedPlummer,integrate_truncated
from cosmolocal.kurth import sample_kurth,integrate_kurth,scale_potential,harmonic_radius_max
from cosmolocal.model import LCDM,ConstantTide,extrema
from cosmolocal.profile_evolution import ShapeBudget,certify_profile
from cosmolocal.robust import Budget
from cosmolocal.validated_profiles import check_profile_candidate
from run_profile_evolution import make_core,MASS
OUT=ROOT/'results/finite_profiles';OUT.mkdir(parents=True,exist_ok=True)


def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def cutoff_experiment():
    bg=LCDM();p=TruncatedPlummer(MASS,20);checks=[];rows=[];audits=[];moments=[]
    states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    timing=list(csv.DictReader((ROOT/'results/profile_timing/pericentre_times.csv').open()))
    configs=[('previous_fast',.002),('previous_slow',.1)]+[
        (f'bulk_fraction_{eta:g}',p.minimum_quintic_duration(.05,.06,eta)) for eta in [.01,.1,1.]]
    for k in [10,20,40,80,160,320,640,1280]:
        q=TruncatedPlummer(MASS,k)
        moments.append(dict(cutoff_ratio=k,total_mass=q.total_mass,inertia_at_initial=q.inertia(.05),
                            gravity_at_initial=q.gravitational_energy(.05),
                            previous_fast_peak_bulk_fraction=q.bulk_kinetic_floor(15/8*.01/.002)/abs(q.gravitational_energy(.05)),
                            duration_at_fraction_001=q.minimum_quintic_duration(.05,.06,.01)))
    save('cutoff_moments.csv',moments)
    for item in timing:
        i=int(item['id']);tp=float(item['pericentre_time']);y=states[i]
        r=np.linalg.norm(y[:3]);vr=y[:3]@y[3:]/r;j=np.linalg.norm(np.cross(y[:3],y[3:]))**2
        for label,duration in configs:
            eta=p.bulk_kinetic_floor(15/8*.01/duration)/abs(p.gravitational_energy(.05))
            for phase,onset in [('early',.2),('pericentre',max(0,tp-duration/2))]:
                core=make_core(.06,start=onset,duration=duration);T=max(8,onset+duration+4)
                kwargs=dict(bg=bg,horizon=T,breakpoints=[onset,onset+duration])
                run=integrate_truncated(r,vr,j,p,core,**kwargs)
                sol=run['solution'];t=run['end_time'];rr,vrr=sol.y[:2,-1];outcome='unresolved'
                if run['exited'] and vrr>0 and rr>(p.total_mass/bg.alpha(t))**(1/3):outcome='escape'
                elif not run['exited'] and rr<p.cutoff_ratio*.06:
                    # Every point of this candidate ball is inside the cutoff.
                    # Outer-shell constants cancel in relative potential depth.
                    last=np.array([rr,0,0,vrr,np.sqrt(j)/rr,0]);B=Budget(0,MASS,MASS);shape=ShapeBudget(.06,.06,.06)
                    outer=np.geomspace(rr*(1+1e-8),min(1.2,p.cutoff_ratio*.06),192)
                    cert=certify_profile(last,B,shape,tau=t,outer_radii=outer)
                    if cert['certified']:
                        checked=check_profile_candidate(last,B,shape,cert,tau=t)
                        if not checked['positive']:raise RuntimeError('Tail arithmetic failure')
                        checks.append(dict(id=i,configuration=label,phase=phase,tau=t,state=last.tolist(),candidate=cert,**checked))
                        outcome='retained'
                rows.append(dict(id=i,configuration=label,phase=phase,duration=duration,onset=onset,
                                 peak_bulk_fraction=eta,outcome=outcome,final_radius=float(rr),final_vr=float(vrr),
                                 **{k:v for k,v in run.items() if k!='solution'}))
                # Matched solver controls include rapid escape and low-budget
                # retained/escape possibilities without outcome-based omission.
                if i in [43,142] and phase=='pericentre' and label in ['previous_fast','bulk_fraction_0.01']:
                    control=integrate_truncated(r,vr,j,p,core,method='Radau',rtol=2e-12,atol=2e-14,**kwargs)
                    ts=np.linspace(0,min(t,control['end_time']),1201)
                    diff=float(np.max(abs(sol.sol(ts)[0]-control['solution'].sol(ts)[0])))
                    agree=run['exited']==control['exited']
                    audits.append(dict(id=i,configuration=label,phase=phase,exit_agreement=agree,
                                       max_radius_difference=diff,end_time_difference=abs(t-control['end_time']),
                                       control_work_error=control['energy_work_error']))
                    if not agree or diff>2e-6:raise RuntimeError('Solver disagreement')
        save('challenges.csv',rows)
        print('cutoff',i,[r['outcome'] for r in rows[-10:]],flush=True)
    save('solver_controls.csv',audits)
    with (OUT/'terminal_certificates.jsonl').open('w') as f:
        for c in checks:f.write(json.dumps(c)+'\n')
    totals=[]
    for label,duration in configs:
        for phase in ['early','pericentre']:
            selected=[r for r in rows if r['configuration']==label and r['phase']==phase]
            totals.append(dict(configuration=label,phase=phase,duration=duration,peak_bulk_fraction=selected[0]['peak_bulk_fraction'],
                               **{k:sum(r['outcome']==k for r in selected) for k in ['retained','escape','unresolved']}))
    save('outcomes.csv',totals)
    # Does a much smaller, closed shape excursion survive finite-energy cutoff?
    old=json.loads((ROOT/'results/profile_evolution/summary.json').read_text());y=np.array(old['counterexample_initial_state'])
    p1=TruncatedPlummer(1,20);closed=[]
    for label,sf,ret in [('fixed',.05,None),('five_percent_closed',.0525,.6)]:
        core=make_core(sf,start=0,duration=.01,return_start=ret)
        run=integrate_truncated(y[0],y[3],.2,p1,core,bg=ConstantTide(1),horizon=8,breakpoints=[.01,.6,.61])
        closed.append(dict(history=label,peak_bulk_fraction=p1.bulk_kinetic_floor(15/8*(sf-.05)/.01)/abs(p1.gravitational_energy(.05)),
                           final_scale=core(run['end_time'])[0],**{k:v for k,v in run.items() if k!='solution'}))
    save('closed_counterexample.csv',closed)
    return dict(amplitude=MASS,cutoff_ratio=20,total_mass=p.total_mass,selected_ids=[int(x['id']) for x in timing],
                trajectories=len(rows),solver_controls=len(audits),terminal_ball_checks=len(checks),outcomes=totals,
                closed_counterexample=closed,max_work_error=max(r['energy_work_error'] for r in rows),
                max_control_radius_difference=max(r['max_radius_difference'] for r in audits),
                scope='Necessary minimum bulk kinetic energy only; arbitrary scale histories are not self-consistent Vlasov solutions. Per-tracer timing and numerical endpoints, not population frequencies or interval ODE validation.')


def kurth_experiment():
    C=.4-.4**4;E=float(scale_potential(.48,C));U=np.sqrt(2*(E-scale_potential(.4,C)))
    low=brentq(lambda R:scale_potential(R,C)-E,.1,.4,xtol=5e-15)
    barrier=extrema(C)[1];cycle_work=1.5*(1/low-1/.48)
    X,V=sample_kurth(64);results={};curves=[];controls=[]
    save('kurth_initial_sample.csv',[dict(id=i,X1=x[0],X2=x[1],X3=x[2],V1=v[0],V2=v[1],V3=v[2]) for i,(x,v) in enumerate(zip(X,V))])
    for name,bg in [('constant_lambda',ConstantTide(1)),('lcdm',LCDM())]:
        run=integrate_kurth(.4,U,C,bg=bg,horizon=20,X=X,V=V)
        results[name]={k:v for k,v in run.items() if k!='solution'}
        sol=run['solution'];ts=np.unique(np.r_[np.linspace(0,20,4001),sol.t_events[0]])
        z=sol.sol(ts);radii=np.linalg.norm(z[4:4+3*len(X)].reshape(len(X),3,-1),axis=1)
        erosion=np.r_[0,np.cumsum(np.maximum(0,1.5*(1/z[0,:-1]-1/z[0,1:])))]
        results[name]['measured_cumulative_erosion']=float(erosion[-1])
        for k,t in enumerate(ts):
            curves.append(dict(background=name,tau=float(t),scale=float(z[0,k]),scale_rate=float(z[1,k]),
                               tracer0=float(radii[0,k]),max_sample_radius=float(radii[:,k].max()),
                               cumulative_erosion=float(erosion[k]),external_work=float(z[3,k])))
        # Independent implicit integration, with only three characteristics to
        # keep a dense implicit Jacobian small. Same analytic force model.
        ctl=integrate_kurth(.4,U,C,bg=bg,horizon=4,X=X[:3],V=V[:3],method='Radau',rtol=2e-12,atol=2e-14)
        tcheck=np.linspace(0,4,801)
        control_diff=float(np.max(abs(sol.sol(tcheck)[:2]-ctl['solution'].sol(tcheck)[:2])))
        controls.append(dict(background=name,max_scale_state_difference=control_diff,
                             **{k:v for k,v in ctl.items() if k not in ['solution','turning_times']}))
        if control_diff>1e-7:raise RuntimeError('Kurth scale control disagrees')
        if run['max_normalized_radius']>=1 or run['max_position_error']>1e-7:raise RuntimeError('Kurth characteristic validation failed')
        print('Kurth',name,results[name],flush=True)
    save('kurth_trajectories.csv',curves);save('kurth_solver_controls.csv',controls)
    return dict(mass=1,C=C,initial_scale=.4,initial_scale_rate=U,envelope_energy=E,
                exact_inner_turning_radius=low,exact_outer_turning_radius=.48,outer_barrier=barrier,
                envelope_barrier_gap=float(scale_potential(barrier,C)-E),
                erosion_per_complete_expansion=cycle_work,
                sample_size=64,seed=6021,support_radius_bound=float(harmonic_radius_max(X,V).max()),
                backgrounds=results,solver_controls=controls,
                scope='Known exact weak Kurth scaling family. Analytic density supplies self-gravity; finite particles verify characteristics, not an N-body or generic stability experiment.')


def main():
    start=time.perf_counter();cutoff=cutoff_experiment()
    (OUT/'cutoff_summary.json').write_text(json.dumps(cutoff,indent=2)+'\n')
    kurth=kurth_experiment()
    summary=dict(cutoff=cutoff,kurth=kurth,elapsed_seconds=time.perf_counter()-start)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('Completed finite-profile audit',summary['elapsed_seconds'],flush=True)


if __name__=='__main__':main()
