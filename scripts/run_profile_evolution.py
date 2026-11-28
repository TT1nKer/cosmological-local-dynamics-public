"""Test the physical scope of mass-only bounds under internal redistribution.

Uses the saved mock states, not a new population. Histories are prescribed
smooth spherical potentials, not self-consistent tidal stripping simulations.
"""
from pathlib import Path
import sys,json,csv,time
from dataclasses import asdict
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.model import LCDM,ConstantTide
from cosmolocal.robust import Budget
from cosmolocal.profile_evolution import ShapeBudget,certify_profile,integrate_profile,smooth_step
from cosmolocal.validated_profiles import check_profile_candidate
from cosmolocal.static import StaticPlummer

OUT=ROOT/'results/profile_evolution';OUT.mkdir(parents=True,exist_ok=True)
MASS=1.0156590782315549


def save(name,rows):
    if not rows:return
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def make_core(end,start=.2,duration=.1,return_start=None,second_start=None):
    def history(t):
        f,df=smooth_step(t,start,duration)
        if return_start is not None:
            g,dg=smooth_step(t,return_start,duration);f-=g;df-=dg
        if second_start is not None:
            g,dg=smooth_step(t,second_start,duration);f+=g;df+=dg
        return .05+(end-.05)*f,(end-.05)*df
    return history


def radial_control(y,mass,core,bg,horizon=8.):
    r=np.linalg.norm(y[:3]);vr=y[:3]@y[3:]/r;j=np.linalg.norm(np.cross(y[:3],y[3:]))**2
    def rhs(t,z):return [z[1],j/z[0]**3-mass(t)*z[0]/(z[0]**2+core(t)[0]**2)**1.5+bg.alpha(t)*z[0]]
    def stop(t,z):return z[0]-2.
    stop.terminal=True;stop.direction=1
    sol=solve_ivp(rhs,(0,horizon),[r,vr],method='Radau',rtol=2e-12,atol=2e-14,
                  max_step=.02,events=stop,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    return sol


def main():
    start=time.perf_counter();checks=[];raw=[];coverage=[];proofs={};configs={}
    states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    scenarios=[(f'core_{s:g}',s,1 if s>.05 else 0,0.,0.) for s in [.05,.0525,.06,.075,.1,.15]]
    scenarios += [('two_expansions',.06,2,0.,0.),('core_mass_force',.06,1,.01,.01)]
    for name,end,legs,loss,I in scenarios:
        B=Budget(8,MASS,MASS,mass_loss=loss)
        shape=ShapeBudget(.05,.05,end,((.05,end),)*legs)
        configs[name]=dict(budget=asdict(B),shape=asdict(shape),forcing_integral=I,all_future=True)
        local=[]
        for i,y in enumerate(states):
            p=certify_profile(y,B,shape,outer_radii=np.geomspace(np.linalg.norm(y[:3])*(1+1e-8),1,128),forcing_integral=I)
            raw.append(dict(scenario=name,id=i,**p));local.append(p)
            if p['certified']:
                check=check_profile_candidate(y,B,shape,p,forcing_integral=I)
                if not check['positive']:raise RuntimeError(f'Arb failure {name} {i}: {check}')
                checks.append(dict(kind='initial',scenario=name,id=i,**check))
        proofs[name]=local
        coverage.append(dict(scenario=name,maximum_scale=end,expansion_legs=legs,
                             states=len(states),certified=sum(p['certified'] for p in local)))
        save('certificates.csv',raw);save('coverage.csv',coverage)
        print('coverage',coverage[-1],flush=True)

    # Deliberately constructed near-barrier example, not prevalence evidence.
    model=StaticPlummer();bg=ConstantTide(1);r=.3;j=.2;b=model.outer_barrier(j)
    vr=np.sqrt(2*(model.effective(b,j)-.001-model.effective(r,j)))
    y=np.array([r,0,0,vr,np.sqrt(j)/r,0]);counter=[];curves=[]
    for name,end,ret in [('fixed',.05,None),('five_percent_expansion',.0525,None),('closed_core_excursion',.0525,.6)]:
        core=make_core(end,start=0,duration=.01,return_start=ret)
        run=integrate_profile(y,lambda t:1,lambda t:0,lambda t:core(t)[0],lambda t:core(t)[1],
                              bg=bg,reference_radius=b,horizon=8,max_step=.01)
        control=radial_control(y,lambda t:1,core,bg)
        stop=min(run['end_time'],control.t[-1]);ts=np.linspace(0,stop,1201)
        rs=np.linalg.norm(run['solution'].sol(ts)[:3],axis=0);rc=control.sol(ts)[0]
        original=certify_profile(y,Budget(8,1,1),ShapeBudget(.05,.05,.05),bg=bg,outer_radii=[b])
        declared=ShapeBudget(.05,.05,end,((.05,end),) if end>.05 else ())
        corrected=certify_profile(y,Budget(8,1,1),declared,bg=bg,outer_radii=[b])
        row=dict(history=name,total_mass=1.,maximum_scale=end,final_scale=core(8)[0],
                 fixed_shape_margin=original['margin'],profile_margin=corrected['margin'],
                 radial_control_exited=bool(len(control.t_events[0])),
                 max_radius_difference=float(np.max(abs(rs-rc))),
                 end_time_difference=abs(run['end_time']-float(control.t[-1])),
                 **{k:v for k,v in run.items() if k!='solution'})
        if row['exited']!=row['radial_control_exited']:raise RuntimeError('Counterexample integrator disagreement')
        counter.append(row)
        fullts=np.linspace(0,run['end_time'],1601);z=run['solution'].sol(fullts)
        for k,t in enumerate(fullts):
            curves.append(dict(history=name,tau=float(t),radius=float(np.linalg.norm(z[:3,k])),
                               scale=core(t)[0],relative_shape_work=float(z[11,k])))
        print('counterexample',row,flush=True)
    save('counterexamples.csv',counter);save('counterexample_trajectories.csv',curves)

    # Diagnose conservatism on states that lose the robust label at s_max=.06.
    lost=[i for i in range(len(states)) if proofs['core_0.05'][i]['certified'] and not proofs['core_0.06'][i]['certified']]
    ordered=sorted(lost,key=lambda i:proofs['core_0.05'][i]['margin'])
    selected=list(dict.fromkeys(ordered[:6]+[ordered[k] for k in np.linspace(6,len(ordered)-1,18,dtype=int)]))
    controls=[];tail_checks=[];independent=[]
    for i in selected:
        for name,core in [('early',make_core(.06)),('late',make_core(.06,start=2.)),
                          ('closed',make_core(.06,return_start=2.))]:
            run=integrate_profile(states[i],lambda t:MASS,lambda t:0,lambda t:core(t)[0],lambda t:core(t)[1],horizon=8)
            end=run['solution'].y[:6,-1];T=run['end_time'];rr=np.linalg.norm(end[:3]);outward=end[:3]@end[3:]>0
            tail=None;outcome='unresolved'
            if run['exited'] and outward and rr>(MASS/LCDM().alpha(T))**(1/3):outcome='escape'
            elif not run['exited']:
                sf=core(T)[0];shape=ShapeBudget(sf,sf,sf)
                tail=certify_profile(end,Budget(0,MASS,MASS),shape,tau=T)
                if tail['certified']:
                    check=check_profile_candidate(end,Budget(0,MASS,MASS),shape,tail,tau=T)
                    if not check['positive']:raise RuntimeError('Tail arithmetic failed')
                    checks.append(dict(kind='tail',scenario=name,id=i,**check));outcome='retained'
                    tail_checks.append(dict(id=i,history=name,tau=T,state=end.tolist(),scale=sf,**tail))
            row=dict(id=i,history=name,outcome=outcome,fixed_initial_margin=proofs['core_0.05'][i]['margin'],
                     profile_initial_margin=proofs['core_0.06'][i]['margin'],
                     **{k:v for k,v in run.items() if k!='solution'})
            controls.append(row)
            if i in selected[:2]:
                control=radial_control(states[i],lambda t:MASS,core,LCDM())
                ts=np.linspace(0,min(T,control.t[-1]),1001)
                rd=float(np.max(abs(np.linalg.norm(run['solution'].sol(ts)[:3],axis=0)-control.sol(ts)[0])))
                agreement=bool(run['exited']==bool(len(control.t_events[0])))
                independent.append(dict(id=i,history=name,exit_agreement=agreement,max_radius_difference=rd,
                                        end_time_difference=abs(T-float(control.t[-1]))))
                if not agreement or rd>2e-6:raise RuntimeError('Independent radial control failed')
        save('lost_label_challenges.csv',controls);save('independent_radial_controls.csv',independent)
        print('lost-label control',i,[x['outcome'] for x in controls[-3:]],flush=True)

    # Actual adversarial work challenges for a selection of positive candidates.
    challenges=[]
    for name,end,legs,loss,I in scenarios:
        if end==.05:continue
        positive=sorted([i for i,p in enumerate(proofs[name]) if p['certified']],key=lambda i:proofs[name][i]['margin'])[:4]
        for i in positive:
            p=proofs[name][i];b=p['outer_radius']
            core=make_core(end,return_start=1. if legs==2 else None,second_start=2. if legs==2 else None)
            def f(t,q,v):
                w=v-np.cross(np.cross(q,v),q)/(b*b)
                return I*np.exp(-t)*np.linalg.norm(q)*w/max(np.linalg.norm(w),1e-300)
            run=integrate_profile(states[i],lambda t:MASS-loss*smooth_step(t,.5,.1)[0],
                                  lambda t:-loss*smooth_step(t,.5,.1)[1],
                                  lambda t:core(t)[0],lambda t:core(t)[1],horizon=4,
                                  boundary=b,reference_radius=b,forcing=f)
            violated=run['exited'] or (p['inner_radius']>0 and run['min_radius']<=p['inner_radius'])
            challenges.append(dict(id=i,scenario=name,violation=bool(violated),inner_radius=p['inner_radius'],
                                   outer_radius=b,**{k:v for k,v in run.items() if k!='solution'}))
            if violated:raise RuntimeError('Profile certificate violation')
        save('positive_challenges.csv',challenges)
        print('positive challenges',name,len(positive),flush=True)

    with (OUT/'ball_validation.jsonl').open('w') as f:
        for item in checks:f.write(json.dumps(item)+'\n')
    (OUT/'terminal_certificates.json').write_text(json.dumps(tail_checks,indent=2)+'\n')
    summary=dict(configs=configs,coverage=coverage,counterexample_initial_state=y.tolist(),
                 counterexample_initial_barrier=model.outer_barrier(j),
                 initial_ball_checks=sum(c['kind']=='initial' for c in checks),
                 terminal_ball_checks=len(tail_checks),lost_label_pool=len(lost),
                 selection_rule='Six smallest frozen-shape margins, then 18 evenly spaced ranks among the remaining lost labels',
                 selected_ids=selected,lost_label_challenges=len(controls),
                 lost_label_outcomes={k:sum(c['outcome']==k for c in controls) for k in ['retained','escape','unresolved']},
                 positive_challenges=len(challenges),violations=sum(c['violation'] for c in challenges),
                 independent_radial_controls=len(independent)+len(counter),
                 max_work_error=max(c['energy_work_error'] for c in controls+counter+challenges),
                 max_relative_work_error=max(c['relative_work_error'] for c in controls+counter+challenges),
                 counterexamples=counter,elapsed_seconds=time.perf_counter()-start,
                 scope='Prescribed smooth spherical profiles; no fitted or self-consistent halo evolution, no interval ODE validation')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    fig=plt.figure(figsize=(12,6),layout='constrained');gs=fig.add_gridspec(2,2,width_ratios=[1.1,1])
    ax=fig.add_subplot(gs[0,0]);sx=fig.add_subplot(gs[1,0]);cx=fig.add_subplot(gs[:,1])
    for name,label in [('fixed','Fixed core'),('five_percent_expansion','5% expansion'),('closed_core_excursion','5% excursion, then return')]:
        series=[z for z in curves if z['history']==name]
        ts=[z['tau'] for z in series]
        ax.plot(ts,[z['radius'] for z in series],label=label)
        sx.plot(ts,[z['scale']/.05 for z in series],label=label)
    ax.axhline(model.outer_barrier(j),ls=':',color='gray',label='Initial outer barrier')
    ax.set(ylabel='Radius / R',xlabel='Time in 1 / HΛ',title='Same mass: internal redistribution changes the outcome')
    ax.legend(fontsize=8);sx.set(xlabel='Time in 1 / HΛ',ylabel='Core scale / initial scale',xlim=(0,1.2))
    plot=coverage[:6];cx.barh(range(len(plot)),[p['certified'] for p in plot],color='#447c94')
    cx.set_yticks(range(len(plot)),[f"{p['maximum_scale']/.05:g} × core scale" for p in plot]);cx.invert_yaxis()
    cx.set(xlim=(0,1024),xlabel='All-future sufficient labels / 1,024 mock states',title='Cumulative shape budgets reduce guaranteed coverage')
    for k,p in enumerate(plot):cx.text(p['certified']+10,k,str(p['certified']),va='center')
    fig.savefig(ROOT/'figures/profile_evolution.png',dpi=180);fig.savefig(ROOT/'figures/profile_evolution.pdf')
    print('summary',json.dumps({k:v for k,v in summary.items() if k not in ['configs','counterexamples']}),flush=True)


if __name__=='__main__':main()
