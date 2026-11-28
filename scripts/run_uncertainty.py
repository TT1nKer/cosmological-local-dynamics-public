"""Third-cycle experiments: driven tides, correlated mass bounds, mock coverage.

No observed halo population is inferred. All errors are specified stress-test
budgets, not measured astrophysical uncertainties. Uses no network resources.
"""
from pathlib import Path
import sys,json,csv,time
from dataclasses import asdict
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.robust import (Budget,History,certify,sample_plummer_shell,
                              integrate_driven,integrate_forced,pumping_tensor)
from cosmolocal.extended import SphericalPotential
from cosmolocal.model import LCDM

OUT=ROOT/'results/uncertainty';OUT.mkdir(parents=True,exist_ok=True)
SCALE=.05
MASS=SphericalPotential('plummer',SCALE).matched_enclosed(.49).mass
K0=np.diag([-.015,-.015,.03])
SEED=20261107
SCENARIOS={
 'ideal':{},
 'growth50':dict(upper=1.5),
 'loss5':dict(loss=.05),
 'loss10':dict(loss=.1),
 'state1pct':dict(dq=.01,dv=.01),
 'mass10pct':dict(lower=.9,upper=1.1),
 'slow_tide':dict(epsilon=.03,omega=.5),
 'fast_tide':dict(epsilon=.03,omega=10),
 'combined_small':dict(lower=.95,upper=1.1,loss=.02,dq=.005,dv=.005,epsilon=.01,omega=1),
 'combined_moderate':dict(lower=.9,upper=1.3,loss=.05,dq=.01,dv=.02,epsilon=.03,omega=2),
 'combined_long':dict(lower=.9,upper=1.3,loss=.05,dq=.01,dv=.02,epsilon=.03,omega=2,T=5),
}
ROUTES={'separate':('separate',False),'variation_sphere':('variation',False),
        'variation_annulus':('variation',True),'amplitude_sphere':('amplitude',False),
        'amplitude_annulus':('amplitude',True)}


def csvsave(name,rows):
    with (OUT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def budget_for(y,scenario):
    d=SCENARIOS[scenario];T=d.get('T',1);eps=d.get('epsilon',0)
    return Budget(T,MASS*d.get('lower',1),MASS*d.get('upper',1),MASS*d.get('loss',0),
                  np.linalg.norm(y[:3])*d.get('dq',0),np.linalg.norm(y[3:])*d.get('dv',0),
                  eps,2*eps*d.get('omega',0)*T)


def evaluate(y,scenario,route,grid=128):
    B=budget_for(y,scenario);rhi=np.linalg.norm(y[:3])+B.position_error
    spheres=np.geomspace(rhi*(1+1e-8),1,grid)
    actual,annulus=ROUTES[route]
    return certify(y,SCALE,K0,B,route=actual,annulus=annulus,outer_radii=spheres)


def coverage(states):
    rows=[];summaries=[];lookup={}
    for scenario in SCENARIOS:
        counts={route:0 for route in ROUTES};union=0
        started=time.perf_counter()
        for i,y in enumerate(states):
            local=[]
            for route in ROUTES:
                c=evaluate(y,scenario,route);lookup[(scenario,i,route)]=c
                counts[route]+=c['certified'];local.append(c['certified'])
                rows.append(dict(scenario=scenario,id=i,method=route,**c))
            union+=any(local)
        summaries.append(dict(scenario=scenario,states=len(states),**counts,union=union,
                              seconds=time.perf_counter()-started))
        print('coverage',summaries[-1],flush=True)
        csvsave('coverage_summary.csv',summaries)
    csvsave('certificates.csv',rows)
    return summaries,lookup


def stressed_state(y,B):
    # Deterministic perturbation to raise speed and radius. It lies on the
    # surface of each uncertainty ball; it is not asserted globally worst-case.
    q=y[:3];v=y[3:]
    return np.r_[q*(1+B.position_error/np.linalg.norm(q)),
                 v*(1+B.velocity_error/np.linalg.norm(v))]


def mass_history(B,scenario):
    gain=(B.mass_upper-B.mass_initial_min) if scenario=='growth50' else 0
    loss=B.mass_loss;time_scale=.08
    return (lambda t:B.mass_initial_min-loss*(1-np.exp(-t/time_scale))+gain*(1-np.exp(-t/.3)),
            lambda t:-loss/time_scale*np.exp(-t/time_scale)+gain/.3*np.exp(-t/.3))


def rotating_history(B,scenario,idx):
    rng=np.random.default_rng(SEED+idx);A=rng.normal(size=(3,3));Q,_=np.linalg.qr(A)
    base=Q@np.diag([1,-1,0])@Q.T
    omega=SCENARIOS[scenario].get('omega',0)
    G=np.array([[0,-1,0],[1,0,0],[0,0,0]])
    def rotation(t):
        c,s=np.cos(omega*t),np.sin(omega*t)
        return np.array([[c,-s,0],[s,c,0],[0,0,1.]])
    def delta(t):
        R=rotation(t);return B.tide_amplitude*R@base@R.T
    def derivative(t):
        D=delta(t);return omega*(G@D-D@G)
    mass,prime=mass_history(B,scenario)
    return History(mass,prime,lambda t:K0+delta(t),derivative)


def verify_prediction(run,c):
    if not c['certified']:return True
    return bool(not run['exited'] and run['min_radius']>=c['inner_radius']-1e-7
                and run['max_radius']<=c['outer_radius']+1e-7)


def challenge(states,lookup):
    rows=[]
    schedule={'ideal':64,'growth50':64,'loss10':64,'fast_tide':128,
              'combined_moderate':256,'combined_long':64}
    for scenario,n in schedule.items():
        ids=np.linspace(0,len(states)-1,n,dtype=int)
        for i in ids:
            B=budget_for(states[i],scenario);y=stressed_state(states[i],B)
            H=rotating_history(B,scenario,int(i))
            run=integrate_driven(y,SCALE,H,horizon=B.horizon,max_step=.025)
            certs=[lookup[(scenario,int(i),route)] for route in ROUTES]
            union=any(c['certified'] for c in certs)
            valid=all(verify_prediction(run,c) for c in certs)
            row=dict(scenario=scenario,id=int(i),mode='rotating',certified=union,
                     all_predictions_satisfied=valid,**{k:v for k,v in run.items() if k!='solution'})
            rows.append(row)
            if not valid:raise RuntimeError(f'Certificate counterexample or numerical failure: {row}')
        csvsave('rotating_challenges.csv',rows)
        print('rotating',scenario,Counter(r['exited'] for r in rows if r['scenario']==scenario),flush=True)
    return rows


def pumping_challenge(states,lookup):
    rows=[]
    for scenario in ['fast_tide','combined_moderate','combined_long']:
        # Includes the smallest positive amplitude margins to challenge the
        # certificate near its decision boundary, plus an evenly spaced subset.
        certified=sorted((max(lookup[(scenario,i,r)]['margin'] for r in ['amplitude_sphere','amplitude_annulus']),i)
                          for i in range(len(states))
                          if any(lookup[(scenario,i,r)]['certified'] for r in ['amplitude_sphere','amplitude_annulus']))
        ids=sorted(set([i for _,i in certified[:16]]+list(np.linspace(0,len(states)-1,64,dtype=int))))
        for i in ids:
            B=budget_for(states[i],scenario);y=stressed_state(states[i],B)
            mass,prime=mass_history(B,scenario)
            force=lambda t,q,v:pumping_tensor(q,v,B.tide_amplitude)
            run=integrate_forced(y,SCALE,K0,mass,prime,force,horizon=B.horizon,max_step=.025)
            certs=[lookup[(scenario,int(i),r)] for r in ['amplitude_sphere','amplitude_annulus']]
            valid=all(verify_prediction(run,c) for c in certs)
            rows.append(dict(scenario=scenario,id=int(i),mode='energy_pumping',
                             certified=any(c['certified'] for c in certs),
                             all_predictions_satisfied=valid,
                             **{k:v for k,v in run.items() if k!='solution'}))
            if not valid:raise RuntimeError(f'Pumping counterexample or numerical failure: {rows[-1]}')
        csvsave('pumping_challenges.csv',rows)
        print('pumping',scenario,Counter(r['exited'] for r in rows if r['scenario']==scenario),flush=True)
    return rows


def audit(states,lookup,rotating):
    # A denser sphere/annulus search tests search coverage; it is distinct from
    # improving ODE accuracy. Every chosen sphere is individually sufficient.
    search=[]
    for scenario in ['loss10','combined_moderate','combined_long']:
        for route in ['variation_annulus','amplitude_annulus']:
            ordered=sorted((abs(lookup[(scenario,i,route)]['margin']),i) for i in range(len(states)))
            for _,i in ordered[:8]:
                y=states[i];B=budget_for(y,scenario)
                r=np.linalg.norm(y[:3]);a=np.r_[0,np.geomspace(SCALE*.001,(r-B.position_error)*(1-1e-8),256)]
                b=np.geomspace((r+B.position_error)*(1+1e-8),1,512)
                c=certify(y,SCALE,K0,B,route=ROUTES[route][0],outer_radii=b,inner_radii=a)
                old=lookup[(scenario,i,route)]
                search.append(dict(scenario=scenario,id=i,method=route,old_label=old['certified'],
                                   dense_label=c['certified'],old_margin=old['margin'],dense_margin=c['margin']))
    csvsave('search_audit.csv',search)
    numerical=[]
    # Eighteen evenly spaced completed/exit checks with an independent method.
    for idx in np.linspace(0,len(rotating)-1,18,dtype=int):
        old=rotating[idx];i=old['id'];scenario=old['scenario'];B=budget_for(states[i],scenario)
        H=rotating_history(B,scenario,i);y=stressed_state(states[i],B)
        run=integrate_driven(y,SCALE,H,horizon=B.horizon,method='Radau',
                            rtol=2e-11,atol=2e-13,max_step=.015)
        numerical.append(dict(scenario=scenario,id=i,baseline_exited=old['exited'],
                              radau_exited=run['exited'],max_radius_difference=abs(old['max_radius']-run['max_radius']),
                              exit_time_difference=abs(old['end_time']-run['end_time']),
                              work_error=run['energy_work_error']))
    csvsave('integrator_audit.csv',numerical)
    return search,numerical


def figures(summaries):
    selected=['ideal','growth50','loss5','loss10','mass10pct','fast_tide','combined_moderate','combined_long']
    rows=[next(r for r in summaries if r['scenario']==s) for s in selected]
    methods=['separate','variation_sphere','variation_annulus','amplitude_annulus']
    labels=['Separate energy bounds','Relative energy / sphere','Relative energy / annulus','Forcing amplitude / annulus']
    fig,ax=plt.subplots(figsize=(11,5),layout='constrained')
    for j,(method,label) in enumerate(zip(methods,labels)):
        ax.bar(np.arange(len(rows))+(j-1.5)*.2,[100*r[method]/r['states'] for r in rows],width=.19,label=label)
    ax.set_xticks(range(len(rows)),['Ideal','50% growth','5% loss','10% loss','10% mass\nuncertainty','Fast tide','Combined\nT = 1','Combined\nT = 5'])
    ax.set_ylabel('Certified fraction of the specified mock sample (%)')
    ax.set_ylim(0,100);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
    ax.set_title('Uncertainty costs coverage; correlated bounds recover some of it\n1024 conditional Plummer samples; no astrophysical calibration')
    ax.legend(ncols=2,fontsize=9,loc='upper right')
    fig.savefig(ROOT/'figures/uncertainty_coverage.png',dpi=180);plt.close(fig)


def main():
    start=time.perf_counter();states=sample_plummer_shell(1024,scale=SCALE,mass=MASS,seed=SEED)
    np.savetxt(OUT/'mock_states.csv',states,delimiter=',',header='qx,qy,qz,vx,vy,vz',comments='')
    summaries,lookup=coverage(states)
    rotating=challenge(states,lookup)
    pumping=pumping_challenge(states,lookup)
    search,numerical=audit(states,lookup,rotating)
    figures(summaries)
    result=dict(date='2026-11-06',seed=SEED,states=1024,scale=SCALE,mass=MASS,nominal_tensor=K0.tolist(),
                radial_selection=[.25,.8],retention_boundary=1,scenarios=SCENARIOS,
                population='Conditional isolated Plummer DF, nonequilibrium after adding tides and cosmological acceleration',
                uncertainty_interpretation='Specified stress-test budgets, not empirical errors',
                coverage=summaries,rotating_challenges=len(rotating),pumping_challenges=len(pumping),
                certificate_violations=sum(not r['all_predictions_satisfied'] for r in rotating+pumping),
                max_work_error=max(r['energy_work_error'] for r in rotating+pumping),
                max_torque_error=max(r['torque_error'] for r in rotating+pumping),
                dense_search_label_gains=sum(not r['old_label'] and r['dense_label'] for r in search),
                dense_search_label_losses=sum(r['old_label'] and not r['dense_label'] for r in search),
                independent_integrations=len(numerical),independent_exit_disagreements=sum(r['baseline_exited']!=r['radau_exited'] for r in numerical),
                seconds=time.perf_counter()-start)
    (OUT/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
