"""Apply the amplitude proof to the FULL boosted Newtonian companion force.

No quadrupole approximation is used in the integrations or force envelope.
Companion paths are prescribed; no claim of a self-consistent binary/GR model.
"""
from pathlib import Path
import sys,csv,json,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
if (ROOT/'tmp/validation').exists():sys.path.insert(0,str(ROOT/'tmp/validation'))
from cosmolocal.robust import Budget,certify,integrate_forced
from cosmolocal.validated import check_candidate
from cosmolocal.model import LCDM
from run_uncertainty import MASS,SCALE,stressed_state,csvsave as unused

OUT=ROOT/'results/companion';OUT.mkdir(parents=True,exist_ok=True)
CONFIGS={
    'isolated':dict(mu=0,d=10,T=1),
    'far_equal':dict(mu=1,d=10,T=1),
    'near_equal':dict(mu=1,d=3,T=1),
    'near_massive':dict(mu=10,d=5,T=1),
    'near_equal_long':dict(mu=1,d=3,T=5),
    'uncertain_equal':dict(mu=1,d=3,T=1,error=True),
}


def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def budget(y,c):
    uncertain=c.get('error',False)
    return Budget(c['T'],MASS*(.9 if uncertain else 1),MASS*(1.1 if uncertain else 1),
                  position_error=.01*np.linalg.norm(y[:3]) if uncertain else 0,
                  velocity_error=.01*np.linalg.norm(y[3:]) if uncertain else 0)


def bound_function(c,kind):
    mu,d=c['mu'],c['d']
    return (lambda b:2*mu/(d-b)**3) if kind=='hessian' else (lambda b:mu*(2*d-b)/(d*d*(d-b)**2))


def companion_force(q,R,mu):
    separation=R-q
    return mu*(separation/np.linalg.norm(separation)**3-R/np.linalg.norm(R)**3)


def main():
    start=time.perf_counter();states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    K=np.zeros((3,3));rows=[];summaries=[];lookup={};validation=[]
    methods=[('hessian_Lz','hessian',False),('hessian_fullL','hessian',True),('sharp_fullL','sharp',True)]
    for name,c in CONFIGS.items():
        counts={method:0 for method,_,_ in methods}
        for i,y in enumerate(states):
            B=budget(y,c);rhi=np.linalg.norm(y[:3])+B.position_error
            spheres=np.geomspace(rhi*(1+1e-8),1,128)
            for method,kind,full in methods:
                proof=certify(y,SCALE,K,B,outer_radii=spheres,route='amplitude',
                              full_angular=full,forcing_bound=bound_function(c,kind))
                lookup[(name,i,method)]=proof;counts[method]+=proof['certified']
                rows.append(dict(scenario=name,id=i,method=method,**proof))
                if proof['certified']:
                    ball=check_candidate(y,SCALE,K,B,proof,
                                         companion=dict(mass=c['mu'],distance_lower=c['d'],kind=kind))
                    validation.append(dict(scenario=name,id=i,method=method,**ball))
        summaries.append(dict(scenario=name,states=len(states),**counts))
        print('companion coverage',summaries[-1],flush=True)
    save('certificates.csv',rows);save('coverage.csv',summaries)
    with (OUT/'ball_validation.jsonl').open('w') as f:
        for v in validation:f.write(json.dumps(v)+'\n')
    challenges=[];bg=LCDM()
    for name,c in CONFIGS.items():
        for motion in (['comoving'] if c['mu']==0 else ['comoving','flyby']):
            for i in np.linspace(0,len(states)-1,64,dtype=int):
                B=budget(states[i],c);y=stressed_state(states[i],B)
                # Every selected trajectory has |R(t)|>=d, which is the only
                # companion-motion information needed by the amplitude proof.
                if motion=='comoving':
                    position=lambda t:np.array([0.,0.,c['d']*bg.scale_factor(t)])
                else:
                    position=lambda t:np.array([c['d'],c['d']*(t/c['T']-.5),0.])
                forcing=lambda t,q,v:companion_force(q,position(t),c['mu'])
                run=integrate_forced(y,SCALE,K,lambda t:B.mass_initial_min,lambda t:0,
                                     forcing,horizon=B.horizon,max_step=.025)
                proof=lookup[(name,int(i),'sharp_fullL')]
                satisfied=(not proof['certified'] or (not run['exited'] and
                           run['max_radius']<proof['outer_radius']+1e-7 and
                           run['min_radius']>proof['inner_radius']-1e-7))
                challenges.append(dict(scenario=name,id=int(i),motion=motion,certified=proof['certified'],
                                       satisfied=bool(satisfied),**{k:v for k,v in run.items() if k!='solution'}))
                if not satisfied:raise RuntimeError(f'Companion challenge violated certificate: {challenges[-1]}')
            save('challenges.csv',challenges)
            print('companion integrated',name,motion,flush=True)
    result=dict(date='2026-11-06',configs=CONFIGS,coverage=summaries,retention_radius=1,
                physics='Full point-companion differential acceleration in an accelerated host-centred frame; prescribed paths',
                scope='No quadrupole expansion; no fitted observations or self-consistent halo deformation',
                positive_candidates=len(validation),ball_validated=sum(v['positive'] for v in validation),
                challenges=len(challenges),violations=sum(not r['satisfied'] for r in challenges),
                max_work_error=max(r['energy_work_error'] for r in challenges),
                seconds=time.perf_counter()-start)
    (OUT/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
