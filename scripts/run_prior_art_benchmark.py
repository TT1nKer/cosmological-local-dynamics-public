"""Audit static equivalence and challenge an instantaneous frozen-tide label.

Implements the effective-potential method of Stuecker et al. (2023), section
2.3 and Appendix A, for this project's Plummer potential. It does not execute
the authors' self-consistent NFW stripping software or compare its runtime.
"""
from pathlib import Path
import sys,csv,json,time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.static import StaticPlummer,joint_static_value
from cosmolocal.model import LCDM
from cosmolocal.robust import Budget,History,certify,integrate_driven
from run_uncertainty import MASS,SCALE

OUT=ROOT/'results/prior_art';OUT.mkdir(exist_ok=True,parents=True)


def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)


def label_overlap(rows,challenges):
    """Compare identities as well as totals; accept stored CSV or native rows."""
    positive=lambda x:x is True or x=='True'
    frozen={int(r['id']) for r in rows if r['scenario']=='initial_frozen' and positive(r['bound'])}
    late={int(r['id']) for r in rows if r['scenario']=='de_sitter' and positive(r['bound'])}
    labels={int(r['id']):r['label'] for r in challenges}
    retained={i for i in frozen if labels.get(i,'retained')=='retained'}
    return dict(initial_frozen_bound=len(frozen),initial_robust_within_frozen=len(frozen)-len(labels),
        known_evolving_retained=len(retained),fixed_de_sitter_retained=len(late),
        fixed_de_sitter_only=sorted(late-retained),evolving_only=sorted(retained-late),
        other_initial_states_not_dynamically_classified=len(rows)//2-len(frozen),
        scope='Known evolving labels cover the initially frozen-bound subset. Equal aggregate counts do not imply equal membership or a complete evolving population classification.')


def evolving_challenge(y,method='DOP853',rtol=2e-11,atol=2e-13):
    bg=LCDM();zero=lambda t:np.zeros((3,3))
    history=History(lambda t:MASS,lambda t:0,zero,zero)
    run=integrate_driven(y,SCALE,history,bg,horizon=12,boundary=2,
                        method=method,rtol=rtol,atol=atol,max_step=.04)
    end=run['solution'].y[:6,-1];t=run['end_time'];r=np.linalg.norm(end[:3]);vr=end[:3]@end[3:]/r
    # At r>(M/alpha(t))^(1/3) with outward motion, the radial acceleration
    # remains positive. Monotone alpha and centrifugal support ensure escape.
    escape=bool(r>(MASS/bg.alpha(t))**(1/3) and vr>0)
    p=certify(end,SCALE,np.zeros((3,3)),Budget(1,MASS,MASS),bg=bg,tau=t,
              full_angular=True,route='coupled_barrier',all_future=True,
              force_integral=lambda b:np.zeros_like(b))
    if escape and p['certified']:raise RuntimeError('Conflicting tail conclusions')
    label='escape' if escape else 'retained' if p['certified'] else 'unresolved'
    return dict(label=label,end_time=t,end_radius=float(r),end_radial_velocity=float(vr),
                future_margin=p['margin'],energy_work_error=run['energy_work_error'],
                min_radius=run['min_radius'],max_radius=run['max_radius'])


def main():
    start=time.perf_counter();states=np.loadtxt(ROOT/'results/uncertainty/mock_states.csv',delimiter=',',skiprows=1)
    bg=LCDM();rows=[];summaries=[];challenges=[];max_identity=0
    for name,alpha in [('initial_frozen',bg.alpha(0)),('de_sitter',1.)]:
        p=StaticPlummer(MASS,SCALE,float(alpha));local=[]
        for i,y in enumerate(states):
            c=p.classify(y);r=c['radius'];rt=p.tidal_radius
            grid=np.geomspace(r*(1+1e-8),rt,128) if r<rt else np.array([])
            grid_bound=bool(len(grid) and np.min(joint_static_value(y,grid,p)) < -1e-10)
            if c['barrier_radius'] is None or not c['inner_component']:
                optimized=False
            else:
                G=float(joint_static_value(y,c['barrier_radius'],p))
                max_identity=max(max_identity,abs(G+c['barrier_gap']))
                optimized=G < -1e-10
            roots=p.turning_radii_polynomial(c['energy'],c['j'])
            root_bound=len(roots)==3 and r<roots[1]*(1+1e-10)
            local.append(dict(scenario=name,id=i,**c,grid_bound=grid_bound,
                              optimized_joint=optimized,polynomial_bound=root_bound,turning_roots=len(roots)))
            if optimized!=c['bound'] or root_bound!=c['bound'] or (grid_bound and not c['bound']):
                raise RuntimeError(f'Static reference disagreement: {local[-1]}')
            if name=='initial_frozen' and c['bound']:
                robust=certify(y,SCALE,np.zeros((3,3)),Budget(1,MASS,MASS),bg=bg,
                    full_angular=True,route='coupled_barrier',all_future=True,
                    force_integral=lambda b:np.zeros_like(b))
                if not robust['certified']:
                    a=evolving_challenge(y)
                    b=evolving_challenge(y,'Radau',rtol=2e-12,atol=2e-14)
                    if a['label']!=b['label']:raise RuntimeError('Integrator classification disagreement')
                    challenges.append(dict(id=i,frozen_margin=c['barrier_gap'],initial_robust_margin=robust['margin'],
                        **a,audit_label=b['label'],audit_work_error=b['energy_work_error'],
                        end_time_difference=abs(a['end_time']-b['end_time']),
                        min_radius_difference=abs(a['min_radius']-b['min_radius']),
                        max_radius_difference=abs(a['max_radius']-b['max_radius'])))
        rows.extend(local)
        summaries.append(dict(scenario=name,alpha=float(alpha),states=len(states),
            energy_only=sum(r['energy_only'] for r in local),classical_bound=sum(r['bound'] for r in local),
            optimized_joint=sum(r['optimized_joint'] for r in local),grid_joint=sum(r['grid_bound'] for r in local),
            independent_polynomial=sum(r['polynomial_bound'] for r in local),disagreements=0))
        print(summaries[-1],flush=True)
    save('static_classifications.csv',rows);save('static_summary.csv',summaries)
    save('evolving_challenges.csv',challenges)
    summary=dict(date='2026-11-06',mass=MASS,scale=SCALE,static=summaries,
        max_algebraic_identity_error=max_identity,challenged_states=len(challenges),
        integrations=2*len(challenges),outcomes={k:sum(r['label']==k for r in challenges) for k in ['escape','retained','unresolved']},
        integrator_disagreements=0,max_work_error=max(r['energy_work_error'] for r in challenges),
        max_audit_work_error=max(r['audit_work_error'] for r in challenges),
        max_exit_time_difference=max((r['end_time_difference'] for r in challenges if r['label']=='escape'),default=0),
        static_final_overlap=label_overlap(rows,challenges),
        seconds=time.perf_counter()-start,
        interpretation='Static G is algebraically the classical barrier. Frozen labels are exact only for the frozen model; their evolving failures are not errors in the published static method.')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.1),layout='constrained')
    methods=['energy_only','classical_bound','optimized_joint'];labels=['Energy only','Classical E + L','Joint G (optimized)']
    xx=np.arange(2);width=.25
    for j,(key,label) in enumerate(zip(methods,labels)):
        counts=[s[key] for s in summaries]
        bars=axes[0].bar(xx+(j-1)*width,counts,width,label=label)
        axes[0].bar_label(bars,padding=2,fontsize=8)
    axes[0].set(xticks=xx,xticklabels=['Frozen initial tide','Fixed de Sitter tide'],ylim=(0,1100),ylabel='Retained mock states / 1024',title='Static limit: no advantage over the classical method')
    axes[0].legend(loc='lower left',fontsize=8)
    colors={'escape':'#c64f3b','retained':'#257e70','unresolved':'#8b8b8b'}
    for key in colors:
        selected=[r for r in challenges if r['label']==key]
        if selected:axes[1].scatter([r['frozen_margin'] for r in selected],[r['initial_robust_margin'] for r in selected],label=f'{key.capitalize()}: {len(selected)}',color=colors[key],s=28)
    axes[1].axhline(0,color='black',lw=.7)
    axes[1].set(xlabel='Positive frozen-model energy margin',ylabel='Initial all-future sufficient margin',title='Evolving-background challenges')
    axes[1].legend(fontsize=8)
    fig.savefig(ROOT/'figures/prior_art_benchmark.png',dpi=180)
    fig.savefig(ROOT/'figures/prior_art_benchmark.pdf')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
