"""Report the achieved source horizon and the remaining work-budget limit."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt']='cosmolocal-energy-bootstrap-v1'
import matplotlib.pyplot as plt
from flint import arb, ctx
from cosmolocal.cold_shells import _arb_helpers

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/energy_bootstrap'


def main():
    sources=json.loads((OUT/'sources.json').read_text())
    byname={q['name']:q for q in sources}
    source=byname['extended_2.6']
    _,_,low,high=_arb_helpers(); ctx.prec=128
    frequency=[]
    for i in range(1024):
        s=(arb(i)/1024).union(arb(i+1)/1024)
        r=arb('.35')+arb('.1')*s
        frequency.append(((arb('.5')+arb('.5')*s)/r**3-4).sqrt())
    wmin=min(low(w) for w in frequency); wmax=max(high(w) for w in frequency)
    period_upper=float(high(2*arb.pi()/wmin)); period_lower=float(low(2*arb.pi()/wmax))
    def mask(path):
        with path.open() as f: return np.array([q['certified']=='True' for q in csv.DictReader(f)])
    oldpath=ROOT/'results/classical_comparison/main_1_r2048_p128_states.csv'
    old,new=mask(oldpath),mask(OUT/'matched_1_r2048_states.csv')
    assert np.all(~old|new)
    a,b=mask(OUT/'main_2.4_r2048_states.csv'),mask(OUT/'extended_2.6_r2048_states.csv')
    assert np.all(~b|a)
    prior=json.loads((ROOT/'results/warm_volterra/interval_runs.json').read_text())
    prior1=next(q for q in prior if q['name']=='main_1')
    prior25=next(q for q in prior if q['name']=='same_horizon_.25')
    summary=dict(certified_physical_source_horizon=2.6, guaranteed_outer_support=[.25,.75],
        cold_linear_period_range=[period_lower,period_upper],
        horizon_exceeds_all_cold_linear_periods=bool(period_upper<2.4),
        note='These are cold small-amplitude reference periods; the warm source need not be periodic.',
        matched_T1=dict(prior_classical_count=int(old.sum()),new_classical_count=int(new.sum()),
            lost_count=int(np.sum(old & ~new)),prior_work_upper=prior1['work_upper'],new_work_upper=byname['matched_1']['work_upper']),
        short_time_adverse_comparison=dict(horizon=.25,prior_work_upper=prior25['work_upper'],new_work_upper=byname['matched_.25']['work_upper'],
            conclusion='The new constant endpoint-moment budget is worse at this short horizon.'),
        T24_certified_count=int(a.sum()),T26_certified_count=int(b.sum()),
        T26_source_outward_margin=source['outward_margin_lower'],
        rejected_horizon=2.7,conditional_cap_lower=source['strict_horizon_cap_lower'],
        verified_tests=141,audit_checks=json.loads((OUT/'audit.json').read_text())['checks'])
    (OUT/'analysis.json').write_text(json.dumps(summary,indent=2)+'\n')
    z=np.genfromtxt(OUT/'affine_fine_timeseries.csv',delimiter=',',names=True)
    fig,ax=plt.subplots(1,3,figsize=(13,4.1),layout='constrained')
    ax[0].barh(['Previous source proof','Energy bootstrap'],[1.,2.6],color=['#8392a5','#177d68'],height=.48)
    ax[0].axvline(period_upper,color='#7b458a',linestyle='--',label='Largest cold reference period')
    ax[0].set(xlabel='Certified time horizon',xlim=(0,2.9),title='Same nonzero velocity widths')
    ax[0].legend(fontsize=8,loc='lower right')
    tt=np.linspace(0,2.7,301)
    cap=(tt*source['absolute_current_rate_upper']+source['inverse_radius_change_upper'])/2
    ax[1].plot(tt,cap,label='Conditional two-sided work cap',color='#177d68')
    ax[1].axhline(source['outward_initial_gap_lower'],color='#aa5a3d',linestyle='--',label='Outward initial barrier gap')
    work=np.r_[0.,np.cumsum(np.diff(z['time'])*(z['gross_plus'][:-1]+z['gross_plus'][1:])/2)]
    ax[1].plot(z['time'],work,color='#416aa3',label='Numerical gross outward work')
    ax[1].axvspan(2.6,2.7,color='gray',alpha=.10)
    ax[1].scatter([2.6],[source['work_upper']],color='#177d68',zorder=5)
    ax[1].set(xlabel='Time',ylabel='Work / relative energy',title='First-exit test through T = 2.6')
    ax[1].legend(fontsize=7.7,loc='upper left')
    Q=np.linspace(0,source['weighted_displacement_norm_upper'],300)
    K=source['excitation_upper']+source['angular_linear_norm_upper']*Q-Q*Q/2
    ax[2].fill_between(Q,np.maximum(K,0)*1e5,color='#177d68',alpha=.18)
    ax[2].plot(Q,np.maximum(K,0)*1e5,color='#177d68',label='Allowed energy region')
    scatter=ax[2].scatter(z['Q'],z['kinetic']*1e5,c=z['time'],s=8,cmap='viridis',label='Numerical source')
    fig.colorbar(scatter,ax=ax[2],label='Time',shrink=.75)
    ax[2].set(xlabel='Weighted inverse-radius norm Q',ylabel='Radial kinetic energy × 10⁵',title='Coupled kinetic and displacement budgets')
    ax[2].legend(fontsize=8)
    for a in ax: a.grid(alpha=.2)
    for suffix in ('png','svg'):
        path=ROOT/f'figures/energy_bootstrap.{suffix}'
        fig.savefig(path,dpi=180,metadata={'Date':None} if suffix=='svg' else None)
        if suffix=='svg': path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
    plt.close(fig)
    inputs=['sources.json','matched_1_r2048_states.csv','main_2.4_r2048_states.csv',
        'extended_2.6_r2048_states.csv','affine_fine_timeseries.csv','audit.json']
    external=['results/classical_comparison/main_1_r2048_p128_states.csv','results/warm_volterra/interval_runs.json']
    receipt=dict(source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in
            ['scripts/analyze_energy_bootstrap.py','src/cosmolocal/cold_shells.py']},
        input_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in inputs},
        previous_input_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in external},
        output_sha256={'analysis.json':hashlib.sha256((OUT/'analysis.json').read_bytes()).hexdigest()},
        figure_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in ['figures/energy_bootstrap.png','figures/energy_bootstrap.svg']})
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__': main()
