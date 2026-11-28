from pathlib import Path
import csv,hashlib,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/warm_volterra'

def load_csv(name):
    with (OUT/name).open() as f:rows=list(csv.DictReader(f))
    return {k:np.array([float(r[k]) for r in rows]) for k in rows[0]}

def kernel_obstruction(cdf_lipschitz):
    from flint import arb,ctx
    from cosmolocal.cold_shells import _arb_helpers
    old=ctx.prec;ctx.prec=192
    _,exact,low,high=_arb_helpers()
    try:
        r,m,a=map(arb,('.4','.75','1'))
        L=exact(cdf_lipschitz); B=L/r**2
        physical=m/r**3-4*a; omega2=physical+B;omega=omega2.sqrt()
        def gap(x):
            z=arb.pi()*x/(2*omega)
            return B*z.cosh()/z.sinh()-(x*x+omega2)
        left,right=arb('.001'),arb('20')
        assert gap(left)>0 and gap(right)<0
        for _ in range(100):
            mid=(left+right)/2
            if gap(mid)>0:left=mid
            elif gap(mid)<0:right=mid
            else:break
        return dict(reference_radius=.4,reference_mass=.75,cdf_lipschitz=cdf_lipschitz,
            physical_frequency_squared=float(physical),artificial_frequency_squared=float(omega2),
            positive_pole_lower=float(low(left)),positive_pole_upper=float(high(right)),
            interpretation='Growth obstruction of an absolute-kernel comparison, not a physical instability rate.')
    finally:ctx.prec=old


def main():
    runs=json.loads((OUT/'interval_runs.json').read_text())
    proof=next(q for q in runs if q['name']=='main_1')
    prior=json.loads((ROOT/'results/warm_shell_enclosure/interval_runs.json').read_text())
    old=next(q for q in prior if q['name']=='main_128')
    matched=next(q for q in runs if q['name']=='same_horizon_.25')
    controls=json.loads((OUT/'flux_controls.json').read_text())
    fine=next(q for q in controls if q['name']=='fine')['reconstructed_work']
    analysis=dict(absolute_kernel_obstruction=[kernel_obstruction(5.),kernel_obstruction(proof['cold_mass_lipschitz'])],
        main_horizon_gain=float(proof['horizon'])/float(old['horizon']),
        main_count=proof['certified_count'],main_work_upper=proof['work_upper'],
        matched_horizon=dict(horizon=.25,old_count=old['certified_count'],new_count=matched['certified_count'],
            old_work=old['work_upper'],new_work=matched['work_upper']),
        reconstructed_net_reduction=1-fine['net_positive']/fine['gross_positive'],
        remaining_gap='No full-period support proof or verified continuum error for reconstructed current.',
        statement='The current-reconstruction values are numerical controls, not certificate inputs.')
    (OUT/'analysis.json').write_text(json.dumps(analysis,indent=2)+'\n')
    num=load_csv('fine_timeseries.csv');flux=load_csv('flux_fine.csv')
    fig,ax=plt.subplots(2,2,figsize=(11,7.5),layout='constrained')
    t=np.arange(1,proof['time_cells']+1)/proof['time_cells']
    ax[0,0].semilogy(t,proof['radius_error_by_time_cell'],label='Verified continuum envelope')
    ax[0,0].semilogy(num['time'][1:],num['max_radius_difference'][1:],label='Particle control (sampled)')
    ax[0,0].axvline(.25,color='0.5',ls=':',label='Earlier demonstrated horizon')
    ax[0,0].set(title='A. Same nonzero velocity widths',xlabel='Dimensionless time',ylabel='Radius error from cold reference')
    ax[0,0].legend(fontsize=8)
    net=cumulative_trapezoid(flux['net_positive'],flux['time'],initial=0)
    gross=cumulative_trapezoid(flux['gross_positive'],flux['time'],initial=0)
    ax[0,1].plot(flux['time'],gross,label='Reconstructed gross work')
    ax[0,1].plot(flux['time'],net,label='Reconstructed net work')
    selected=[next(q for q in runs if q['name']==n) for n in ['same_horizon_.25','horizon_.5','horizon_.75','main_1']]
    ax[0,1].plot([float(q['horizon']) for q in selected],[q['work_upper'] for q in selected],'o--',label='Verified upper bounds')
    ax[0,1].set(title='B. Work bounds and numerical controls',xlabel='Dimensionless time',ylabel='Cumulative weighted current')
    ax[0,1].legend(fontsize=8)
    ax[1,0].plot(flux['time'],flux['gross_positive'],label='Gross outward current')
    ax[1,0].plot(flux['time'],flux['net_positive'],label='Positive part of net current')
    ax[1,0].set(title='C. Cancellation helps modestly in this case',xlabel='Dimensionless time',ylabel='Reconstructed weighted current')
    ax[1,0].legend(fontsize=8)
    ax[1,1].plot([float(q['horizon']) for q in selected],[q['certified_count'] for q in selected],'o-',label='New enclosure')
    ax[1,1].scatter([.25],[old['certified_count']],marker='x',s=70,label='Earlier enclosure')
    ax[1,1].set(title='D. Finite-time tracer certificates',xlabel='Dimensionless time',ylabel='Certified states / 2907',ylim=(1200,1340))
    ax[1,1].legend(fontsize=8)
    for a in ax.ravel():a.grid(alpha=.2)
    fig.suptitle('Fixed-width warm source: verified to T = 1; full-period test still fails',fontsize=13)
    paths=[]
    for ext in ('png','svg'):
        p=ROOT/'figures'/('warm_volterra.'+ext);fig.savefig(p,dpi=160);paths.append(p)
    inputs=['interval_runs.json','fine_timeseries.csv','flux_fine.csv','flux_controls.json']
    receipt=dict(source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        input_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in inputs},
        prior_input_sha256=hashlib.sha256((ROOT/'results/warm_shell_enclosure/interval_runs.json').read_bytes()).hexdigest(),
        output_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths+[OUT/'analysis.json']})
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(analysis,indent=2))

if __name__=='__main__':main()
