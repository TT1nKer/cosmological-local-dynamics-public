"""Summarize comparisons and render the localized-work scientific figure."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/local_work'


def read_mask(path):
    with path.open() as f:return np.array([r['certified']=='True' for r in csv.DictReader(f)])


def main():
    q=json.loads((OUT/'main_4.2_source.json').read_text())
    old=read_mask(ROOT/'results/energy_bootstrap/extended_2.6_r2048_states.csv')
    matched=read_mask(OUT/'matched_2.6_r2048_states.csv')
    new=read_mask(OUT/'main_4.2_r2048_states.csv')
    low=read_mask(OUT/'main_4.2_r1024_states.csv')
    assert np.all(~old|matched) and np.all(~new|matched) and np.array_equal(low,new)
    audit=json.loads((OUT/'audit.json').read_text())
    numerical=json.loads((OUT/'numerical_runs.json').read_text())
    result=dict(physical_horizon=4.2,support_union=[q['support_lower'],q['support_upper']],
        cold_reference_periods_completed=[4.2/2.380168871890761,4.2/2.240978718248407],
        main_inward_margin=q['inward_margin_lower'],main_outward_margin=q['outward_margin_lower'],
        matched_T26=dict(old_count=int(old.sum()),new_count=int(matched.sum()),lost_count=int(np.sum(old&~matched)),
            prior_work=.06120440104048134,new_work=json.loads((OUT/'matched_2.6_source.json').read_text())['work_upper']),
        T42_count=int(new.sum()),radial_refinement_membership_identical=True,
        global_ablation_margin=min(b['outward_initial_gap_lower'] for b in q['band_bounds'])-q['work_upper'],
        verified_tests=152,audit_checks=audit['passed_checks'],numerical=audit['numerical_classical_checks'])
    (OUT/'analysis.json').write_text(json.dumps(result,indent=2)+'\n')
    plt.rcParams.update({'font.size':11,'svg.hashsalt':'cosmolocal-local-work-20261114'})
    fig,axes=plt.subplots(1,3,figsize=(16.4,4.6),layout='constrained')
    bands=q['bands'];s=np.array([(float(b['label_lower'])+float(b['label_upper']))/2 for b in bands])
    edges=np.array([float(b['label_lower']) for b in bands]+[1.])
    A=np.array([float(b['inner']) for b in bands]);B=np.array([float(b['outer']) for b in bands])
    ax=axes[0]
    ax.stairs(A,edges,color='#187b68',label='Proved label barriers',baseline=None)
    ax.stairs(B,edges,color='#187b68',baseline=None)
    ax.fill_between(np.repeat(edges,2)[1:-1],np.repeat(A,2),np.repeat(B,2),color='#187b68',alpha=.13)
    arrays=np.load(OUT/'affine_fine_final.npz')
    ax.fill_between(arrays['s'],arrays['radii'].min(axis=1),arrays['radii'].max(axis=1),color='#426eaa',alpha=.8,label='Numerical spread at T=4.2')
    ax.plot([0,1],[.35,.45],ls=':',color='black',label='Initial radius')
    ax.axhline(.2,color='#a4543e',ls='--',label='Core edge')
    ax.set(xlabel='Initial label s',ylabel='Radius',title='All source labels enclosed through T=4.2')
    ax.legend(fontsize=8.5,loc='upper left')
    ax=axes[1]
    gap=np.array([v['outward_initial_gap_lower'] for v in q['band_bounds']])
    work=np.array([q['cut_bounds'][b['inner']]['work_plus_upper'] for b in bands])
    ax.plot(s,gap,color='#a4543e',label='Initial outward barrier gap')
    ax.plot(s,work,color='#187b68',label='Localized work upper bound')
    ax.axhline(q['work_upper'],color='#7e4794',ls='--',label='Global work upper bound')
    ax.fill_between(s,work,gap,color='#187b68',alpha=.13)
    ax.set(xlabel='Initial label s',ylabel='Relative energy / work',title='Localization closes the outer barriers')
    ax.legend(fontsize=8.5,loc='upper right')
    ax=axes[2]
    with (OUT/'affine_fine_timeseries.csv').open() as f:rows=list(csv.DictReader(f))
    norm=np.array([float(r['Q']) for r in rows]);K=np.array([float(r['kinetic']) for r in rows]);t=np.array([float(r['time']) for r in rows])
    X=np.linspace(0,q['centered_norm_upper'],300);Y=q['centered_energy_upper']-X*X/2
    ax.fill_between(X,Y*1e5,color='#187b68',alpha=.15);ax.plot(X,Y*1e5,color='#187b68',label='Centered energy constraint')
    points=ax.scatter(norm,K*1e5,c=t,s=9,cmap='viridis',label='Numerical source')
    fig.colorbar(points,ax=ax,label='Time',shrink=.8)
    ax.set(xlabel='Centered inverse-radius norm',ylabel='Radial kinetic energy × 10⁵',title='Numerical challenge of the energy bound')
    ax.legend(fontsize=8.5,loc='upper right')
    for ax in axes:ax.grid(alpha=.18)
    figure_paths=['figures/local_work.png','figures/local_work.svg']
    fig.savefig(ROOT/figure_paths[0],dpi=150)
    fig.savefig(ROOT/figure_paths[1],metadata={'Date':None})
    svg=ROOT/figure_paths[1];svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
    own=['scripts/analyze_local_work.py']
    inputs=['main_4.2_source.json','matched_2.6_source.json','main_4.2_r2048_states.csv','main_4.2_r1024_states.csv',
            'matched_2.6_r2048_states.csv','audit.json','numerical_runs.json','affine_fine_final.npz','affine_fine_timeseries.csv']
    receipt=dict(source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in own},
        input_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in inputs},
        previous_input_sha256={'results/energy_bootstrap/extended_2.6_r2048_states.csv':hashlib.sha256((ROOT/'results/energy_bootstrap/extended_2.6_r2048_states.csv').read_bytes()).hexdigest()},
        output_sha256={'analysis.json':hashlib.sha256((OUT/'analysis.json').read_bytes()).hexdigest()},
        figure_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in figure_paths})
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
