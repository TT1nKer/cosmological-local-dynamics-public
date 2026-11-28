"""Summarize independent-replicate uncertainty and draw the exact-source audit."""
from collections import defaultdict
from pathlib import Path
import csv
import json
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from cosmolocal.variation_sampling import outward_flux, poisson_variation_rate
OUT = ROOT/'results/variation_sampling'


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def summarize(rows, keys, values):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    result = []
    for key, group in groups.items():
        r = dict(zip(keys, key))
        r['replicates'] = len(group)
        for field in values:
            a = np.array([float(x[field]) for x in group])
            r[field+'_mean'] = float(a.mean())
            r[field+'_sem'] = float(a.std(ddof=1)/np.sqrt(len(a)))
        result.append(r)
    return result


def save_csv(name, rows):
    with (OUT/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def save_figure(fig, stem):
    for suffix in ['png', 'svg']:
        path = ROOT/f'figures/{stem}.{suffix}'
        fig.savefig(path, dpi=180)
        if suffix == 'svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')


def main():
    crossings = summarize(read('crossing_runs.csv'), ['method','n','radius','path'],
        ['kappa','delta_theta','measured_loss','exact_event_loss','gross_prediction','poisson_prediction'])
    snapshots = summarize(read('snapshot_checks.csv'), ['method','n'],
        ['max_snapshot_cdf_error','exact_event_work','annular_event_work'])
    # The origin-integrated event functional has finite mean but infinite
    # population variance. Its empirical replicate spread is not a valid SEM.
    for row in snapshots:
        row['exact_event_work_replicate_sd'] = row.pop('exact_event_work_sem')*np.sqrt(row['replicates'])
    raw_current = read('cic_current_runs.csv')
    for row in raw_current:
        row['current_square'] = str(float(row['current'])**2)
    currents = summarize(raw_current, ['n','radius','path'],
        ['Nh','dr','current','current_square','positive_current','variance_prediction',
         'gaussian_positive_prediction','positive_rate_upper_bound','gross_rate'])
    save_csv('crossing_summary.csv', crossings)
    save_csv('snapshot_summary.csv', snapshots)
    save_csv('cic_current_summary.csv', currents)
    selected = [r for r in crossings if r['method']=='iid' and float(r['radius'])==.5
                and r['path'] in ['consistent','critical','event_limit','fixed_time']]
    fit = [r for r in selected if r['path']=='consistent' and int(r['n'])>=4096]
    slope = float(np.polyfit(np.log([int(r['n']) for r in fit]),
                            np.log([r['measured_loss_mean'] for r in fit]), 1)[0])
    matched = [r for r in crossings if r['method']=='iid' and r['path'].startswith('kappa_')
               and int(r['n'])>=4096 and r['delta_theta_mean']<=.02]
    prediction_error = np.array([(r['measured_loss_mean']-r['poisson_prediction_mean'])/
                                r['gross_prediction_mean'] for r in matched])
    report = dict(continuum_negative_variation=0., gross_loss_at_half_radius=np.sqrt(3)/4,
        gross_work_per_period=np.pi/2, consistent_path_log_slope_last_four=slope,
        iid_poisson_comparison=dict(groups=len(matched), min_n=4096, max_delta_theta=.02,
            rmse_as_fraction_of_gross=float(np.sqrt(np.mean(prediction_error**2))),
            max_absolute_error_as_fraction_of_gross=float(np.max(abs(prediction_error)))),
        selected_crossings=selected, snapshot_summaries=snapshots,
        cic_current_summaries=currents,
        uncertainty='SEM across independent seeds/scrambles, not across time bins; paired seeds across resolutions are not independent. Origin-integrated event work has infinite IID population variance: only its empirical replicate SD is reported, not a valid population SEM. Annular work has finite variance.',
        scope='Exact stationary continuum characteristics. Asymptotic IID formulas do not assert finite-N deterministic bounds or apply automatically to Sobol/interacting samples.')
    (OUT/'summary.json').write_text(json.dumps(report, indent=2)+'\n')

    plt.rcParams.update({'font.size':10, 'axes.titlesize':11, 'axes.spines.top':False, 'axes.spines.right':False,
                         'svg.fonttype':'none'})
    fig, axes = plt.subplots(2,2, figsize=(12,8.5))
    fig.subplots_adjust(left=.08,right=.98,bottom=.10,top=.90,hspace=.34,wspace=.28)
    a, b, c, d = axes.ravel()
    colors = ['#126782','#e07a27','#793b87']
    for method, color in [('iid',colors[0]),('sobol',colors[1])]:
        data = sorted([r for r in snapshots if r['method']==method], key=lambda r:int(r['n']))
        a.errorbar([int(r['n']) for r in data], [r['max_snapshot_cdf_error_mean'] for r in data],
                   yerr=[r['max_snapshot_cdf_error_sem'] for r in data], marker='o', color=color,
                   label='IID' if method=='iid' else 'Scrambled Sobol', capsize=2)
    a.set(xscale='log', yscale='log', xlabel='Particles N', ylabel='CDF error at 9 fixed phases',
          title='A  Density estimates improve')
    a.legend(frameon=False)
    for path, label, color in zip(['consistent','critical','event_limit'],
        [r'Time bins $\sqrt{N}$',r'Time bins $N$',r'Time bins $N^2$'], colors):
        data = sorted([r for r in selected if r['path']==path], key=lambda r:int(r['n']))
        b.errorbar([int(r['n']) for r in data], [r['measured_loss_mean'] for r in data],
                   yerr=[r['measured_loss_sem'] for r in data], marker='o', label=label, color=color, capsize=2)
    b.axhline(np.sqrt(3)/4, color='.4', ls=':', label='Gross-crossing limit')
    b.set(xscale='log', yscale='log', xlabel='Particles N', ylabel='Apparent mass loss per radial period',
          title='B  Refinement changes apparent loss')
    b.legend(frameon=False, fontsize=9, loc='lower left')
    b.text(.97,.94,'True loss = 0',transform=b.transAxes,ha='right',va='top')
    for radius in [.25,.5,.75,.9]:
        data = [r for r in matched if float(r['radius'])==radius]
        j = float(outward_flux(radius))
        c.scatter([r['kappa_mean']*j for r in data],
                  [r['measured_loss_mean']/r['gross_prediction_mean'] for r in data],
                  s=16, alpha=.65, label=f'r/R = {radius:g}')
    lam = np.geomspace(.0003,400,400)
    j = float(outward_flux(.5))
    c.plot(lam, poisson_variation_rate(.5,lam/j)/j, color='black', lw=1.6, label='IID Poisson limit')
    c.set(xscale='log', yscale='log', xlabel=r'Expected one-way crossings per bin $N\,\Delta\theta\,j$',
          ylabel='Apparent loss / gross-crossing loss', title='C  A quantitative prediction without fitting')
    c.legend(frameon=False, fontsize=8, ncol=2)
    for path, label, color in zip(['fixed_width','consistent','Nh_2'],
        [r'$h=1/64$',r'$h=N^{-1/2}$',r'$h=2/N$'],colors):
        data = sorted([r for r in currents if r['path']==path and float(r['radius'])==.5], key=lambda r:int(r['n']))
        d.errorbar([int(r['n']) for r in data], [r['positive_current_mean'] for r in data],
                   yerr=[r['positive_current_sem'] for r in data], marker='o', label=label, color=color, capsize=2)
    d.set(xscale='log', yscale='log', xlabel='Particles N', ylabel='Mean positive CIC mass-loss rate',
          title='D  Spatial refinement also matters')
    d.legend(frameon=False, fontsize=9)
    for ax in axes.ravel():
        ax.grid(alpha=.18, which='both')
    fig.suptitle('Exact stationary Kurth source: zero physical erosion, nonzero sampled budgets', fontsize=14,y=.975)
    fig.text(.5,.018,'A–C: 24 seeds per configuration. D: 512 IID ensembles. Bars: SEM. B,D: r/R = 0.5. Time θ = ωt; h in units of R.',
             ha='center', fontsize=8.5)
    save_figure(fig, 'variation_sampling')
    plt.close(fig)

    stationary_path = OUT/'stationary_mesh/summary.json'
    if (OUT/'stationary_mesh/execution_receipt.json').exists():
        stationary = json.loads(stationary_path.read_text())
        if len(stationary) != 6:
            raise RuntimeError('Stationary mesh experiment is incomplete')
        fig, (left, right) = plt.subplots(1,2,figsize=(12,4.8))
        fig.subplots_adjust(left=.07,right=.98,bottom=.17,top=.82,wspace=.30)
        names = {'base':'Baseline', 'half_space':'Half radial spacing',
                 'double_particles':'Twice the particles', 'fine':'Combined refinement'}
        for name, label in names.items():
            history = read(f'stationary_mesh/{name}.csv')
            t = [float(r['time']) for r in history]
            left.plot(t, [float(r['erosion_from_origin']) for r in history], label=label)
        left.axhline(0, color='black', ls=':', label='Exact continuum = 0')
        left.set(xlabel='Physical model time', ylabel='Estimated erosion work from the origin',
                 title='A  An artificial erosion budget grows')
        left.legend(frameon=False,fontsize=8)
        for name, style, suffix in [('base','-','baseline'),('fine','--','refined')]:
            history = read(f'stationary_mesh/{name}.csv')
            t = [float(r['time']) for r in history]
            for key, color, label in [('variation_candidate_mass',colors[0],'Variation'),
                                      ('coherent_candidate_mass',colors[1],'Coherent')]:
                right.plot(t,[float(r[key]) for r in history],style,color=color,label=f'{label}, {suffix}')
        right.axhline(1.,color='black',ls=':',label='Actually confined: 100%')
        right.set(xlabel='Physical model time',ylabel='Mass fraction retaining a sufficient label',
                  title='B  Both diagnostics lose labels without escape',ylim=(.44,1.025))
        right.legend(frameon=False,fontsize=8,loc='lower left')
        for ax in [left,right]:
            ax.grid(alpha=.2)
        fig.suptitle('Existing project diagnostic on exact stationary trajectories: R = 0.4, α = 1',fontsize=13,y=.96)
        fig.text(.5,.015,'No numerical force evolution. Missing labels mean unresolved by a sufficient condition; they do not mean physical escape.',ha='center',fontsize=9)
        save_figure(fig, 'stationary_mesh_noise')
        plt.close(fig)
    print(json.dumps({k:report[k] for k in ['gross_loss_at_half_radius','gross_work_per_period',
        'consistent_path_log_slope_last_four','iid_poisson_comparison']}, indent=2))


if __name__ == '__main__':
    main()
