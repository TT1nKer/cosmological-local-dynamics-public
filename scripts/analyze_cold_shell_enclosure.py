"""Derive grid counts and a scientific figure from recorded source evidence."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt'] = 'cold-shell-enclosure-v1'
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from cosmolocal.cold_shells import certify_tracers

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/cold_shell_enclosure'


def main():
    runs = json.loads((OUT/'interval_runs.json').read_text())
    references = json.loads((OUT/'numerical_references.json').read_text())
    traces = np.genfromtxt(OUT/'tracers_n513_dt0.001.csv', delimiter=',', names=True,
                          dtype=None, encoding=None)
    rows = []
    for run in runs:
        if not run['certified_source']:
            continue
        classified = certify_tracers(traces['initial_radius'], traces['initial_radial_velocity'],
                                      traces['initial_tangent_velocity'], run)
        rows.append(dict(run_id=run['run_id'], certified_count=int(classified['certified'].sum()),
                         grid_count=len(traces)))
    (OUT/'grid_classifications.json').write_text(json.dumps(rows, indent=2)+'\n')
    mask = traces['certified']
    dynamic_counts = dict(
        certified_start_in_moving_shell_region=int(np.sum(mask & (traces['initial_radius'] > .35)
                                                         & (traces['initial_radius'] < .45))),
        certified_start_below_shells=int(np.sum(mask & (traces['initial_radius'] < .35))),
        certified_start_below_shells_sampled_reach_above_shells=int(np.sum(
            mask & (traces['initial_radius'] < .35) & (traces['max_radius_sampled'] > .45))))
    (OUT/'dynamic_region_counts.json').write_text(json.dumps(dynamic_counts, indent=2)+'\n')
    trajectory = np.genfromtxt(OUT/'reference_kick.015_T4_n512.csv', delimiter=',', names=True)
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.8))
    fig.subplots_adjust(left=.085, right=.96, bottom=.13, top=.87, wspace=.29, hspace=.41)
    fig.suptitle('Finite-time confinement with a verified continuum source', fontsize=17, y=.97)
    fig.text(.5, .925, 'Cold rotating shells + stationary finite core; positive cosmological tide',
             ha='center', fontsize=11, color='#555555')
    ax = axes[0, 0]
    labels = np.unique(trajectory['label'])
    for s, color in zip(labels[1:-1:2], plt.cm.viridis(np.linspace(.05, .95, 6))):
        part = trajectory[trajectory['label'] == s]
        ax.plot(part['time'], 100*(part['radius']/(.35+.1*s)-1),
                color=color, lw=1.6, label=f's={s:.2f}')
    ax.set(title='A  Shells do not share one scale factor', xlabel='Dimensionless time',
           ylabel='Radial displacement / initial radius (%)')
    ax.legend(fontsize=8, ncol=3, framealpha=.9, loc='lower left')
    ax = axes[0, 1]
    main = sorted([r for r in runs if r['model']['kick'] == '.015' and r['approximation_order'] == 2
                   and r['precision_bits'] == 128], key=lambda x: x['s_cells'])
    x = np.array([r['s_cells'] for r in main])
    lower = np.array([r['work_lower'] for r in main]); upper = np.array([r['work_upper'] for r in main])
    ax.fill_between(x, lower, upper, color='#4776ab', alpha=.2, label='Proved interval')
    ax.plot(x, lower, 'o-', color='#4776ab', ms=4); ax.plot(x, upper, 'o-', color='#4776ab', ms=4)
    ref = next(r for r in references if r['kick'] == '.015' and r['nodes'] == 512)
    ax.axhline(ref['work_reference'], color='#333333', ls='--', lw=1.4, label='Numerical reference')
    first = next(r for r in runs if r['approximation_order'] == 1)
    ax.plot([256, 256], [first['work_lower'], first['work_upper']], color='#b65a20', lw=2,
            marker='_', ms=12, label='First-order approximation')
    ax.set_xscale('log', base=2); ax.set_xticks(x, [str(n) for n in x])
    ax.set(title='B  Errors remain inside the work budget', xlabel='Label cells (time cells = 2 × labels)',
           ylabel='Integrated positive-current work')
    ax.legend(fontsize=8, framealpha=.95, loc='upper right')
    ax = axes[1, 0]
    mask = np.isclose(traces['initial_tangent_velocity'], .9)
    part = traces[mask]
    state = np.where(part['certified'], 0, np.where(part['max_radius_sampled'] < .9, 1, 2))
    cmap = ListedColormap(['#338f7c', '#d9b559', '#a96175'])
    norm = BoundaryNorm([-.5, .5, 1.5, 2.5], 3)
    plot = ax.scatter(part['initial_radius'], part['initial_radial_velocity'], c=state,
                      cmap=cmap, norm=norm, marker='s', s=27, linewidths=0)
    ax.set(title='C  Tracer grid slice: tangent speed 0.9', xlabel='Initial radius',
           ylabel='Initial outward radial speed')
    ax.set_ylim(-.05, 2.04)
    ax.legend(handles=[Patch(color=color, label=label) for color, label in
        zip(cmap.colors, ['Proved inside', 'Unresolved; sampled inside', 'Sampled crossing'])],
        fontsize=8, ncol=3, frameon=False, loc='upper center', handlelength=1.1, columnspacing=1.1)
    ax = axes[1, 1]
    epsruns = sorted([r for r in runs if r['horizon'] == '4' and r['s_cells'] == 128 and 'p_lower' in r],
                     key=lambda r: float(r['model']['kick']))
    ax.plot([float(r['model']['kick']) for r in epsruns], [r['p_lower'] for r in epsruns], 'o-',
            color='#4776ab', label='Proved lower bound')
    selected_refs = [r for r in references if r['nodes'] == 256 and r['horizon'] == 4]
    ax.scatter([float(r['kick']) for r in selected_refs], [r['min_p_sampled'] for r in selected_refs],
               color='#222222', marker='x', s=45, label='Sampled nonlinear minimum')
    ax.axhline(0, color='#a96175', lw=1)
    ax.text(.001, -.009, 'Below zero: inconclusive, not a crossing claim', fontsize=8, color='#7c3344')
    ax.set(title='D  Stronger kicks expose conservative failure', xlabel='Initial radial kick amplitude',
           ylabel='Minimum shell Jacobian on [0,4]', ylim=(-.02, .11))
    ax.set_xticks([0, .005, .01, .015, .02], ['0', '.005', '.010', '.015', '.020'])
    ax.legend(fontsize=8, frameon=False, loc='upper right')
    for ax in axes.ravel():
        ax.grid(alpha=.17); ax.spines[['top', 'right']].set_visible(False)
    fig.text(.5, .045, 'Main proof: 1271 / 2907 chosen tracer states stay below radius 0.9 for 0 ≤ t ≤ 4.\n'
             'Cold measure-valued source; counts are not mass fractions. Numerical curves are independent checks, not proof inputs.',
             ha='center', fontsize=9, linespacing=1.5, color='#444444')
    target = ROOT/'figures/cold_shell_enclosure'
    fig.savefig(target.with_suffix('.png'), dpi=180)
    fig.savefig(target.with_suffix('.svg'), metadata={'Date': None})
    svg = target.with_suffix('.svg')
    svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
    plt.close(fig)
    paths = [Path(__file__), OUT/'grid_classifications.json', OUT/'dynamic_region_counts.json',
             target.with_suffix('.png'), svg]
    receipt = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('Wrote grid classifications and PNG/SVG figure')


if __name__ == '__main__':
    main()
