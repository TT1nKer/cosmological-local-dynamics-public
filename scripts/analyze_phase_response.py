"""Save the phase/edge evidence, explicitly separating bounds and diagnostics."""
from pathlib import Path
import csv
from fractions import Fraction
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.hashsalt'] = 'cosmolocal-phase-response-v1'
import matplotlib.pyplot as plt
from cosmolocal.phase_response import validate_bulk_reference, conditional_rank_force_bound, validate_rank_energy
from cosmolocal.affine_source import bulk_response
from cosmolocal.cold_shells import ShellModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/phase_response'


def table(filename):
    return np.genfromtxt(OUT/filename, delimiter=',', names=True)


def main():
    owned = []
    def save(name, data):
        (OUT/name).write_text(json.dumps(data, indent=2)+'\n'); owned.append(name)
    linear = validate_bulk_reference()
    save('linear_reference_bounds.json', linear)
    fine_precision = validate_bulk_reference(precision=192)
    save('linear_reference_bounds_p192.json', fine_precision)
    save('rank_reference_energy_bounds.json', validate_rank_energy())
    force = [conditional_rank_force_bound(displacement=str(.01*scale),
                angular_width=str(.0005*scale)) for scale in (1, .5, .25, .125)]
    save('conditional_force_bounds.json', force)
    edges = []
    for e in map(Fraction, ('0.01', '0.005', '0.0025', '0.00125')):
        residual = Fraction(1, 2)*e/(4*Fraction(1, 10))
        edges.append(dict(shift=str(e), exact_edge_mass_residual=str(residual),
            residual_over_shift=str(residual/e), residual_over_shift_squared=str(residual/e**2)))
    save('exact_edge_counterexample.json', dict(scope='Kinematic shifted uniform slab, not a dynamical solution.', rows=edges))
    physical = json.loads((OUT/'scientific_summary.json').read_text())
    reference = json.loads((OUT/'rank_reference_runs.json').read_text())
    reference.append(json.loads((OUT/'rank_refinement.json').read_text()))
    refs = {q['name']: q for q in reference}
    cases = {q['name']: q for q in physical}
    scaling, folds = [], []
    for q in physical:
        name = q['name']
        a = np.load(OUT/(name+'_final.npz'))
        s, w = a['s'], a['stream_weights']
        mid = (s[:-1]+s[1:])/2
        p = np.diff(a['radii'], axis=0)/np.diff(s)[:, None]
        mask = (p < 0)&(w[None, :] > 0)
        ts = table(name+'_timeseries.csv')
        bad = ts['min_same_stream_slope'] < 0
        folds.append(dict(name=name,
            first_sampled_negative_slope_time=float(ts['time'][bad][0]) if bad.any() else None,
            final_min_positive_weight_stream_slope=float(p[:, w > 0].min()),
            final_folded_positive_mass_fraction=float(np.sum(a['segment_masses']*mask)/.5),
            final_max_fold_depth_in_label=float(np.minimum(mid, 1-mid)[mask.any(axis=1)].max()) if mask.any() else 0.,
            scope='Finite reconstruction only. Negative radial-projection slopes are not a continuum proof.'))
        if name in ('edge_resolved', 'scale_0.5', 'scale_0.25', 'scale_0.125'):
            scaling.append(dict(name=name, scale=q['scale'],
                max_time_bulk_linear_error=q['max_interior_radius_error'],
                max_time_global_linear_error=q['max_radius_error'],
                final_bulk_linear_error=float(ts['interior_radius_error'][-1]),
                final_global_linear_error=float(ts['radius_error'][-1]),
                final_global_rank_reference_error=refs[name]['final_radius_error']))
    for i in range(1, len(scaling)):
        for key in ('max_time_bulk_linear_error', 'max_time_global_linear_error', 'final_global_rank_reference_error'):
            scaling[i][key+'_observed_order'] = float(np.log2(scaling[i-1][key]/scaling[i][key]))
    med, dt = (np.load(OUT/(n+'_final.npz')) for n in ('medium', 'dt_control'))
    refmed, refdt = (np.load(OUT/('reference_'+n+'_final.npz')) for n in ('medium', 'dt_control'))
    summary = dict(certified_source=False, horizon=2.4, scaling=scaling, folds=folds,
        physical_final_timestep_radius_difference=float(abs(med['radii']-dt['radii']).max()),
        reference_final_timestep_radius_difference=float(abs(refmed['radii']-refdt['radii']).max()),
        linear_reference_amplitude_bound=linear['all_time_reference_displacement_upper'],
        conditional_same_configuration_force_bounds=[q['force_defect_upper'] for q in force],
        reference_final_errors={q['name']: q['final_radius_error'] for q in reference},
        conclusions=['Bulk phase modes are positive; sharp edges obstruct a global quadratic bulk remainder.',
                     'Keeping full rank rearrangement has approximately quadratic final-time errors in the tested scaling family.',
                     'The force bound assumes a tube; neither it nor the reference energy proves the physical tube.'])
    save('analysis.json', summary)
    with (OUT/'scaling.csv').open('w') as f:
        columns = sorted(set().union(*(q.keys() for q in scaling)))
        writer = csv.DictWriter(f, fieldnames=columns, lineterminator='\n')
        writer.writeheader(); writer.writerows(scaling)
    owned.append('scaling.csv')
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.8), layout='constrained')
    a = np.load(OUT/'edge_resolved_final.npz')
    ref = np.load(OUT/'reference_edge_resolved_final.npz')
    pred, _ = bulk_response(a['s'][:, None], a['eta'][None, :], a['zeta'][None, :], 2.4, ShellModel(kick='.015'))
    ax[0, 0].semilogy(a['s'], np.max(abs(a['radii']-pred), axis=1), label='Bulk linear reference')
    ax[0, 0].semilogy(a['s'], np.max(abs(a['radii']-ref['radii']), axis=1), label='Full-rank reference')
    ax[0, 0].set(xlabel='Initial mass label s', ylabel='Maximum stream position difference', title='Final-time difference: T = 2.4')
    ax[0, 0].legend(fontsize=9)
    x = [q['scale'] for q in scaling]
    for key, label, marker in [('final_global_linear_error', 'Bulk formula, global error', 'o'),
            ('final_bulk_linear_error', 'Bulk formula, interior error', '^'),
            ('final_global_rank_reference_error', 'Full-rank model, global error', 's')]:
        ax[0, 1].loglog(x, [q[key] for q in scaling], marker+'-', label=label)
    xx = np.array(x)
    ax[0, 1].loglog(xx, .002*xx, ':', color='gray', label='Slope 1 guide')
    ax[0, 1].loglog(xx, .0001*xx**2, '--', color='gray', label='Slope 2 guide')
    ax[0, 1].set(xlabel='Perturbation scale (main widths = 1)', ylabel='Final-time position difference', title='Same final time and edge-refined grid')
    ax[0, 1].legend(fontsize=8)
    for name, label in [('fine', '512 labels, 7 velocity nodes/axis'), ('edge_resolved', '256 cosine labels, 5 nodes/axis')]:
        z = np.load(OUT/(name+'_final.npz'))
        s = z['s']; mask = z['stream_weights'] > 0
        p = np.diff(z['radii'], axis=0)/np.diff(s)[:, None]
        ax[1, 0].plot((s[1:]+s[:-1])/2, p[:, mask].min(axis=1), '.-', label=label, markersize=3)
    ax[1, 0].axhline(0, color='gray', linewidth=.8)
    ax[1, 0].set(xlim=(0, .025), xlabel='Initial mass label s (inner edge)', ylabel='Minimum positive-weight stream slope', title='Radial folding: magnitude still mesh-sensitive')
    ax[1, 0].legend(fontsize=8)
    for filename, label, style in [('fine_timeseries.csv', 'Physical model', '-'),
                                ('reference_fine_timeseries.csv', 'Full-rank reference', '--')]:
        z = table(filename)
        line, = ax[1, 1].plot(z['time'], z['min_radius'], style, label=label+' minimum')
        ax[1, 1].plot(z['time'], z['max_radius'], style, color=line.get_color(), alpha=.65, label=label+' maximum')
    ax[1, 1].set(xlabel='Time', ylabel='Sampled radial extrema', title='Numerical support probes; no certificate')
    ax[1, 1].legend(fontsize=8, loc='center')
    for a in ax.ravel():
        a.grid(alpha=.2)
    for suffix in ('png', 'svg'):
        path = ROOT/f'figures/phase_response.{suffix}'
        fig.savefig(path, dpi=180, metadata={'Date': None} if suffix == 'svg' else None)
        if suffix == 'svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
    plt.close(fig)
    inputs = ['scientific_summary.json', 'rank_reference_runs.json', 'rank_refinement.json']
    inputs += [q['name']+'_final.npz' for q in physical]
    inputs += [q['name']+'_timeseries.csv' for q in physical]
    inputs += ['reference_'+q['name']+'_final.npz' for q in reference]
    inputs += ['reference_fine_timeseries.csv']
    receipt = dict(source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in
        ['scripts/analyze_phase_response.py', 'src/cosmolocal/phase_response.py', 'src/cosmolocal/affine_source.py', 'src/cosmolocal/cold_shells.py']},
        input_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in inputs},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned},
        figure_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in ['figures/phase_response.png', 'figures/phase_response.svg']})
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k: v for k, v in summary.items() if k not in ('scaling', 'folds')}, indent=2))


if __name__ == '__main__':
    main()
