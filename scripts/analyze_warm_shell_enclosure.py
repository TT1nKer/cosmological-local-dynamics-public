"""Scientific figures and compact tables from saved warm-source artifacts."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/warm_shell_enclosure'


def read_csv(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f))


def main():
    runs = json.loads((OUT/'interval_runs.json').read_text())
    controls = json.loads((OUT/'numerical_controls.json').read_text())
    proof = next(q for q in runs if q['name'] == 'main_128')
    scan = read_csv('transport_scan.csv')
    ts = read_csv('warm_fine_timeseries.csv')
    t = np.array([float(q['time']) for q in ts])
    K, C, dv = (proof[k] for k in ('force_position_coefficient', 'force_angular_term', 'radial_width'))
    dv = float(dv); w = np.sqrt(K)
    er = dv*np.sinh(w*t)/w+C*(np.cosh(w*t)-1)/K
    matplotlib.rcParams.update({'svg.hashsalt':'warm-shell-enclosure-v1', 'font.size':10})
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4), constrained_layout=True)
    ax = axes[0, 0]
    names = ['Transport\nupper bound', 'Energy\nupper bound', 'Fine quadrature\n(gross, numerical)']
    fine = next(c for c in controls if c['name'] == 'warm_fine')
    vals = [proof['gross_transport_work_upper'], proof['gross_energy_work_upper'], fine['gross_work_reference']]
    bars = ax.bar(names, vals, color=['#4169a1', '#1e8b73', '#bfc5cf'])
    for bar, val in zip(bars, vals):
        ax.text(bar.get_x()+bar.get_width()/2, val+.00035, f'{val:.5f}', ha='center')
    ax.set_ylim(0, max(vals)*1.23); ax.set_ylabel('Integrated outward work')
    ax.set_title('(a) Nonzero velocity widths, T = 0.25')
    ax = axes[0, 1]
    ax.plot(t, er, color='#4169a1', label='Proved warm-to-cold envelope')
    ax.plot(t, [float(q['max_radius_difference']) for q in ts], color='#1e8b73', label='Fine quadrature (numerical)')
    ax.axhline(.005, color='#b7564c', ls='--', label='Trial tube')
    ax.set_xlabel('Time'); ax.set_ylabel('Maximum radial displacement')
    ax.set_title('(b) The tube closes strictly'); ax.legend(fontsize=9, loc='upper left')
    ax = axes[1, 0]
    for width, color in zip(('.0001','.001','.005','.01'), ('#555555','#557cbb','#1e8b73','#b7564c')):
        subset = [r for r in scan if r['radial_width'] == width]
        tt = [float(r['horizon']) for r in subset]
        ratio = [float(r['radius_error_upper'])/.005 for r in subset]
        ax.semilogy(tt, ratio, '.-', label=f'Radial half-width {float(width):g}', color=color)
    ax.axhline(1, color='black', ls='--', lw=1)
    ax.axhspan(1e-5, 1, color='#1e8b73', alpha=.08)
    ax.set_ylim(1e-3, 1e26); ax.set_xlabel('Trial horizon T')
    ax.set_ylabel('Comparison candidate / trial tube')
    ax.set_title('(c) Ratios >= 1 reject the proof'); ax.legend(fontsize=8, loc='upper left')
    ax = axes[1, 1]
    long = read_csv('long_medium_timeseries.csv')
    tt = [float(r['time']) for r in long]
    ax.plot(tt, [float(r['min_radius']) for r in long], color='#4169a1', label='Smallest sampled source radius')
    ax.plot(tt, [float(r['max_radius']) for r in long], color='#1e8b73', label='Largest sampled source radius')
    ax.set_ylim(.33, .47); ax.set_xlabel('Time'); ax.set_ylabel('Source radius')
    ax.set_title('(d) Long run looks bounded; no certificate')
    ax.legend(loc='center right', fontsize=9)
    fig.suptitle('Warm self-consistent source: a short-time proof and its long-time limit', fontsize=14)
    paths = [ROOT/'figures/warm_shell_enclosure.png', ROOT/'figures/warm_shell_enclosure.svg']
    fig.savefig(paths[0], dpi=170)
    fig.savefig(paths[1], metadata={'Date':None})
    paths[1].write_text('\n'.join(line.rstrip() for line in paths[1].read_text().splitlines())+'\n')
    plt.close(fig)
    compact = dict(main={k:proof[k] for k in ('horizon','radial_width','angular_width','cold_p_lower',
        'radius_error_upper','velocity_error_upper','work_upper','gross_transport_work_upper',
        'gross_energy_work_upper','certified_count','radial_kinetic_upper')},
        main_precision_labels_equal=next(q for q in runs if q['name']=='precision_192')['certified_count']==proof['certified_count'],
        main_width_long_time_rejected=not next(q for q in runs if q['name']=='warm_4_failed')['certified_source'],
        refined_gross_work=[q['gross_work_reference'] for q in controls if q['name'] in ('warm_coarse','warm_medium','warm_fine')],
        fine_numerical_max_displacement=fine['max_sampled_radius_difference'],
        all_main_controls_zero_certified_crossings=all(q['certified_crossings']==0 for q in controls if q['horizon']==.25))
    # A simple independent finite-time baseline on the same source tube.
    # Before first exit at b, |q''| <= A, so |q(t)| <= |q0+t v0|+A t^2/2.
    # All selected radial velocities are >=0, making this endpoint monotone.
    from flint import arb, ctx
    from cosmolocal.cold_shells import _arb_helpers
    _, exact, low, high = _arb_helpers()
    tr = read_csv('warm_fine_tracers.csv')
    comparison = []
    with ctx.workprec(128):
        z = {k:arb(v) for k,v in proof['model'].items()}
        T = arb(proof['horizon']); b = arb('.9'); rmin = exact(proof['annulus_lower'])
        A = high(max(z['alpha']*b, z['core_mass']/z['core_radius']**2,
                     (z['core_mass']+z['shell_mass'])/rmin**2))
        for row in tr:
            r, u, v = [exact(float(row[k])) for k in ('initial_radius','radial_velocity','tangent_velocity')]
            upper = ((r+u*T)**2+(v*T)**2).sqrt()+A*T*T/2
            margin = b-upper
            comparison.append(dict(index=row['index'], energy_certificate=row['certified'],
                acceleration_certificate=bool(margin>0), acceleration_margin_lower=float(low(margin))))
    fn = OUT/'baseline_comparison.csv'
    with fn.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(comparison[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(comparison)
    paths.append(fn)
    compact['elementary_acceleration_baseline'] = dict(acceleration_upper=float(A),
        certified_count=sum(r['acceleration_certificate'] for r in comparison),
        energy_only_count=sum(r['energy_certificate']=='True' and not r['acceleration_certificate'] for r in comparison),
        baseline_only_count=sum(r['energy_certificate']=='False' and r['acceleration_certificate'] for r in comparison),
        scope='Same tube and finite horizon; one elementary comparator, not an optimized reachable-set benchmark.')
    (OUT/'analysis.json').write_text(json.dumps(compact, indent=2)+'\n')
    paths.append(OUT/'analysis.json')
    receipt = dict(input_sha256={name:hashlib.sha256((OUT/name).read_bytes()).hexdigest()
        for name in ('interval_runs.json','numerical_controls.json','transport_scan.csv',
                     'warm_fine_timeseries.csv','long_medium_timeseries.csv','warm_fine_tracers.csv')},
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        output_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(compact, indent=2))


if __name__ == '__main__':
    main()
