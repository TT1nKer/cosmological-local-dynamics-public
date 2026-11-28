"""Warm continuum inequalities plus independent, reordered quadrature controls."""
from pathlib import Path
import csv
import hashlib
import json
import platform
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from cosmolocal.cold_shells import ShellModel, shell_fields, shell_solution, certify_tracers
from cosmolocal.warm_shells import validate_warm_source, ranked_mass, pair_energy

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/warm_shell_enclosure'


def write_csv(path, rows):
    with path.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)


def tracer_grid():
    return [x.ravel() for x in np.meshgrid(np.linspace(.22, .72, 17),
        np.linspace(0, 1.8, 19), np.linspace(.2, 1.6, 9), indexing='ij')]


def numerical_control(model, horizon, dv, dj, labels, velocities, dt, certificate=None):
    """Particle quadrature is a numerical control, never a proof input.

    Equal radial midpoint cells and Gauss velocity waterbags. Each spherical
    shell feels its half self-force; exact equal-radius ties are averaged.
    Re-sort at every kick, including after streams cross.
    """
    z = model.numbers()
    ss = (np.arange(labels)+.5)/labels
    x, w = leggauss(velocities)
    s, eta, zeta = [v.ravel() for v in np.meshgrid(ss, dv*x, dj*x, indexing='ij')]
    weights = np.broadcast_to(z['shell_mass']/labels*w[None, :, None]*w[None, None, :]/4,
                              (labels, velocities, velocities)).copy().ravel()
    r0, ml, j0, _, _, u, _ = shell_fields(s, model)
    r, v, j = r0.copy(), u+eta, j0+zeta
    steps = int(round(horizon/dt)); dt = horizon/steps
    cold = shell_solution(ss, horizon, model)
    rr0, vr0, vt0 = tracer_grid()
    q = np.column_stack((rr0, np.zeros_like(rr0)))
    qv = np.column_stack((vr0, vt0)); maximum = rr0.copy()
    mask = None if certificate is None else certify_tracers(rr0, vr0, vt0, certificate)['certified']
    def force(rad):
        mass = ranked_mass(rad, weights, z['core_mass'])
        return j/rad**3-mass/rad**2+z['alpha']*rad
    def tracer_force(pos):
        rad = np.linalg.norm(pos, axis=1)
        order = np.argsort(r)
        cumsum = np.r_[0., np.cumsum(weights[order])]
        mass = z['core_mass']+cumsum[np.searchsorted(r[order], rad, side='right')]
        mass = np.where(rad < z['core_radius'], z['core_mass']*(rad/z['core_radius'])**3, mass)
        return (z['alpha']-mass/rad**3)[:, None]*pos
    acc = force(r); qa = tracer_force(q)
    E0 = pair_energy(r, v, j, weights, model)
    drift = 0.; work = 0.; old_current = np.sum(weights*np.maximum(v, 0)/r**2)
    rows = []; stride = max(1, steps//400)
    max_dr = max_dv = 0.; min_r = float(r.min()); max_r = float(r.max())
    min_rank_slope = np.inf
    initial_rank_mass = ranked_mass(r, weights, z['core_mass'])
    max_mass_reassignment = 0.
    for n in range(steps+1):
        t = n*dt
        if n % stride == 0 or n == steps:
            rc, vc = cold.sol(t).reshape(4, labels)[:2]
            dr = np.max(abs(r.reshape(labels, velocities, velocities)-rc[:, None, None]))
            verr = np.max(abs(v.reshape(labels, velocities, velocities)-vc[:, None, None]))
            max_dr = max(max_dr, float(dr)); max_dv = max(max_dv, float(verr))
            rank_mass = ranked_mass(r, weights, z['core_mass'])
            reassigned = float(np.max(abs(rank_mass-initial_rank_mass)))
            max_mass_reassignment = max(max_mass_reassignment, reassigned)
            # A negative adjacent-label difference in one angular/radial
            # stream is a diagnostic, not a criterion required by the proof.
            slope = float(np.min(np.diff(r.reshape(labels, velocities, velocities), axis=0))*labels)
            min_rank_slope = min(min_rank_slope, slope)
            energy = pair_energy(r, v, j, weights, model)
            drift = max(drift, abs(energy-E0))
            kinetic = float(np.sum(weights*v*v/2))
            rows.append(dict(time=t, gross_work=float(work), gross_current=float(old_current),
                radial_kinetic=kinetic, energy=float(energy), max_radius_difference=float(dr),
                max_velocity_difference=float(verr), min_radius=float(r.min()),
                max_radius=float(r.max()), max_mass_reassignment=reassigned,
                min_same_stream_label_slope=slope))
        if n == steps:
            break
        v += dt/2*acc; r += dt*v
        qv += dt/2*qa; q += dt*qv
        if r.min() <= z['core_radius']:
            raise RuntimeError('core overlap: numerical model no longer applies')
        acc = force(r); qa = tracer_force(q)
        v += dt/2*acc; qv += dt/2*qa
        current = np.sum(weights*np.maximum(v, 0)/r**2)
        work += dt/2*(old_current+current); old_current = current
        minimum, maximum_r = float(r.min()), float(r.max())
        min_r = min(min_r, minimum); max_r = max(max_r, maximum_r)
        maximum = np.maximum(maximum, np.linalg.norm(q, axis=1))
    summary = dict(horizon=horizon, radial_width=dv, angular_width=dj,
        labels=labels, velocity_nodes_per_axis=velocities, particle_count=len(r), dt=dt,
        gross_work_reference=float(work), max_energy_drift=float(drift),
        max_sampled_radius_difference=max_dr, max_sampled_velocity_difference=max_dv,
        source_min_radius=min_r, source_max_radius=max_r,
        max_mass_reassignment=max_mass_reassignment, min_same_stream_label_slope=min_rank_slope,
        all_tracer_crossings=int(np.sum(maximum >= .9)),
        status='Numerical interacting quadrature only; no continuum error claim.')
    tr = []
    if mask is not None:
        summary.update(certified_count=int(mask.sum()), certified_crossings=int(np.sum(mask & (maximum >= .9))),
                       max_certified_radius=float(maximum[mask].max()))
        tr = [dict(index=i, initial_radius=float(rr0[i]), radial_velocity=float(vr0[i]),
            tangent_velocity=float(vt0[i]), certified=bool(mask[i]), max_radius=float(maximum[i]))
            for i in range(len(rr0))]
    return summary, rows, tr


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter(); model = ShellModel(kick='.015')
    paths = [Path(__file__), ROOT/'src/cosmolocal/warm_shells.py', ROOT/'src/cosmolocal/cold_shells.py']
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    runs = []
    specs = [dict(name=f'main_{n}', s_cells=n, time_cells=n, horizon='.25',
                  radial_width='.005', angular_width='.0005', tube='.005') for n in (32, 64, 128, 256)]
    specs += [dict(name='precision_192', s_cells=128, time_cells=128, precision=192,
                   horizon='.25', radial_width='.005', angular_width='.0005', tube='.005')]
    for name, T, dv, dj, h in [('narrow_.35','.35','.001','.0001','.005'),
        ('narrow_.4','.4','.001','.0001','.01'), ('narrow_.5_failed','.5','.001','.0001','.02'),
        ('tiny_.5','.5','.0001','.00001','.005'), ('tiny_1','1','.0000001','.00000001','.005'),
        ('warm_4_failed','4','.005','.0005','.005'), ('zero_width','.25','0','0','.005')]:
        specs.append(dict(name=name, horizon=T, radial_width=dv, angular_width=dj,
                          tube=h, s_cells=128, time_cells=128))
    for spec in specs:
        args = dict(spec); name = args.pop('name')
        proof = validate_warm_source(model, **args)
        proof['name'] = name
        if proof['certified_source']:
            labels = certify_tracers(*tracer_grid(), proof)
            proof['certified_count'] = int(labels['certified'].sum())
        runs.append(proof)
        print(name, proof['reason'], proof.get('work_upper'), proof.get('certified_count'), flush=True)
    (OUT/'interval_runs.json').write_text(json.dumps(runs, indent=2)+'\n')
    main_proof = next(r for r in runs if r['name'] == 'main_128')
    scan = []
    for dv in ('.0001','.001','.005','.01'):
        dj = {'.0001':'.00001','.001':'.0001','.005':'.0005','.01':'.001'}[dv]
        for T in ('.1','.2','.25','.3','.35','.4','.5','.75','1','2','4'):
            q = validate_warm_source(model, horizon=T, radial_width=dv, angular_width=dj,
                tube='.005', s_cells=128, time_cells=1, integrate_work=False)
            scan.append(dict(horizon=T, radial_width=dv, angular_width=dj,
                certified_source=q['certified_source'], radius_error_upper=q.get('radius_error_upper'),
                cold_p_lower=q.get('cold_p_lower'), reason=q['reason']))
    write_csv(OUT/'transport_scan.csv', scan)
    controls = []; owned = ['interval_runs.json', 'transport_scan.csv']
    cases = [('warm_coarse', .25, 128, 3, .0005), ('warm_medium', .25, 256, 5, .00025),
             ('warm_dt_control', .25, 256, 5, .000125),
             ('warm_fine', .25, 512, 7, .000125), ('long_coarse', 4., 128, 3, .0005),
             ('long_medium', 4., 256, 5, .00025)]
    for name, horizon, labels, velocities, dt in cases:
        summary, rows, tracers = numerical_control(model, horizon, .005, .0005,
            labels, velocities, dt, main_proof if horizon == .25 else None)
        summary['name'] = name; controls.append(summary)
        fn = name+'_timeseries.csv'; write_csv(OUT/fn, rows); owned.append(fn)
        if tracers:
            fn = name+'_tracers.csv'; write_csv(OUT/fn, tracers); owned.append(fn)
        print(name, summary, flush=True)
    fn = 'numerical_controls.json'; (OUT/fn).write_text(json.dumps(controls, indent=2)+'\n'); owned.append(fn)
    import scipy, flint
    receipt = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        flint=flint.__version__, elapsed_seconds=time.perf_counter()-start, source_sha256=hashes,
        output_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned},
        certificate_inputs='Analytic model and decimal widths only; numerical controls are never proof inputs.')
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('elapsed', receipt['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
