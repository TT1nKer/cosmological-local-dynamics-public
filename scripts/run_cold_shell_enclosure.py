"""Reproduce a continuum source enclosure and independent numerical controls."""
from pathlib import Path
import csv
import hashlib
import json
import platform
import time
from dataclasses import asdict
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import simpson
from cosmolocal.cold_shells import (ShellModel, validate_shell_source, shell_solution,
    shell_fields, perturbative_shell, certify_tracers)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/cold_shell_enclosure'


def write_csv(path, rows):
    if not rows:
        return
    with path.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)


def numerical_control(model, horizon=4., nodes=256, times=4001):
    """Independent nonlinear ODE/quadrature; not used in proof inputs."""
    g, weights = leggauss(nodes); s = (g+1)/2; weights = weights/2
    sol = shell_solution(s, horizon, model)
    t = np.linspace(0, horizon, times)
    values = sol.sol(t).reshape(4, nodes, times)
    r, v, p, w = values
    z = model.numbers()
    current = z['shell_mass']*np.sum(weights[:, None]*np.maximum(v, 0)/r**2, axis=0)
    r2, v2 = perturbative_shell(s[:, None], t[None, :], model, order=2)
    r1, v1 = perturbative_shell(s[:, None], t[None, :], model, order=1)
    r0, m, j, _, _, u, _ = shell_fields(s, model)
    energy = v*v/2+j[:, None]/(2*r*r)-m[:, None]/r-z['alpha']*r*r/2
    # Total shell energy: -integral m/r dm counts each gravitational pair once.
    # The stationary core's own fixed contribution is irrelevant to its drift.
    total = z['shell_mass']*np.sum(weights[:, None]*energy, axis=0)
    summary = dict(kick=model.kick, horizon=horizon, nodes=nodes, time_samples=times,
        success=bool(sol.success), nfev=sol.nfev,
        work_reference=float(simpson(current, x=t)), min_p_sampled=float(p.min()),
        first_order_max_radius_error=float(np.max(abs(r-r1))),
        second_order_max_radius_error=float(np.max(abs(r-r2))),
        second_order_max_velocity_error=float(np.max(abs(v-v2))),
        max_nonhomologous_scale_spread=float(np.ptp(r/r0[:, None], axis=0).max()),
        max_shell_energy_drift=float(np.max(abs(energy-energy[:, :1]))),
        total_shell_energy_drift=float(np.max(abs(total-total[0]))),
        status='Numerical reference, not a rigorous error enclosure.')
    indices = np.linspace(0, nodes-1, 13, dtype=int)
    phase_rows = [dict(time=float(t[k]), label=float(s[i]), radius=float(r[i, k]),
        radial_velocity=float(v[i, k]), shell_jacobian=float(p[i, k]),
        approximation_radius=float(r2[i, k]), approximation_velocity=float(v2[i, k]))
        for k in range(0, times, max(1, (times-1)//400)) for i in indices]
    return summary, phase_rows


def tracer_control(model, source, labels=513, dt=.002, horizon=4.):
    """Independent KDK test orbits in an interpolated nonlinear shell field."""
    s = np.linspace(0, 1, labels)
    sol = shell_solution(s, horizon, model, rtol=4e-12, atol=4e-14)
    r0, vr, vt = np.meshgrid(np.linspace(.22, .72, 17), np.linspace(0, 1.8, 19),
                              np.linspace(.2, 1.6, 9), indexing='ij')
    r0, vr, vt = (x.ravel() for x in (r0, vr, vt))
    certified = certify_tracers(r0, vr, vt, source)
    q = np.column_stack((r0, np.zeros_like(r0)))
    v = np.column_stack((vr, vt)); maximum = r0.copy()
    z = model.numbers(); steps = int(round(horizon/dt)); dt = horizon/steps
    minimum_source_p = np.inf
    def acceleration(t, q):
        nonlocal minimum_source_p
        field = sol.sol(t).reshape(4, -1)
        minimum_source_p = min(minimum_source_p, float(field[2].min()))
        if np.any(np.diff(field[0]) <= 0):
            raise RuntimeError('numeric source shell crossing: stop interpretation')
        r = np.linalg.norm(q, axis=1)
        enclosed = np.interp(r, field[0], z['core_mass']+z['shell_mass']*s,
                             left=z['core_mass'], right=z['core_mass']+z['shell_mass'])
        enclosed = np.where(r < z['core_radius'], z['core_mass']*(r/z['core_radius'])**3, enclosed)
        return (z['alpha']-enclosed/r**3)[:, None]*q
    acc = acceleration(0, q)
    for n in range(steps):
        v += dt/2*acc; q += dt*v
        acc = acceleration((n+1)*dt, q); v += dt/2*acc
        maximum = np.maximum(maximum, np.linalg.norm(q, axis=1))
    rows = [dict(index=i, initial_radius=float(r0[i]), initial_radial_velocity=float(vr[i]),
        initial_tangent_velocity=float(vt[i]), certified=bool(certified['certified'][i]),
        margin_lower=float(certified['margin_lower'][i]),
        initial_relative_energy=float(certified['initial_relative_energy'][i]),
        max_radius_sampled=float(maximum[i])) for i in range(len(r0))]
    mask = certified['certified']
    summary = dict(labels=labels, dt=dt, horizon=horizon, tracer_grid_count=len(r0),
        certified_count=int(mask.sum()), zero_work_count=int((certified['initial_relative_energy'] < 0).sum()),
        certified_observed_boundary_crossings=int(np.sum(mask & (maximum >= .9))),
        all_observed_boundary_crossings=int(np.sum(maximum >= .9)),
        max_certified_radius_sampled=float(maximum[mask].max()),
        min_source_p_sampled=minimum_source_p,
        status='Labels use Arb theorem; sampled trajectory comparison is a numerical diagnostic. Grid counts are not source mass fractions.')
    return summary, rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [Path(__file__), ROOT/'src/cosmolocal/cold_shells.py']}
    runs = []
    cases = [(eps, '4', 128, 256, 2, 128) for eps in ['0', '.003', '.006', '.01', '.015', '.02', '.03']]
    cases += [('.01', T, 256, 512, 2, 128) for T in ['8', '12', '20']]
    cases += [('.015', '4', ns, nt, order, bits) for ns, nt, order, bits in
              [(32, 64, 2, 128), (64, 128, 2, 128), (256, 512, 2, 128),
               (512, 1024, 2, 128), (256, 512, 1, 128), (256, 512, 2, 192)]]
    chosen = None
    for eps, T, ns, nt, order, bits in cases:
        tick = time.perf_counter()
        result = validate_shell_source(ShellModel(kick=eps), T, ns, nt, order, bits,
                                       return_cells=True)
        cell_rows = result.pop('cell_bounds', [])
        run_id = f"kick{eps}_T{T}_s{ns}_t{nt}_o{order}_p{bits}"
        result.update(run_id=run_id, elapsed_seconds=time.perf_counter()-tick)
        if cell_rows:
            write_csv(OUT/f'{run_id}_cells.csv', cell_rows)
        runs.append(result)
        print(run_id, result['certified_source'], result.get('work_upper'), flush=True)
        if (eps, T, ns, nt, order, bits) == ('.015', '4', 256, 512, 2, 128):
            chosen = result
    (OUT/'interval_runs.json').write_text(json.dumps(runs, indent=2)+'\n')
    references = []
    for eps, T, nodes, nt in [('.015', 4., 128, 2001), ('.015', 4., 256, 4001),
                              ('.015', 4., 512, 8001), ('.01', 12., 256, 12001),
                              ('.02', 4., 256, 4001)]:
        summary, trajectory = numerical_control(ShellModel(kick=eps), T, nodes, nt)
        references.append(summary)
        write_csv(OUT/f'reference_kick{eps}_T{T:g}_n{nodes}.csv', trajectory)
        print('reference', eps, T, nodes, summary['work_reference'], flush=True)
    (OUT/'numerical_references.json').write_text(json.dumps(references, indent=2)+'\n')
    controls = []
    for labels, dt in [(257, .002), (513, .001)]:
        summary, rows = tracer_control(ShellModel(kick='.015'), chosen, labels, dt)
        controls.append(summary)
        write_csv(OUT/f'tracers_n{labels}_dt{dt}.csv', rows)
        print('tracers', summary, flush=True)
    (OUT/'tracer_controls.json').write_text(json.dumps(controls, indent=2)+'\n')
    # Hash only this runner's outputs. Derived analysis/audit files from an
    # earlier execution must not create a stale or circular receipt on rerun.
    owned_outputs = ['interval_runs.json', 'numerical_references.json', 'tracer_controls.json']
    owned_outputs += [f"{r['run_id']}_cells.csv" for r in runs if 'p_lower' in r]
    owned_outputs += [f"reference_kick{r['kick']}_T{r['horizon']:g}_n{r['nodes']}.csv" for r in references]
    owned_outputs += [f"tracers_n{r['labels']}_dt{r['dt']}.csv" for r in controls]
    receipt = dict(elapsed_seconds=time.perf_counter()-start, python=platform.python_version(),
        source_sha256=hashes, interval_runs=len(runs), numerical_reference_runs=len(references),
        tracer_runs=len(controls), model=asdict(ShellModel(kick='.015')),
        output_sha256={name: hashlib.sha256((OUT/name).read_bytes()).hexdigest()
                       for name in sorted(owned_outputs)})
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('seconds', receipt['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
