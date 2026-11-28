"""Keep exact rank rearrangement in a frozen-coefficient reference model.

Comparisons are numerical. This model repairs the leading edge term but does
not furnish a nonlinear continuum error bound for the physical source.
"""
from pathlib import Path
import csv
import hashlib
import json
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from cosmolocal.affine_source import sheet_mass
from cosmolocal.cold_shells import ShellModel, shell_fields

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/phase_response'


def reference_case(case):
    meta = next(q for q in json.loads((OUT/'numerical_runs.json').read_text()) if q['name'] == case)
    old = np.load(OUT/(case+'_final.npz'))
    s, r0, dm = old['s'], old['initial_radii'], old['segment_masses']
    eta, zeta = old['eta'][None, :], old['zeta'][None, :]
    ss = np.broadcast_to(s[:, None], r0.shape)
    model = ShellModel(kick=str(.015*meta['scale']))
    _, _, _, _, wc2, u, _ = shell_fields(ss, model)
    r, v = r0.copy(), u+eta
    steps = round(meta['horizon']/meta['dt'])
    dt = meta['horizon']/steps
    stride = max(1, steps//240)
    def force():
        return -wc2*(r-r0)-(sheet_mass(r, dm)-.5*ss)/r0**2+zeta/r0**3
    gx, gw = leggauss(3)
    def energy(profile):
        value = linear = 0.
        for x, w in zip((gx+1)/2, gw/2):
            sq = ss[:-1]*(1-x)+ss[1:]*x
            rq = r[:-1]*(1-x)+r[1:]*x
            vq = v[:-1]*(1-x)+v[1:]*x
            rq0 = .35+.1*sq
            wq2 = (.5+.5*sq)/rq0**3-4
            dq = rq-rq0
            value += np.sum(w*dm*(rq0*rq0*(vq*vq+wq2*dq*dq)/2-zeta*dq/rq0))
            linear += np.sum(w*dm*.5*(sq-.5)*rq)
        x, A, F = profile['radii'], profile['radial_density'], profile['cumulative_mass'][:-1]
        h = np.diff(x)
        pair = .5*np.sum(F*(.5-F)*h+A*(.5-2*F)*h*h/2-A*A*h**3/3)
        return float(value+pair-linear), float(pair-linear)
    acc = force()
    rows = []
    initial = None
    for n in range(steps+1):
        if n % stride == 0 or n == steps:
            _, prof = sheet_mass(r, dm, return_profile=True)
            E, crossing = energy(prof)
            if initial is None:
                initial = E
            rows.append(dict(time=n*dt, reference_energy=E, energy_drift=E-initial,
                crossing_energy=crossing, min_radius=float(r.min()), max_radius=float(r.max()),
                max_displacement=float(abs(r-r0).max()),
                min_same_stream_slope=float((np.diff(r,axis=0)/np.diff(s)[:,None]).min())))
        if n == steps:
            break
        v += dt/2*acc
        r += dt*v
        acc = force()
        v += dt/2*acc
    bulk = (s >= .1)&(s <= .9)
    error = abs(r-old['radii'])
    summary = dict(name=case, scale=meta['scale'], horizon=meta['horizon'], dt=dt,
        final_radius_error=float(error.max()), final_bulk_radius_error=float(error[bulk].max()),
        final_velocity_error=float(abs(v-old['velocities']).max()),
        max_reference_energy_drift=max(abs(q['energy_drift']) for q in rows),
        min_crossing_energy=min(q['crossing_energy'] for q in rows),
        certified_source=False, scope='Paired numerical reference comparison at the final time; no nonlinear error enclosure.')
    return summary, rows, dict(radii=r, velocities=v, s=s)


def main():
    start = time.perf_counter()
    summaries, owned = [], []
    cases = ('medium', 'dt_control', 'edge_resolved', 'scale_0.5', 'scale_0.25', 'scale_0.125')
    for case in cases:
        q, rows, arrays = reference_case(case)
        summaries.append(q)
        filename = 'reference_'+case+'_timeseries.csv'
        with (OUT/filename).open('w') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        npzname = 'reference_'+case+'_final.npz'
        np.savez_compressed(OUT/npzname, **arrays)
        owned += [filename, npzname]
        print(case, 'radius error', q['final_radius_error'], 'bulk', q['final_bulk_radius_error'],
              'energy drift', q['max_reference_energy_drift'], flush=True)
    (OUT/'rank_reference_runs.json').write_text(json.dumps(summaries, indent=2)+'\n')
    owned.append('rank_reference_runs.json')
    sources = ['scripts/run_edge_reference.py', 'src/cosmolocal/affine_source.py', 'src/cosmolocal/cold_shells.py']
    inputs = ['numerical_runs.json']+[case+'_final.npz' for case in cases]
    receipt = dict(elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in sources},
        input_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in inputs},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned})
    (OUT/'rank_reference_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('elapsed', receipt['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
