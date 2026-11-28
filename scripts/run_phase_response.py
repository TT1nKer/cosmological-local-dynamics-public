"""Phase-preserving linear diagnostics and continuous-sheet force controls."""
from pathlib import Path
import csv
import hashlib
import json
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from cosmolocal.affine_source import sheet_mass, bulk_response
from cosmolocal.cold_shells import ShellModel, shell_fields

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/phase_response'


def run_case(labels=128, velocities=3, dt=.0005, horizon=2.4, scale=1., grid='uniform'):
    model = ShellModel(kick=str(.015*scale))
    s = np.linspace(0, 1, labels+1)
    if grid == 'cosine':
        s = (1-np.cos(np.pi*s))/2
    elif grid != 'uniform':
        raise ValueError('unknown label grid')
    x, w = leggauss(velocities)
    x, w = np.r_[-1., x, 1.], np.r_[0., w/2, 0.]
    # Zero-weight velocity endpoints are characteristics of the numerical
    # field: support probes, not additional mass or proof of true extrema.
    ss, eta, zeta = [q.reshape(labels+1, -1) for q in np.meshgrid(s, .005*scale*x, .0005*scale*x, indexing='ij')]
    ww = (w[:, None]*w[None, :]).ravel()
    dm = .5*np.diff(s)[:, None]*ww[None, :]
    r, _, j, _, _, v, _ = shell_fields(ss, model)
    v = v+eta
    j = j+zeta
    rinit = r.copy()
    steps = round(horizon/dt)
    dt = horizon/steps
    stride = max(1, steps//240)
    rows = []
    def force():
        m = .5+sheet_mass(r, dm)
        return j/r**3-m/r**2+r
    acc = force()
    gx, gw = leggauss(3)
    def energy(profile):
        total = 0.
        for node, weight in zip((gx+1)/2, gw/2):
            rq = r[:-1]*(1-node)+r[1:]*node
            vq = v[:-1]*(1-node)+v[1:]*node
            sq = ss[:-1]*(1-node)+ss[1:]*node
            jq = shell_fields(sq, model)[2]+zeta[:-1]
            total += np.sum(dm*weight*(vq*vq/2+jq/(2*rq*rq)-.5/rq-rq*rq/2))
        xx, A, mm = profile['radii'], profile['radial_density'], profile['cumulative_mass']
        h = np.diff(xx)
        log = np.log1p(h/xx[:-1])
        total -= np.sum(A*(mm[:-1]*log+A*(h-xx[:-1]*log)))
        return float(total)
    E0 = None
    minimum_slope = np.inf
    max_radius_error = max_bulk_error = mass_error = drift = 0.
    minimum_radius, maximum_radius = np.inf, -np.inf
    bulk = (s >= .1)&(s <= .9)
    for n in range(steps+1):
        if n % stride == 0 or n == steps:
            t = n*dt
            _, profile = sheet_mass(r, dm, return_profile=True)
            e = energy(profile)
            if E0 is None:
                E0 = e
            pred, _ = bulk_response(ss, eta, zeta, t, model)
            error = abs(r-pred)
            slope = np.diff(r, axis=0)/np.diff(s)[:, None]
            if r.min() <= .2:
                raise RuntimeError('numerical core overlap')
            minimum_slope = min(minimum_slope, float(slope.min()))
            max_radius_error = max(max_radius_error, float(error.max()))
            max_bulk_error = max(max_bulk_error, float(error[bulk].max()))
            mass_error = max(mass_error, profile['mass_balance_error'])
            drift = max(drift, abs(e-E0))
            minimum_radius, maximum_radius = min(minimum_radius, float(r.min())), max(maximum_radius, float(r.max()))
            mean = r@ww
            predmean = pred@ww
            rows.append(dict(time=t, min_same_stream_slope=float(slope.min()), min_radius=float(r.min()), max_radius=float(r.max()),
                radius_error=float(error.max()), interior_radius_error=float(error[bulk].max()),
                edge_radius_error=float(error[[0, -1]].max()), coherent_mean_error=float(abs(mean-predmean).max()),
                energy=e, energy_drift=abs(e-E0), mass_balance_error=profile['mass_balance_error']))
        if n == steps:
            break
        v += dt/2*acc
        r += dt*v
        acc = force()
        v += dt/2*acc
    summary = dict(labels=labels, velocity_nodes_per_axis=velocities, zero_weight_endpoint_probes=True,
        streams=(velocities+2)**2, horizon=horizon, dt=dt, scale=scale, label_grid=grid,
        minimum_sampled_same_stream_slope=minimum_slope, max_radius_error=max_radius_error,
        max_interior_radius_error=max_bulk_error, source_min_radius=minimum_radius,
        source_max_radius=maximum_radius, max_energy_drift=drift, max_mass_balance_error=mass_error,
        certificate=False, scope='Numerical continuous-label reconstruction, discrete velocity quadrature; no continuum or support certificate.')
    arrays = dict(s=s, radii=r, velocities=v, squared_angular_momentum=j, segment_masses=dm,
                  stream_weights=ww, eta=eta[0], zeta=zeta[0], initial_radii=rinit)
    return summary, rows, arrays


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    specs = [('steady', 64, 1, .001, 0., 'uniform'),
             ('coarse', 128, 3, .0005, 1., 'uniform'),
             ('medium', 256, 5, .0005, 1., 'uniform'),
             ('dt_control', 256, 5, .00025, 1., 'uniform'),
             ('fine', 512, 7, .00025, 1., 'uniform'),
             ('edge_resolved', 256, 5, .0005, 1., 'cosine')]
    specs += [(f'scale_{scale}', 256, 5, .0005, scale, 'cosine') for scale in (.5, .25, .125)]
    summaries, owned = [], []
    for name, ns, nv, dt, scale, grid in specs:
        then = time.perf_counter()
        q, rows, arrays = run_case(ns, nv, dt, scale=scale, grid=grid)
        q['name'] = name
        q['elapsed_seconds'] = time.perf_counter()-then
        summaries.append(q)
        csvname = name+'_timeseries.csv'
        with (OUT/csvname).open('w') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        npzname = name+'_final.npz'
        np.savez_compressed(OUT/npzname, **arrays)
        owned += [csvname, npzname]
        print(name, 'slope', q['minimum_sampled_same_stream_slope'], 'bulk', q['max_interior_radius_error'],
              'global', q['max_radius_error'], 'energy', q['max_energy_drift'], 'sec', q['elapsed_seconds'], flush=True)
    (OUT/'numerical_runs.json').write_text(json.dumps(summaries, indent=2)+'\n')
    scientific = [{k: v for k, v in q.items() if k != 'elapsed_seconds'} for q in summaries]
    (OUT/'scientific_summary.json').write_text(json.dumps(scientific, indent=2)+'\n')
    owned += ['scientific_summary.json']
    paths = ['src/cosmolocal/affine_source.py', 'src/cosmolocal/cold_shells.py', 'scripts/run_phase_response.py']
    receipt = dict(elapsed_seconds=time.perf_counter()-start,
        source_sha256={p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        output_sha256={p: hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned})
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print('elapsed', receipt['elapsed_seconds'], flush=True)


if __name__ == '__main__':
    main()
