"""Continuous-mass numerical challenges of the energy bootstrap, not proof inputs."""
from pathlib import Path
import csv
import hashlib
import json
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from cosmolocal.affine_source import sheet_mass
from cosmolocal.cold_shells import ShellModel, shell_fields
from run_warm_shell_enclosure import tracer_grid, write_csv, numerical_control

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/local_work'


def run_case(ns, nv, dt, bands, horizon=4.2):
    s = np.linspace(0, 1, ns+1)
    x, w = leggauss(nv); x, w = np.r_[-1., x, 1.], np.r_[0., w/2, 0.]
    ss, eta, zeta = [a.reshape(ns+1, -1) for a in np.meshgrid(s, .005*x, .0005*x, indexing='ij')]
    weights = (w[:, None]*w[None, :]).ravel()
    dm = .5*np.diff(s)[:, None]*weights[None, :]
    r0, _, j, _, _, u, _ = shell_fields(ss, ShellModel(kick='.015'))
    r, v, J = r0.copy(), u+eta, j+zeta
    band_index = np.minimum((ss*len(bands)).astype(int), len(bands)-1)
    lower = np.array([float(b["inner"]) for b in bands])[band_index]
    upper = np.array([float(b["outer"]) for b in bands])[band_index]
    min_band_margin = float(np.minimum(r-lower, upper-r).min())
    ri, vr, vt = tracer_grid()
    pos, vel = np.column_stack((ri, np.zeros_like(ri))), np.column_stack((vr, vt))
    maximum = ri.copy()
    steps = round(horizon/dt); dt = horizon/steps
    stride = max(1, steps//260)
    def forces():
        rt = np.linalg.norm(pos, axis=1)
        values, prof = sheet_mass(r, dm, np.r_[r.ravel(), rt], return_profile=True)
        radial = J/r**3-(.5+values[:r.size].reshape(r.shape))/r**2+r
        mass = .5*np.minimum((rt/.2)**3, 1.)+values[r.size:]
        return radial, (1-mass/rt**3)[:, None]*pos, prof
    gx, gw = leggauss(6)
    def diagnostics(prof):
        K = Q2 = I4 = I1 = plus = minus = energy = 0.
        for x, wgt in zip((gx+1)/2, gw/2):
            rq, vq, sq = r[:-1]*(1-x)+r[1:]*x, v[:-1]*(1-x)+v[1:]*x, ss[:-1]*(1-x)+ss[1:]*x
            rb = .35+.1*sq; mm = .5+.5*sq
            jj = mm*rb-rb**4+zeta[:-1]
            bi = np.minimum((sq*len(bands)).astype(int), len(bands)-1)
            Bs = np.array([float(b["outer"]) for b in bands])[bi]
            C = mm/rb-(Bs+rb)**2-.0005/rb**2
            xx = 1-rb/rq
            mass = wgt*dm
            K += np.sum(mass*vq*vq/2)
            Q2 += np.sum(mass*C*(xx-zeta[:-1]/(rb*rb*C))**2)
            I4 += np.sum(mass/rq**4); I1 += np.sum(mass/rq)
            plus += np.sum(mass*np.maximum(vq, 0)/rq**2)
            minus += np.sum(mass*np.maximum(-vq, 0)/rq**2)
            energy += np.sum(mass*(vq*vq/2+jj/(2*rq*rq)-.5/rq-rq*rq/2))
        xx, A, F = prof['radii'], prof['radial_density'], prof['cumulative_mass'][:-1]
        h = np.diff(xx); log = np.log1p(h/xx[:-1])
        energy -= np.sum(A*(F*log+A*(h-xx[:-1]*log)))
        return dict(kinetic=float(K), Q=float(np.sqrt(Q2)), inverse_fourth=float(I4),
            inverse_radius=float(I1), gross_plus=float(plus), gross_minus=float(minus), energy=float(energy))
    acc, qa, prof = forces(); rows = []
    minr, maxr = float(r.min()), float(r.max())
    for n in range(steps+1):
        if n % stride == 0 or n == steps:
            rows.append(dict(time=n*dt, min_radius=minr, max_radius=maxr, **diagnostics(prof)))
        if n == steps: break
        v += dt/2*acc; r += dt*v
        vel += dt/2*qa; pos += dt*vel
        acc, qa, prof = forces()
        v += dt/2*acc; vel += dt/2*qa
        maximum = np.maximum(maximum, np.linalg.norm(pos, axis=1))
        minr, maxr = min(minr, float(r.min())), max(maxr, float(r.max()))
        min_band_margin = min(min_band_margin, float(np.minimum(r-lower, upper-r).min()))
    ts = np.array([q['time'] for q in rows])
    summary = dict(labels=ns, velocity_nodes_per_axis=nv, zero_weight_endpoint_probes=True,
        dt=dt, horizon=horizon, source_min_radius=minr, source_max_radius=maxr,
        min_numerical_band_margin=min_band_margin,
        gross_plus_sampled_quadrature=float(np.trapezoid([q['gross_plus'] for q in rows], ts)),
        gross_minus_sampled_quadrature=float(np.trapezoid([q['gross_minus'] for q in rows], ts)),
        max_energy_drift=max(abs(q['energy']-rows[0]['energy']) for q in rows),
        scope='Numerical affine-label/discrete-velocity field; sampled current quadrature is not a certificate.')
    tracers = [dict(index=i, max_radius=float(value)) for i, value in enumerate(maximum)]
    return summary, rows, tracers, dict(s=s, radii=r, velocities=v, J=J, segment_masses=dm, stream_weights=weights)


def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--solver', choices=['particle','affine'])
    parser.add_argument('--level', choices=['medium','fine'])
    args=parser.parse_args()
    start=time.perf_counter();summaries=[];owned=[]
    bands=json.loads((OUT/'trial_bands.json').read_text())
    source=json.loads((OUT/'main_4.2_source.json').read_text())
    for name, ns, nv, dt in [('medium',256,5,.0005),('fine',512,7,.00025)]:
        for solver in ['particle','affine']:
            if args.solver and solver!=args.solver: continue
            if args.level and name!=args.level: continue
            if solver=='particle':
                q,rows,tracers=numerical_control(ShellModel(kick='.015'),4.2,.005,.0005,ns,nv,dt,source)
            else:
                q,rows,tracers,arrays=run_case(ns,nv,dt,bands)
                fn=f'{solver}_{name}_final.npz';np.savez_compressed(OUT/fn,**arrays);owned.append(fn)
            q.update(name=name,solver=solver);summaries.append(q)
            for suffix,data in [('timeseries',rows),('tracers',tracers)]:
                fn=f'{solver}_{name}_{suffix}.csv';write_csv(OUT/fn,data);owned.append(fn)
            print(json.dumps(q),flush=True)
    summary_file=f'numerical_{args.solver}_{args.level}_runs.json'
    (OUT/summary_file).write_text(json.dumps(summaries,indent=2)+'\n');owned.append(summary_file)
    paths=['scripts/run_local_controls.py','scripts/run_warm_shell_enclosure.py',
           'src/cosmolocal/warm_shells.py','src/cosmolocal/affine_source.py','src/cosmolocal/cold_shells.py']
    receipt=dict(elapsed_seconds=time.perf_counter()-start,
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        input_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in ['trial_bands.json','main_4.2_source.json']},
        output_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned})
    (OUT/f'numerical_{args.solver}_{args.level}_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__': main()
