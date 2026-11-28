"""Run the signed-force enclosure and separately labelled numerical controls."""
from pathlib import Path
import csv,hashlib,json,platform,time
import numpy as np
from numpy.polynomial.legendre import leggauss
from cosmolocal.cold_shells import ShellModel,shell_fields,certify_tracers
from cosmolocal.warm_shells import validate_warm_source,ranked_mass,pair_energy
from cosmolocal.warm_volterra import validate_volterra_source
from cosmolocal.current_reconstruction import affine_sheet_current
from run_warm_shell_enclosure import tracer_grid,numerical_control,write_csv
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/warm_volterra'


def flux_control(labels,velocities,dt,samples=200):
    model=ShellModel(kick='.015'); z=model.numbers();T=1.
    s=np.linspace(0,1,labels+1);x,w=leggauss(velocities)
    ss,eta,zeta=[v.reshape(labels+1,-1) for v in np.meshgrid(s,.005*x,.0005*x,indexing='ij')]
    ww=(w[:,None]*w[None,:]/4).ravel()
    r,m,j,_,_,u,_=shell_fields(ss,model);v=u+eta;j=j+zeta
    node=np.ones(labels+1)/labels;node[[0,-1]]/=2
    weights=z['shell_mass']*node[:,None]*ww
    dm=np.broadcast_to(z['shell_mass']/labels*ww,(labels,velocities**2)).copy()
    def force():
        mass=ranked_mass(r.ravel(),weights.ravel(),z['core_mass']).reshape(r.shape)
        return j/r**3-mass/r**2+z['alpha']*r
    steps=round(T/dt);dt=T/steps;stride=steps//samples
    if steps%samples:raise ValueError('time sampling must divide steps')
    E0=pair_energy(r.ravel(),v.ravel(),j.ravel(),weights.ravel(),model)
    acc=force();rows=[];minimum_slope=np.inf;energy_drift=0.
    for n in range(steps+1):
        if n%stride==0:
            f=affine_sheet_current(r,v,dm)
            f.update(time=n*dt,source_min=float(r.min()),source_max=float(r.max()))
            rows.append(f)
            minimum_slope=min(minimum_slope,float(np.diff(r,axis=0).min()*labels))
            energy_drift=max(energy_drift,abs(pair_energy(r.ravel(),v.ravel(),j.ravel(),weights.ravel(),model)-E0))
        if n==steps:break
        v+=dt/2*acc;r+=dt*v;acc=force();v+=dt/2*acc
        if r.min()<=.2:raise RuntimeError('numerical core overlap')
    times=np.array([q['time'] for q in rows])
    vals={k:float(np.trapezoid([q[k] for q in rows],times)) for k in ('net_positive','gross_positive','signed')}
    return dict(labels=labels,velocity_nodes=velocities,particle_count=r.size,dt=dt,samples=samples,
        reconstructed_work=vals,min_sampled_same_stream_slope=minimum_slope,max_energy_drift=float(energy_drift),
        scope='Affine-sheet numerical reconstruction only; no continuum current-error enclosure.'),rows


def stationary_control(n,velocities=32):
    rr=np.linspace(.05,1,n+1)
    # Semicircle radial marginal of the exact stationary Kurth distribution.
    k=np.arange(1,velocities+1);zz=np.cos(k*np.pi/(velocities+1));ww=2/(velocities+1)*np.sin(k*np.pi/(velocities+1))**2
    # Enforce exactly paired binary64 data, rather than near-symmetric trig values.
    zz[-velocities//2:]=-zz[:velocities//2][::-1]
    ww[-velocities//2:]=ww[:velocities//2][::-1]
    r=np.broadcast_to(rr[:,None],(n+1,velocities));v=np.sqrt(1-r*r)*zz
    dm=np.diff(rr**3)[:,None]*ww
    q=affine_sheet_current(r,v,dm)
    a=.05;exact=.5-(a*np.sqrt(1-a*a)+np.arcsin(a))/np.pi
    return dict(radial_cells=n,velocity_nodes=velocities,inner_cutoff=a,**q,
        exact_truncated_gross=exact,gross_error=q['gross_positive']-exact,
        scope='Known stationary source at one instant; symmetry cancels reconstructed current.')


def main():
    OUT.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    model=ShellModel(kick='.015');runs=[]
    specs=[('coarse_1_failed','1',128,512,128),('medium_1','1',128,1024,128),
        ('main_1','1',256,1024,128),('fine_1','1',256,2048,128),
        ('precision_192','1',128,1024,192),('same_horizon_.25','.25',128,256,128),
        ('horizon_.5','.5',128,512,128),('horizon_.75','.75',128,768,128),
        ('horizon_1.05_failed','1.05',128,1024,128),('horizon_1.25_failed','1.25',128,1024,128),
        ('one_period_failed','2.4',128,1024,128)]
    for name,T,S,N,P in specs:
        q=validate_volterra_source(model,horizon=T,s_cells=S,time_cells=N,precision=P)
        q['name']=name
        if 'work_upper' in q:q['certified_count']=int(certify_tracers(*tracer_grid(),q)['certified'].sum())
        runs.append(q);print(name,q['reason'],q.get('radius_error_upper'),q.get('work_upper'),q.get('certified_count'),flush=True)
    (OUT/'interval_runs.json').write_text(json.dumps(runs,indent=2)+'\n')
    mainproof=next(q for q in runs if q['name']=='main_1')
    legacy=validate_warm_source(model,horizon='1',radial_width='.005',angular_width='.0005',tube='.005',integrate_work=False)
    (OUT/'legacy_same_horizon.json').write_text(json.dumps(legacy,indent=2)+'\n')
    controls=[]
    for name,ns,nv,dt in [('coarse',128,3,.0005),('medium',256,5,.00025),('dt_control',256,5,.000125),('fine',512,7,.000125)]:
        q,rows,tr=numerical_control(model,1.,.005,.0005,ns,nv,dt,mainproof)
        q['name']=name;controls.append(q)
        write_csv(OUT/(name+'_timeseries.csv'),rows);write_csv(OUT/(name+'_tracers.csv'),tr)
        print('particle_control',name,q['gross_work_reference'],q['certified_crossings'],flush=True)
    (OUT/'numerical_controls.json').write_text(json.dumps(controls,indent=2)+'\n')
    flux=[]
    for name,ns,nv,dt,samples in [('coarse',128,3,.0005,200),('medium',256,5,.00025,200),
        ('dt_control',256,5,.000125,200),('time_sampling',256,5,.00025,400),('fine',512,7,.000125,400)]:
        q,rows=flux_control(ns,nv,dt,samples);q['name']=name;flux.append(q)
        write_csv(OUT/('flux_'+name+'.csv'),rows)
        print('flux_control',name,q['reconstructed_work'],flush=True)
    (OUT/'flux_controls.json').write_text(json.dumps(flux,indent=2)+'\n')
    stationary=[stationary_control(n) for n in (64,128,256,512)]
    (OUT/'stationary_flux_controls.json').write_text(json.dumps(stationary,indent=2)+'\n')
    sources=['src/cosmolocal/warm_volterra.py','src/cosmolocal/current_reconstruction.py',
        'src/cosmolocal/warm_shells.py','src/cosmolocal/cold_shells.py',
        'scripts/run_warm_volterra.py','scripts/run_warm_shell_enclosure.py']
    import scipy,flint
    owned_names=['interval_runs.json','legacy_same_horizon.json','numerical_controls.json',
        'flux_controls.json','stationary_flux_controls.json']
    owned_names += [name+suffix for name in ('coarse','medium','dt_control','fine')
                    for suffix in ('_timeseries.csv','_tracers.csv')]
    owned_names += ['flux_'+name+'.csv' for name in ('coarse','medium','dt_control','time_sampling','fine')]
    owned=[OUT/name for name in sorted(owned_names)]
    receipt=dict(elapsed_seconds=time.perf_counter()-start,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,flint=flint.__version__,
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in sources},
        output_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in owned},
        certificate_inputs='Analytic decimal model only; particle and reconstructed-current controls are not proof inputs.')
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('elapsed',receipt['elapsed_seconds'],flush=True)


if __name__=='__main__':main()
