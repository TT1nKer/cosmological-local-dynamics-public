"""Exact external-curvature check; does not reclassify any finite-size halo."""
from pathlib import Path
import sys,json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.kottler import outgoing_tide
from cosmolocal.model import physical_scales

OUT=ROOT/'results/kottler';OUT.mkdir(parents=True,exist_ok=True)
eps=physical_scales()['epsilon']
cases=[('fiducial_companion',eps**1.5,3*np.sqrt(eps)),
       ('massive_companion',10*eps**1.5,5*np.sqrt(eps)),
       ('compact_control',.001,.3),('stronger_control',.02,.8)]
rows=[];trajectories=[]
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.5,4.3),layout='constrained')
for name,eta,rho0 in cases:
    run=outgoing_tide(eta,rho0);sol=run.pop('solution');row=dict(case=name,**run);rows.append(row)
    times=np.linspace(0,12,601);state=sol.sol(times);rho=rho0*np.exp(state[0]);norm=2*eta/rho**3
    for t,r,w,q,u in zip(times,rho,state[1],state[2],state[3]):
        trajectories.append(dict(case=name,tau=t,rho=r,radial_log_rate=w,integrated_weyl_norm=q,
                                  outgoing_coordinate=u,weyl_norm=2*eta/r**3))
    line=ax.semilogy(times,rho/run['cosmological_horizon'],label=name.replace('_',' '))[0]
    crossing=run['horizon_crossing_tau'];ax.plot(crossing,1,'o',color=line.get_color(),markersize=4)
    bx.semilogy(times,norm,color=line.get_color())
    bx.plot(crossing,run['weyl_norm_at_horizon'],'o',color=line.get_color(),markersize=4)
    assert run['minimum_exponential_radius_ratio']>=1-1e-12
    assert run['weyl_integral_quadrature']<run['weyl_integral_analytical_upper']
    assert abs(run['integrated_to_end']-run['weyl_integral_quadrature'])<run['remaining_integral_upper']+2e-12
for name,data in [('summary.csv',rows),('trajectories.csv',trajectories)]:
    with (OUT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
ax.axhline(1,color='#555555',ls='--',lw=1);ax.set(xlabel='Proper time in Hubble units',ylabel='Areal radius / cosmological horizon',title='Outgoing geodesics cross the horizon')
ax.legend(fontsize=8,loc='lower right')
bx.set(xlabel='Proper time in Hubble units',ylabel='External Weyl tidal norm / H²',title='Local external curvature stays finite')
for axis in (ax,bx):
    axis.spines[['top','right']].set_visible(False);axis.grid(alpha=.18)
fig.savefig(ROOT/'figures/kottler_curvature.png',dpi=180)
fig.savefig(ROOT/'figures/kottler_curvature.pdf')
summary=dict(date='2026-11-06',cases=rows,number_crossing_horizon=sum(r['horizon_crossing_tau'] is not None for r in rows),
    maximum_scaled_geodesic_energy_residual=max(r['scaled_energy_residual'] for r in rows),
    scope='Exact single-centre Kottler curvature and infinitesimal radial geodesic deviation; no finite-size self-gravitating system theorem')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
