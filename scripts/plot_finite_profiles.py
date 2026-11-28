"""Publication-exportable audit figure; all values read from saved results."""
from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/finite_profiles'
s=json.loads((OUT/'summary.json').read_text())
with (OUT/'kurth_trajectories.csv').open() as f:curves=list(csv.DictReader(f))
fig,ax=plt.subplots(2,2,figsize=(11.8,8),layout='constrained')
mom=list(csv.DictReader((OUT/'cutoff_moments.csv').open()))
ax[0,0].plot([float(x['cutoff_ratio']) for x in mom],[float(x['inertia_at_initial']) for x in mom],'o-',color='#2563a6')
ax[0,0].set(xscale='log',xlabel=r'Cutoff / scale, $\kappa$',ylabel=r'Second moment $I(s_0)$',title='A  Infinite-extent scaling has divergent kinetic cost')
rows=[x for x in s['cutoff']['outcomes'] if x['phase']=='pericentre'];rows.sort(key=lambda x:x['peak_bulk_fraction'])
eta=[x['peak_bulk_fraction'] for x in rows]
ax[0,1].plot(eta,[x['escape'] for x in rows],'o-',label='Per-orbit pericentre timing',color='#b34b32')
early={x['configuration']:x['escape'] for x in s['cutoff']['outcomes'] if x['phase']=='early'}
ax[0,1].plot(eta,[early[x['configuration']] for x in rows],'s--',label='Common early timing',color='#2563a6')
ax[0,1].set(xscale='log',ylim=(-.8,24.8),yticks=[0,6,12,18,24],xlabel=r'Peak minimum bulk kinetic energy / $|W_{g,0}|$',ylabel='Escapes among 24 selected orbits',title='B  Finite cutoff: kinetic budgets still allow escape')
ax[0,1].legend(fontsize=8,loc='upper left')
q=[x for x in curves if x['background']=='constant_lambda'];t=np.array([float(x['tau']) for x in q])
ax[1,0].plot(t,[float(x['scale']) for x in q],label='Self-consistent support radius',color='#2563a6',lw=1.6)
ax[1,0].plot(t,[float(x['tracer0']) for x in q],label='One independently integrated particle',color='#b34b32',lw=.8,alpha=.8)
ax[1,0].axhline(.6,color='black',ls='--',lw=1,label='Analytical all-future bound')
ax[1,0].set(xlabel=r'Time $\tau$',ylabel='Radius',ylim=(0,.64),title='C  Known Kurth family: all particles stay bounded')
ax[1,0].legend(fontsize=8,loc='lower right')
ax[1,1].plot(t,[float(x['cumulative_erosion']) for x in q],color='#b34b32')
ax[1,1].set(xlabel=r'Time $\tau$',ylabel=r'Cumulative enclosed-mass erosion $\mathcal{W}$',title='D  The finite-variation budget grows without bound')
for a in ax.flat:a.grid(alpha=.2);a.spines[['top','right']].set_visible(False)
fig.suptitle('Finite-energy profile audit and a self-consistent counter-benchmark',fontsize=15)
fig.savefig(ROOT/'figures/finite_profiles.png',dpi=170)
fig.savefig(ROOT/'figures/finite_profiles.pdf')
