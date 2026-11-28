"""Scientific figure for the first-pass launch-ensemble experiment."""
from pathlib import Path
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
data=json.loads((ROOT/'results/escape_population/experiment.json').read_text())
phi=np.array(data['phases'])
A=data['coefficient']
fig,ax=plt.subplots(1,3,figsize=(13.6,4.2),layout='constrained')
colors=['#28698b','#cc7a22','#7e4ca3']
for index,color in zip((0,2,4),colors):
    b=data['blocks'][index]
    eps=b['epsilon']
    values=[]
    for p in phi:
        row=next(x for x in b['runs'] if x['phase']==p and abs(x['deficit']-eps*A/2)<1e-14)
        values.append(row['gain']/eps)
    ax[0].plot(phi,values,color=color,label=fr'$\epsilon={eps:g}$')
ax[0].plot(phi,A*np.cos(phi),'k--',lw=1.2,label=r'$A\cos\phi$ (prediction)')
ax[0].set(xlabel='Arrival phase',ylabel=r'First-pass $\Delta E/\epsilon$',title='Full phase dependence')
ax[0].legend(fontsize=8,loc='lower center')
eps=np.array([b['epsilon'] for b in data['blocks']])
for i,q,color in zip(range(3),(.25,.5,.75),colors):
    f=[b['phase_fractions'][i]['fraction'] for b in data['blocks']]
    ax[1].plot(eps,f,'o-',color=color,label=f'q={q}')
    ax[1].axhline(np.arccos(q)/np.pi,color=color,ls='--',lw=1)
ax[1].set(xlabel=r'Source amplitude $\epsilon$',ylabel='First-pass escape fraction',
          title=r'Fixed scaled deficit $\delta=qA\epsilon$')
ax[1].legend(fontsize=8)
for i,beta,color in zip(range(3),(0,1,2),colors):
    f=[b['population'][i]['fraction'] for b in data['blocks']]
    pred=[b['population'][i]['prediction'] for b in data['blocks']]
    ax[2].loglog(eps,f,'o-',color=color,label=fr'$\beta={beta}$; exponent {beta+1}')
    ax[2].loglog(eps,pred,'--',color=color,lw=1)
ax[2].set(xlabel=r'Source amplitude $\epsilon$',ylabel='First-pass escape fraction',
          title=r'Fixed incoming density $h(\delta)\propto\delta^\beta$')
ax[2].legend(fontsize=8)
for axis in ax:
    axis.grid(alpha=.18)
fig.suptitle('Uniform arrival phases permit escape despite zero mean first-order work',fontsize=12)
for ext in ['png','svg']:
    path = ROOT/f'figures/escape_population.{ext}'
    fig.savefig(path,dpi=180)
    if ext == 'svg':
        path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
