"""Plot recorded data only; never regenerates the numerical experiments."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
rows=list(csv.DictReader((ROOT/'results/coupled/coverage.csv').open()))
labels=['Isolated','Far companion','Near companion','Massive companion','Near, 5 times longer','State + mass errors','Errors + mass loss']
fig,ax=plt.subplots(figsize=(10,5.7),layout='constrained')
y=np.arange(len(rows));height=.24
for offset,(field,label,color) in enumerate([
    ('amplitude','Separate work and torque','#8097ad'),
    ('coupled','Joint energy and angular momentum','#dfad55'),
    ('coupled_barrier','Joint quantity + radial work bound','#166b70')]):
    values=[int(r[field]) for r in rows]
    bars=ax.barh(y+(offset-1)*height,values,height=height,label=label,color=color)
    ax.bar_label(bars,padding=3,fontsize=8)
ax.set(yticks=y,yticklabels=labels,xlim=(0,1024),xlabel='States with a sufficient retention guarantee (of 1,024)',
       title='Keeping spatial correlations strengthens the guarantee')
ax.invert_yaxis();ax.set_axisbelow(True);ax.grid(axis='x',alpha=.18)
ax.spines[['top','right']].set_visible(False)
ax.legend(loc='lower right',fontsize=8,framealpha=.96)
fig.savefig(ROOT/'figures/companion_coverage.png',dpi=180)
fig.savefig(ROOT/'figures/companion_coverage.pdf')
