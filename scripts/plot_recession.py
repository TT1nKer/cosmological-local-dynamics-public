from pathlib import Path
import sys,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.recession import companion_integral_upper

rows=list(csv.DictReader((ROOT/'results/recession/coverage.csv').open()))
fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.7),layout='constrained',gridspec_kw={'width_ratios':[1.25,1]})
labels=['Isolated','Prescribed recession','Reciprocal pair','More massive companion','Pair + state/mass errors','Slower recession']
bars=ax.barh(labels,[int(r['certified']) for r in rows],color=['#8794a2','#7aa4a0','#166b70','#166b70','#166b70','#7aa4a0'])
ax.bar_label(bars,padding=4,fontsize=9);ax.invert_yaxis();ax.set_xlim(0,1024)
ax.set_xlabel('All-future positive states (of 1,024)')
ax.set_title('Conditional model guarantees')
times=np.linspace(0,12,300)
for gamma,label in [(1.,'Prescribed rate 1'),(.8339178333414132,'Pair lower rate 0.834'),(.1,'Slow rate 0.1')]:
    tail=np.array([companion_integral_upper(.8,1,float(distance),gamma)
                   for distance in 3*np.exp(gamma*times)])
    total=companion_integral_upper(.8,1,3,gamma)
    bx.semilogy(times,tail/total,label=label)
bx.set(xlabel='Time in reference units',ylabel='Fraction of force budget remaining',ylim=(1e-16,1.5),
       title='The infinite tail is included analytically')
bx.legend(fontsize=8,loc='lower left')
for axis in [ax,bx]:
    axis.spines[['top','right']].set_visible(False);axis.grid(axis='x',alpha=.16);axis.set_axisbelow(True)
fig.savefig(ROOT/'figures/recession_coverage.png',dpi=180)
fig.savefig(ROOT/'figures/recession_coverage.pdf')
