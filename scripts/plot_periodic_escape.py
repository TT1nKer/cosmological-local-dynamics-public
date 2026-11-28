"""Standalone scientific figure from saved proof and numerical artifacts."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/periodic_escape'
q = json.loads((OUT/'point_128.json').read_text())['values']
mid = lambda k: (q[k]['lower']+q[k]['upper'])/2
data = np.genfromtxt(OUT/'tight_trajectory.csv', delimiter=',', names=True)
numeric = json.loads((OUT/'numerical_controls.json').read_text())
A = json.loads((OUT/'small_amplitude_128.json').read_text())['values']['coefficient']['lower']
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(2, 2, figsize=(11.3, 7.4), constrained_layout=True)
t = data['t']
ax[0, 0].fill_between(t, mid('source_min'), mid('source_max'), color='#168a82', alpha=.12,
                      label='Proved source range for all time')
ax[0, 0].plot(t, data['R'], color='#168a82', label='Periodic source radius')
ax[0, 0].plot(t, data['r'], color='#c75422', label='Escaping tracer')
ax[0, 0].axvline(mid('exit_time'), color='gray', ls=':', lw=1)
ax[0, 0].set(xlabel='Time', ylabel='Radius', title='A  Source stays bounded; tracer escapes')
ax[0, 0].legend(fontsize=8, loc='upper left')
ax[0, 1].plot(t, data['energy'], color='#c75422', label='Tracer energy')
ax[0, 1].axhline(mid('outer_barrier'), color='#293d57', ls='--', label='Exterior escape barrier')
ax[0, 1].axhline(mid('initial_energy'), color='gray', ls=':', label='Same launch in any frozen snapshot')
ax[0, 1].axvspan(mid('entry_time'), mid('exit_time'), color='#168a82', alpha=.12,
                  label='Inside source')
ax[0, 1].set(xlabel='Time', ylabel='Specific energy', title='B  One passage supplies the escape energy')
ax[0, 1].legend(fontsize=8, loc='lower right')
for sign, color, label in [(1, '#c75422', 'Chosen phase: heating'), (-1, '#3265a1', 'Reversed phase: cooling')]:
    cases = sorted([x for x in numeric['small_amplitude'] if x['phase_sign'] == sign], key=lambda x: x['epsilon'])
    ax[1, 0].plot([x['epsilon'] for x in cases], [x['gain_over_epsilon'] for x in cases],
                  'o-', color=color, label=label)
    ax[1, 0].axhline(sign*A, color=color, ls=':', lw=1)
ax[1, 0].set(xscale='log', xlabel='Source amplitude parameter epsilon',
              ylabel='First-pass energy gain / epsilon', title='C  Small-amplitude work approaches ±6.87452')
ax[1, 0].legend(fontsize=8, loc='center left')
labels = ['Initial barrier margin', 'Exit energy excess']
point = [q[k]['lower'] for k in ('initial_gap', 'escape_gap')]
box = json.loads((OUT/'box_4096.json').read_text())['values']
box_values = [box[k]['lower'] for k in ('initial_gap', 'escape_gap')]
x = np.arange(2)
ax[1, 1].bar(x-.17, point, .32, color='#293d57', label='Exact initial point')
ax[1, 1].bar(x+.17, box_values, .32, color='#168a82', label='Entire initial box: rigorous lower bound')
ax[1, 1].set(xticks=x, xticklabels=labels, ylabel='Certified positive margin',
              title='D  Whole-box proof survives uncertainty')
ax[1, 1].legend(fontsize=8, loc='upper right')
for axis in ax.flat:
    axis.grid(alpha=.16)
    axis.set_axisbelow(True)
fig.suptitle('A self-consistent periodic Kurth source can eject frozen-bound tracers', fontsize=14)
fig.savefig(ROOT/'figures/periodic_escape.png', dpi=180)
fig.savefig(ROOT/'figures/periodic_escape.svg')
print('Saved figures/periodic_escape.png and .svg')
