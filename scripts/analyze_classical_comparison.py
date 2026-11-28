"""Plot coverage and classifier cost without mixing different guarantees."""
from pathlib import Path
import hashlib
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/classical_comparison'


def main():
    runs = json.loads((OUT/'runs.json').read_text())
    selected = [q for q in runs if q['radial_cells'] == 2048 and q['source_name'] != 'fine_1']
    selected.sort(key=lambda x: float(x['horizon']))
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1), constrained_layout=True)
    ax = axes[0]
    T = [float(q['horizon']) for q in selected]
    ax.plot(T, [q['classical_count'] for q in selected], 'o-', color='#147d64', label='Energy barrier + travel time')
    ax.plot(T, [q['boundary_barriers']+q['interior_barriers'] for q in selected], 's--', color='#d08626', label='Energy barriers only')
    ax.plot(T, [q['prior_count'] for q in selected], 'x:', color='#626b78', label='Prior fixed-boundary test')
    for t, q in zip(T, selected):
        ax.annotate(str(q['classical_count']), (t, q['classical_count']), xytext=(0, 9), textcoords='offset points', ha='center')
    ax.set(xlabel='Horizon T (model time)', ylabel='Certified initial states / 2907',
           title='Same source information at each horizon', xticks=T, ylim=(1180, 2620))
    ax.legend(fontsize=8, loc='upper right')
    ax.grid(alpha=.15)
    ax = axes[1]
    q = next(q for q in runs if q['name'] == 'main_1_r2048_p128')
    ax.scatter([q['old_classifier_seconds']], [q['prior_count']], color='#626b78', marker='x', s=60, label='Prior test')
    sub = [q for q in runs if q['source_name'] == 'main_1' and q['precision_bits'] == 128]
    ax.plot([q['classical_classifier_seconds'] for q in sub], [q['classical_count'] for q in sub], 'o-', color='#147d64', label='Classical comparison')
    for q in sub:
        ax.annotate(f"{q['radial_cells']} cells", (q['classical_classifier_seconds'], q['classical_count']),
                    xytext=(-4, 10), textcoords='offset points', ha='right', fontsize=9)
    ax.set(xlabel='Classifier time (seconds; logarithmic scale)', ylabel='Certified initial states / 2907',
           title='Coverage has a computational cost (T = 1)', ylim=(1245, 1325), xscale='log')
    ax.legend(fontsize=8, loc='lower right')
    ax.grid(alpha=.15)
    fig.suptitle('Classical finite-time comparison — fixed warm widths, verified source budget', fontsize=12)
    paths = []
    for suffix in ('png', 'svg'):
        path = ROOT/f'figures/classical_comparison.{suffix}'
        fig.savefig(path, dpi=180, metadata={'Date': None} if suffix == 'svg' else {})
        paths.append(path)
    plt.close(fig)
    receipt = dict(source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        input_sha256=hashlib.sha256((OUT/'runs.json').read_bytes()).hexdigest(),
        output_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        cost_scope='Classifier timings only. Both consume the same precomputed source/work proof.')
    (OUT/'analysis_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')


if __name__ == '__main__':
    main()
