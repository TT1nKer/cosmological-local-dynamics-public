"""Real down-weighting outcomes beside the range produced by noise-only twins."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from comet_cohort_data import ROOT, load

INK, MUTED, GRID, TWIN = "#191919", "#666666", "#e6e6e6", "#8a8a8a"
PANELS = [("gain", "Practical improvements", "#257de0"), ("harm", "Practical harms", "#f47230")]
ARCS = [("short", "34"), ("inner", "55"), ("primary", "82")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant", default="gaussian")
    args = parser.parse_args()
    summary = load(ROOT/"results/comet_weighting_twins"/args.variant/"summary.json")
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 4.3), sharey=True)
    for ax, (key, title, color) in zip(axes, PANELS):
        for x, (arc, _) in enumerate(ARCS):
            s = summary[arc]
            n = s["n"]
            low, mid, high = (100*v/n for v in s["twin_cohorts"][key+"_q025_q50_q975"])
            ax.plot([x-.13, x-.13], [low, high], color=TWIN, lw=2, solid_capstyle="round", zorder=2)
            ax.scatter(x-.13, mid, s=46, color=TWIN, edgecolor="white", linewidth=1.5, zorder=3)
            real = s["real"][key]
            ax.scatter(x+.13, 100*real/n, s=80, color=color, edgecolor="white", linewidth=1.5, zorder=4)
            ax.annotate(f"{real}/{n}", (x+.13, 100*real/n), xytext=(9, 0), textcoords="offset points",
                        va="center", fontsize=9.5, color=INK)
        ax.set_title(title, loc="left", fontsize=11.5, fontweight="bold", color=INK)
        ax.set_xticks(range(len(ARCS)), [d for _, d in ARCS])
        ax.set_xlim(-.5, len(ARCS)-.3)
        ax.set_ylim(0, 50)
        ax.set_xlabel("Days of early observations used", color=MUTED, fontsize=9.5)
        ax.yaxis.grid(True, color=GRID, lw=.8)
        ax.set_axisbelow(True)
        ax.tick_params(colors=MUTED, length=0, labelsize=9.5)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
    axes[0].set_ylabel("Share of comets (%)", color=MUTED, fontsize=9.5)
    first = summary["short"]
    y = 100*first["twin_cohorts"]["gain_q025_q50_q975"][0]/first["n"]
    label = {"permute": "own residuals at random times:", "gaussian": "noise-only twins:"}.get(args.variant, "scaled noise-only twins:")
    axes[0].annotate(label+"\nmedian and central 95%", (-.13, y), xytext=(-.42, 1.2), fontsize=8.6,
                     color=MUTED, va="bottom", arrowprops={"arrowstyle": "-", "color": TWIN, "lw": .8})
    axes[0].annotate("real comets", (.13, 100*first["real"]["gain"]/first["n"]), xytext=(-.3, 44), fontsize=8.6,
                     color=MUTED, arrowprops={"arrowstyle": "-", "color": TWIN, "lw": .8})
    fig.tight_layout()
    out = ROOT/"figures"/("comet_noise_twins.png" if args.variant == "gaussian" else f"comet_noise_twins_{args.variant}.png")
    fig.savefig(out, dpi=180, facecolor="white")
    print(out)


if __name__ == "__main__":
    main()
