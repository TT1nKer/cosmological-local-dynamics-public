"""Practical gains and harms in the three comet samples, with the noise-only range where it has been run."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from comet_cohort_data import ROOT, load, namefile
from comet_cohort_summary import contrast, proportion

INK, MUTED, GRID, TWIN = "#191919", "#666666", "#e6e6e6", "#8a8a8a"
KINDS = [("gain", "Practical improvements", "#257de0"), ("harm", "Practical harms", "#f47230")]
SAMPLES = [("comet_weighting", "", "First sample\n2018–2023"),
           ("comet_weighting_replication", "replication_", "Replication\n2018–2024"),
           ("comet_weighting_extension", "extension_", "Extension\n2010–2017")]
ARCS = [("primary", "first 82 days used"), ("short", "first 34 days used")]


def counts(folder, arc):
    roster = load(ROOT/"results"/folder/"roster.json")
    rows = []
    for des in roster["selected"]:
        score = load(ROOT/"results"/folder/"scores"/(namefile(des)+".json.gz"))
        if arc in score:
            e = score[arc]["estimators"]
            rows.append(contrast(e["ordinary"]["median"], e["downweight"]["median"]))
    return {"n": len(rows), "gain": sum(r["practical_gain"] for r in rows), "harm": sum(r["practical_harm"] for r in rows)}


def main():
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.6), sharey=True, sharex=True)
    for row, (arc, arc_title) in enumerate(ARCS):
        for col, (key, title, color) in enumerate(KINDS):
            ax = axes[row, col]
            for x, (folder, prefix, label) in enumerate(SAMPLES):
                c = counts(folder, arc)
                n, k = c["n"], c[key]
                low, high = (100*v for v in proportion(k, n)["wilson95"])
                ax.plot([x+.13, x+.13], [low, high], color=color, lw=2, solid_capstyle="round", zorder=3)
                ax.scatter(x+.13, 100*k/n, s=80, color=color, edgecolor="white", linewidth=1.5, zorder=4)
                ax.annotate(f"{k}/{n}", (x+.13, 100*k/n), xytext=(9, 0), textcoords="offset points",
                            va="center", fontsize=9.5, color=INK)
                twin = ROOT/"results/comet_weighting_twins"/(prefix+"gaussian")/"summary.json"
                if twin.exists():
                    s = load(twin)[arc]
                    a, m, b = (100*v/s["n"] for v in s["twin_cohorts"][key+"_q025_q50_q975"])
                    ax.plot([x-.13, x-.13], [a, b], color=TWIN, lw=2, solid_capstyle="round", zorder=2)
                    ax.scatter(x-.13, m, s=46, color=TWIN, edgecolor="white", linewidth=1.5, zorder=3)
            ax.set_title(f"{title}, {arc_title}", loc="left", fontsize=10.5, fontweight="bold", color=INK)
            ax.set_xticks(range(len(SAMPLES)), [s[2] for s in SAMPLES])
            ax.set_xlim(-.5, len(SAMPLES)-.25)
            ax.set_ylim(0, 60)
            ax.yaxis.grid(True, color=GRID, lw=.8)
            ax.set_axisbelow(True)
            ax.tick_params(colors=MUTED, length=0, labelsize=9.5)
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
            ax.spines["bottom"].set_color(GRID)
        axes[row, 0].set_ylabel("Share of comets (%)", color=MUTED, fontsize=9.5)
    axes[0, 0].annotate("real comets,\nWilson 95% interval", (.13, 52), xytext=(.3, 54), fontsize=8.6, color=MUTED, va="center")
    axes[0, 0].annotate("noise-only twins,\nmedian and central 95%", (-.13, 9), xytext=(.05, 2), fontsize=8.6,
                        color=MUTED, va="bottom", arrowprops={"arrowstyle": "-", "color": TWIN, "lw": .8})
    fig.tight_layout()
    out = ROOT/"figures/comet_weighting_replication.png"
    fig.savefig(out, dpi=180, facecolor="white")
    print(out)


if __name__ == "__main__":
    main()
