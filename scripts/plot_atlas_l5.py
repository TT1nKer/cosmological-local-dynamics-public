"""Plot later measured sky positions and the frozen five-observation deletion control."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/atlas_l5"
teal, red, blue = "#087b73", "#bd4c32", "#365a8f"
pointing = json.loads((DATA / "pointing.json").read_text())["years"]["2026"]
influence = json.loads((DATA / "influence.json").read_text())
with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titleweight": "bold", "axes.titlelocation": "left"}):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.8, 4.3), layout="constrained")
    for key, label, color, style in [("MPEC 2024-O15", "July 2024 circular", blue, "--"),
                                     ("MPEC 2024-R266", "Sept. 2024 circular", red, "-"),
                                     ("early_robust", "82-day robust refit", teal, "-")]:
        err = np.sort(list(pointing[key]["station_night_error_arcsec"].values()))
        left.stairs(np.r_[0, np.arange(1, len(err)+1)/len(err)], np.r_[0.05, err, 140],
                    baseline=None, color=color, linestyle=style, linewidth=2.3, label=label)
    left.axvline(5, color="#888888", linewidth=0.8, zorder=0)
    left.text(5.35, 0.44, "5 arcsec", color="#666666", rotation=90, va="center", fontsize=9)
    left.set(xscale="log", xlim=(0.05, 140), ylim=(-0.025, 1.035),
             xlabel="Search radius around the predicted position (arcsec)",
             ylabel="Fraction of 70 observatory-nights inside",
             title="Where the comet was actually seen in 2026")
    left.legend(loc="center left", bbox_to_anchor=(0.01, 0.71), frameon=False, fontsize=9)
    data = [v["2026"] for v in influence["random_five"]]
    right.hist(data, bins=np.arange(0, max(data)+5, 5), color="#98a7b8", edgecolor="white",
               label="99 random sets of five")
    five = influence["remove_ranked"]["5"]["2026"]
    all_data = influence["remove_ranked"]["0"]["2026"]
    right.axvline(five, color=teal, linewidth=2.4, label=f"Five largest early residuals ({five:.1f}″)")
    right.axvline(all_data, color=red, linewidth=2, linestyle="--", label=f"All 218 positions ({all_data:.1f}″)")
    right.set(xlabel="2026 median pointing error after the refit (arcsec)", ylabel="Number of random trials",
              title="Which five early measurements mattered?")
    right.set_xlim(left=0)
    right.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="none", framealpha=0.95, fontsize=9)
    fig.savefig(ROOT / "figures/atlas_l5_pointing.png", dpi=180)
