"""Show the external Pal 5 predictions and the Gaia time-domain check."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compare_pal5_external import DEST, ROOT


def main():
    sky = json.loads((DEST / "pal5_external.json").read_text())
    times = json.loads((DEST / "pleiades.json").read_text())["primary"]
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8.8, 7.5), layout="constrained")
    s = np.asarray(sky["s"])
    density = np.asarray(sky["profile"])
    cal = np.asarray(sky["calibration"])
    top.plot(s, density, color="#222222", lw=2.1, label="DECaLS fitted density")
    top.scatter(s[~cal], density[~cal], s=20, color="#222222", zorder=4, label="Scored longitudes")
    top.scatter(s[cal], density[cal], s=30, color="white", edgecolors="#222222", zorder=4,
                label="Scale calibration")
    for name, label, color, style in [("original","Earlier window","#196ca1","-"),
                                      ("reversal","Later window","#c45d1a","--"),
                                      ("spatial_bump","Spatial overdensity","#7d4e8b","-."),
                                      ("smooth","Smooth","#75828a",":")]:
        top.plot(s, sky["primary"][name]["predicted"], color=color, ls=style, lw=1.6, label=label)
    top.set(xlabel="Along the trailing arm (deg)", ylabel="Normalized stars per degree",
            xlim=(.75,12.75), ylim=(0,.202))
    top.legend(ncol=3, loc="upper right", fontsize=8, frameon=False)
    top.set_title("Palomar 5  |  Predictions transferred to DECaLS", loc="left", fontweight="bold")
    edges = np.array(times["edges"])
    mid = (edges[1:]+edges[:-1])/2
    bottom.bar(mid, times["counts"], width=4.7, color="#829eaf", label="Gaia traceback candidates")
    bottom.plot(mid, times["null_expected"], color="#243d51", lw=2.2, label="Fitted smooth time distribution")
    start, stop = times["trough_myr"]
    bottom.axvspan(start, stop, facecolor="none", edgecolor="#a8491c", lw=1.4,
                   hatch="//", label="Strongest scanned trough")
    bottom.set(xlabel="Time before present at closest approach (Myr)",
               ylabel="Candidates per 5 Myr", xlim=(0,100), ylim=(0,40))
    bottom.set_title("Pleiades  |  Reconstructed departure times", loc="left", fontweight="bold")
    bottom.legend(loc="upper right", frameon=False, fontsize=9)
    for ax in (top,bottom):
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y", alpha=.13)
    fig.savefig(ROOT / "figures/escape_observation_followup.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    main()
