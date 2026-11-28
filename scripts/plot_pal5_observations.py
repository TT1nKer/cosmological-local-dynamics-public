"""Plot the observed survey coverage and the two fits to the trailing arm."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pal5_catalogs import DEST, ROOT, photometry


def main():
    catalog = json.loads((DEST / "measurements.json").read_text())
    comparison = json.loads((DEST / "clock_test.json").read_text())["profiles"]
    coeff = catalog["kinematics"]["track_coefficients"]
    track = np.polynomial.Polynomial([0, *coeff])
    fig, axes = plt.subplots(3, 1, figsize=(8.6, 8.6), constrained_layout=True,
                             gridspec_kw={"height_ratios": [1.2, 1, 1]})
    sky = axes[0]
    phot = photometry()
    red = ((phot["color"] > .9) & (phot["color"] < 1.55)
           & (phot["g"] >= 20.45) & (phot["g"] < 23))
    sky.scatter(phot["s"][red], phot["b"][red], s=.4, alpha=.22,
                color="#78858c", linewidths=0, rasterized=True)
    colors = {"original": "#136b99", "reversal": "#c05b15", "smooth": "#6c7481"}
    for rows, label, marker, color in [
        (catalog["kinematics"]["track_stars"], "Velocity-selected giants", "o", "#16737b"),
        (catalog["rrlyrae"]["members_data"], "RR Lyrae candidates", "*", "#a34264"),
    ]:
        sky.scatter([p["s"] for p in rows], [p["b"] for p in rows], s=22 if marker=="o" else 55,
                    linewidths=.35, edgecolors="white", c=color, marker=marker, label=label, zorder=3)
    s = np.linspace(1, 12.5)
    sky.plot(s, track(s), color="#222222", lw=1.1, label="Fitted track")
    for shift in (-.92, -.48, .48, .92):
        sky.plot(s, track(s)+shift, color="#333333", lw=.65, ls=":")
    sky.set(xlim=(-3.3, 13), ylim=(-3.1, 1.65), ylabel="Across stream (deg)",
            xlabel="Along stream (deg, positive toward trailing arm)")
    sky.set_title("Survey footprint and stellar tracers", loc="left", fontweight="bold")
    sky.legend(loc="lower left", ncol=3, fontsize=8, framealpha=.95)
    labels = {"original": "Earlier window", "reversal": "Later window", "smooth": "Smooth release"}
    for ax, key, title in zip(axes[1:], ("primary", "near_background"),
                              ("Primary background strips", "Background strips moved closer")):
        result = comparison[key]
        x = np.array(result["position"])
        ax.axhline(0, color="#aaa", lw=.7)
        ax.errorbar(x, result["observed"], yerr=result["error"], fmt="o", markersize=4,
                    color="#1d2529", elinewidth=1, capsize=2.5, label="CFHT excess")
        # Each little segment gives the best model's predicted bin mean.
        # Leaving rejected bins blank also keeps the footprint gaps visible.
        for name, offset in (("original", -.05), ("reversal", .05), ("smooth", 0)):
            for i, (position, value) in enumerate(zip(x, result["fits"][name]["predicted"])):
                ax.plot([position-.17+offset, position+.17+offset], [value, value],
                        color=colors[name], lw=2.1 if name!="smooth" else 1,
                        label=labels[name] if i==0 else None)
        ax.set(xlim=(.8, 12.7), ylim=(-.055, .31), ylabel="Excess per red field star")
        ax.set_title(f"{title}  ·  {len(x)} of 23 bins", loc="left", fontweight="bold")
        ax.grid(axis="y", alpha=.17)
    axes[1].legend(loc="upper right", fontsize=8, ncol=2)
    axes[2].set_xlabel("Along trailing arm (deg)")
    fig.savefig(ROOT / "figures/pal5_observations.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
