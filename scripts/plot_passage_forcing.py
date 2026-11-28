"""Tucana's conditional force floor and the registered FIRE geometry sample."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from passage_forcing import OUT

ROOT=Path(__file__).resolve().parents[1]


def main():
    result=json.loads((OUT/"outer_radius_costs.json").read_text())
    costs=next(case["exterior_costs"] for case in result["cases"] if case["background"]=="lcdm674")
    fig,(one,two)=plt.subplots(1,2,figsize=(11,4.7),layout="constrained",width_ratios=[.85,1.35])
    navy="#153750"
    for ax in (one,two):
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",color="#e1e7eb",lw=.7)
        ax.set_axisbelow(True)
    distance=[r["outer_radius_kpc"] for r in costs]
    central=[r["central_floor_kms"] for r in costs]
    lower=[r["independent_p05_kms"] for r in costs]
    one.plot(distance,central,"o-",lw=2,color=navy,ms=4,label="Central astrometry")
    one.plot(distance,lower,"o--",lw=1.7,color="#508c91",ms=3.5,label="One-sided 95% lower value")
    index=distance.index(1000.)
    one.axvline(1000,color="#b7c5ca",lw=.9,zorder=0)
    one.annotate("93 km/s",xy=(1000,central[index]),xytext=(0,17),textcoords="offset points",
                 ha="center",fontsize=10,color=navy,fontweight="bold",arrowprops=dict(arrowstyle="-",color=navy))
    one.annotate("31 km/s",xy=(1000,lower[index]),xytext=(-42,-5),textcoords="offset points",
                 fontsize=9,color="#38747b")
    one.set(xticks=[300,600,800,1000],ylim=(-5,155),xlim=(260,1100),
            xlabel="Count only forces beyond this separation (kpc)",ylabel="Required exterior impulse (km/s)")
    one.set_title("Tucana  |  11 Gyr passage",loc="left",fontweight="bold")
    one.legend(frameon=False,loc="lower left",fontsize=8)
    colors=["#4283a7","#dc9045","#669568"]
    for (pair,label),color in zip([("RomeoJuliet","Romeo–Juliet"),("ThelmaLouise","Thelma–Louise"),
                                   ("RomulusRemus","Romulus–Remus")],colors,strict=True):
        folder=OUT if pair=="RomeoJuliet" else OUT/pair
        matches=[r for r in json.loads((folder/"fire_checks.json").read_text())["results"][1]["tracks"] if r["geometry_match"]]
        two.scatter([r["min_stored_kpc"] for r in matches],[r["B_kms"] for r in matches],s=27,
                    color=color,edgecolor="white",linewidth=.5,label=label,zorder=3)
    two.axvspan(0,300,color="#e7eff4",zorder=0)
    two.axvline(300,color=navy,lw=.9)
    for y,style,label in [(181.65,"-","Tucana  182"),(134.4,"--","95% lower  134")]:
        two.axhline(y,color=navy,lw=1.1,ls=style)
        two.text(1530,y+5,label,ha="right",fontsize=8,color=navy)
    two.set(xlim=(0,1570),ylim=(-210,248),xlabel="Closest stored primary–dwarf distance in 11 Gyr (kpc)",
            ylabel="Present projected relative velocity (km/s)")
    two.set_title("FIRE-2  |  75 position-matched cases",loc="left",fontweight="bold")
    two.text(145,-195,"Inside\n300 kpc",ha="center",fontsize=8,color=navy)
    two.legend(fontsize=8,frameon=False,loc="lower right",ncol=1)
    fig.savefig(ROOT/"figures/tucana_forcing.png",dpi=175)
    plt.close(fig)


if __name__=="__main__":
    main()
