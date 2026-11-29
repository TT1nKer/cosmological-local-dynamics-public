"""Plot the cost of delaying the force and independently measured motion in FIRE."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"results/tucana_followup"


def read(name):
    return json.loads((DATA/name).read_text())


def main():
    mass=read("mass_envelopes.json")
    stat=read("static_timing_control.json")
    closure=read("thelma_closure_bands.json")
    stars=read("thelma_stellar_tracers.json")
    q=next(r for r in mass["mass_cases"] if r["ceiling_trillion_msun"]==4)
    ages=(0.,5.,8.)
    real_lo=[q["excluded_kms"],*[r["scalar"]["excluded_kms"] for r in q["delayed"]]]
    real_hi=[q["witness"]["total_kms"],*[r["witness"]["total_kms"] for r in q["delayed"]]]
    stat_lo=[stat["static_nominal_vector_floor_kms"],*[stat["static_scalar"][str(d)]["excluded_kms"] for d in ages[1:]]]
    stat_hi=[stat["static_examples"][str(d)]["total_kms"] for d in ages]
    plt.rcParams.update({"font.size":10,"axes.labelsize":10,"axes.titlesize":12,"legend.fontsize":9,
                         "axes.spines.right":False,"axes.spines.top":False,"savefig.facecolor":"white"})
    fig,(ax,comp)=plt.subplots(1,2,figsize=(10.6,4.35),layout="constrained",gridspec_kw={"width_ratios":[1.2,1.]})
    for j,(low,high,label,color) in enumerate([(real_lo,real_hi,"Expanding background","#185881"),
                                               (stat_lo,stat_hi,"Static control","#b65322")]):
        pos=np.arange(3)+(-.065 if j==0 else .065)
        for k in range(3):
            ax.plot([pos[k],pos[k]],[low[k],high[k]],lw=5,color=color,solid_capstyle="butt",
                    label=label if k==0 else None)
        ax.scatter(pos,low,marker="_",color=color,s=85)
        ax.scatter(pos,high,marker="_",color=color,s=85)
    ax.scatter(np.arange(3)-.065,[mass["error_propagated_scalar_floors_kms"][str(d)] for d in ages],
               facecolors="white",edgecolors="#185881",marker="o",s=48,linewidth=1.5,label="Expanding, 95% input floor",zorder=3)
    ax.set(xlim=(-.40,2.4),ylim=(0,910),xticks=range(3),xticklabels=["0","5","8"],
           xlabel="Most recent interval without extra forcing (Gyr)",ylabel="Total extra impulse (km/s)")
    ax.set_title("A   Required for an ancient Tucana encounter",loc="left",fontweight="bold",pad=14)
    ax.legend(frameon=False,loc="upper left");ax.grid(axis="y",alpha=.18)
    halo=stars["halo_physical_change_kms"]
    reconstruction=stars["particle_sum_on_same_intervals_kms"]
    measured=[halo,stars["star_physical_change_kms"],reconstruction-closure["stellar_kinematic_excess_kms"],reconstruction]
    colors=["#185881","#137867","#7597ab","#b65322"]
    for i,(val,col) in enumerate(zip(measured,colors,strict=True)):
        comp.scatter(val,i,s=54,color=col,zorder=3)
        comp.text(val,i-.19,f"{val:.1f}",ha="center",va="bottom",fontsize=9,color=col)
    se=np.sqrt(np.sum(closure["band_sampling_covariance"]))
    comp.errorbar([reconstruction],[3],xerr=[se],fmt="none",ecolor=colors[-1],capsize=4,lw=1.4)
    comp.set(xlim=(230,485),ylim=(3.55,-.65),yticks=range(4),
             yticklabels=["Dark halo velocities","Matched dwarf stars","Stellar host reference","Particle force sum"],
             xlabel="Projected change over 11 Gyr (km/s)")
    comp.set_title("B   What moved in the FIRE orbit",loc="left",fontweight="bold",pad=14)
    comp.grid(axis="x",alpha=.18)
    fig.savefig(ROOT/"figures/tucana_force_timing.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
