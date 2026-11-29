"""Standalone scientific figure for the three encounter tests."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"results/tucana_followup"


def load(filename):
    return json.loads((OUT/filename).read_text())


def main():
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":"white"})
    navy="#214d75";green="#008273";ochre="#a65d10";grey="#7b838a"
    fig,axes=plt.subplots(1,3,figsize=(13.7,4.6),gridspec_kw={"width_ratios":[1.,1.35,1.1]})
    ax=axes[0];pulse=load("transfer.json")["smooth_witness"]["total_kms"]
    proof=load("impulse_enclosure.json")
    lower=max(r["budget_kms"] for r in proof["reports"] if r["excluded"])
    for k,(a,b,color) in enumerate(((127.60,157.91,grey),(lower,pulse,navy))):
        y=1-k
        ax.hlines(y,a,b,color=color,lw=3)
        ax.scatter(a,y,s=38,facecolors="white",edgecolors=color,zorder=3)
        ax.scatter(b,y,s=38,color=color,zorder=3)
        ax.text(a,y+.13,f"{a:.2f}",ha="center",color=color)
        ax.text(b,y+.13,f"{b:.2f}",ha="center",color=color)
    ax.set(yticks=[0,1],yticklabels=["Full observed\ngeometry","Earlier\ninterval"],ylim=(-.55,1.54),xlim=(122,164),
           xlabel="Total extra impulse (km/s)")
    ax.set_title("A   Cost of a 300 kpc passage",loc="left",fontweight="bold",fontsize=11)
    ax.grid(axis="x",alpha=.18)
    ax=axes[1];rows=load("cadence_score.json")["measurements"]
    ys=np.arange(len(rows))[::-1]
    for k,(color,label) in enumerate(((navy,"Companion halo"),(ochre,"Other halo spheres"),(green,"Outside mapped halos"))):
        ax.errorbar([r["settings"][0]["signed_kms"][k] for r in rows],ys+(1-k)*.15,
                    xerr=[r["settings"][0]["source_se_kms"][k] for r in rows],fmt="o",ms=4,capsize=2,lw=1,color=color,label=label)
    names={"RomulusRemus":"Romulus–Remus","ThelmaLouise":"Thelma–Louise"}
    ax.set_yticks(ys,[f'{names[r["pair"]]}\ntrack {r["i"]}' for r in rows],fontsize=8)
    ax.axvline(0,color=grey,lw=.8);ax.set_xlabel("Signed exterior impulse (km/s)")
    ax.set_title("B   Two independent FIRE volumes",loc="left",fontweight="bold",fontsize=11)
    ax.legend(frameon=False,fontsize=8,loc="lower left",bbox_to_anchor=(-.03,-.44),labelspacing=.3)
    ax=axes[2];r=load("pm_score.json")[0]
    fractions=[100*r["all_draws_below"]/r["n"],100*r["below_pm_threshold"]/r["crossings_old_enough"]]
    ax.barh([1,0],fractions,color=[grey,navy],height=.33)
    labels=[f'{r["all_draws_below"]}/{r["n"]:,}',f'{r["below_pm_threshold"]}/{r["crossings_old_enough"]}']
    for y,x,text in zip([1,0],fractions,labels,strict=True):
        ax.text(x+2 if x<80 else x-2,y,text,va="center",ha="left" if x<80 else "right",color="black" if x<80 else "white",fontsize=9)
    ax.set(yticks=[0,1],yticklabels=["Old entry\nallowed","All orbit\ninputs"],xlim=(0,105),ylim=(-.55,1.54),
           xlabel="North motion below −0.036 mas/yr (%)")
    ax.set_title("C   Tucana proper-motion test",loc="left",fontweight="bold",fontsize=11)
    ax.grid(axis="x",alpha=.18);ax.set_axisbelow(True)
    for a in axes:a.tick_params(axis="y",length=0)
    fig.subplots_adjust(left=.075,right=.99,top=.87,bottom=.29,wspace=.7)
    fig.savefig(ROOT/"figures/tucana_followup.png",dpi=170,bbox_inches="tight",pad_inches=.18)
    plt.close(fig)


if __name__=="__main__":
    main()
