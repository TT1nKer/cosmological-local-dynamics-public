"""Publication figure for the pre-specified comet forecast comparisons."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from comet_cohort_data import OUT, load


def plot_matched_records(destination):
    same=load(OUT/"same_rows_scores.json")["comets"]
    fixed=load(OUT/"fixed_count_scores.json.gz")["comets"]
    full=[r["paired_displacement_ratio"] for r in same.values()]
    matched=[r["short_displacement"]/np.median([draw["displacement_arcsec"] for draw in r["draws"]])
             for r in fixed.values() if r["status"]=="scored"]
    fig,ax=plt.subplots(figsize=(7.8,4.2))
    for ratios,caption,color in [(full,"All available later observations","#076b63"),
                                 (matched,"Fixed exposure and station counts","#97502c")]:
        x=np.sort(ratios)
        y=100*np.arange(1,len(x)+1)/len(x)
        ax.step(x,y,where="post",lw=2.3,color=color,label=f"{caption}  (n={len(x)}, median {np.median(x):.1f}×)")
        ax.scatter(np.median(x),50,color=color,s=30,zorder=3)
    ax.set(xscale="log",ylim=(-2,102),xlabel="Forecast displacement on short arc / displacement on extended arc",
           ylabel="Cumulative share of comets (%)")
    ax.axvline(1,color="#4c5963",ls="--",lw=1)
    ax.axhline(50,color="#9daab2",lw=.7,zorder=0)
    ax.set_title("Identical records and weights on both observing arcs",loc="left",fontweight="bold",fontsize=12)
    ax.legend(loc="lower right",frameon=False,fontsize=9)
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.16)
    fig.tight_layout()
    fig.savefig(destination,dpi=190)
    plt.close(fig)


def main():
    rows=load(OUT/"summary.json")["comets"]
    gain,harm,other="#077a70","#b44434","#9ca9b2"
    fig,(sky,rates)=plt.subplots(1,2,figsize=(11.4,5.3),gridspec_kw={"width_ratios":[1.08,1]})
    for label,color,select in [
        ("Improved",gain,lambda r:r["practical_gain"]),
        ("Worsened",harm,lambda r:r["practical_harm"]),
        ("Smaller change",other,lambda r:not (r["practical_gain"] or r["practical_harm"])),
    ]:
        subset=[r for r in rows if select(r)]
        sky.scatter([r["ordinary"] for r in subset],[r["downweight"] for r in subset],
                    s=27,color=color,label=label,edgecolors="white",linewidths=.45,zorder=3)
    sky.set(xscale="log",yscale="log",xlabel="Equal-weight forecast error (arcsec)",
            ylabel="Targeted forecast error (arcsec)",aspect="equal")
    values=[r[field] for r in rows for field in ("ordinary","downweight")]
    lim=[min(values)*.68,max(values)*1.5]
    sky.set(xlim=lim,ylim=lim)
    sky.plot(lim,lim,color="#344755",lw=1,zorder=1)
    for factor in (.5,2):
        sky.plot(lim,np.array(lim)*factor,"--",lw=.8,color="#aab5bd",zorder=1)
    sky.set_title("Each point is one comet",loc="left",fontweight="bold",fontsize=12)
    sky.grid(alpha=.14)
    sky.legend(loc="upper left",frameon=False,fontsize=8)
    for row,dy in [(min(rows,key=lambda r:r["ratio"]),9),(max(rows,key=lambda r:r["ratio"]),-16)]:
        sky.annotate(row["designation"],(row["ordinary"],row["downweight"]),xytext=(5,dy),
                     textcoords="offset points",fontsize=8,color="#203142")
    paired=[r for r in rows if "short" in r]
    groups=[("All 82-day arcs",rows),
            ("2018–2020", [r for r in rows if r["era"]=="2018–2020"]),
            ("2021–2023", [r for r in rows if r["era"]=="2021–2023"]),
            ("Matched 82-day arcs",paired),("Matched 34-day arcs",[r["short"] for r in paired])]
    for i,(label,group) in enumerate(groups):
        g,h=[sum(r[field] for r in group) for field in ("practical_gain","practical_harm")]
        rates.barh(i,100*g/len(group),height=.48,color=gain)
        rates.barh(i,-100*h/len(group),height=.48,color=harm)
        rates.text(100*g/len(group)+1,i,str(g),ha="left",va="center",fontsize=9)
        rates.text(-100*h/len(group)-1,i,str(h),ha="right",va="center",fontsize=9)
    rates.axvline(0,color="#344755",lw=.8)
    rates.set_yticks(range(len(groups)),[f"{lab}  (n={len(g)})" for lab,g in groups],fontsize=9)
    rates.invert_yaxis()
    max_rate=max(100*sum(r[k] for r in g)/len(g) for _,g in groups for k in ("practical_gain","practical_harm"))
    cap=10*np.ceil((max_rate+6)/10)
    rates.set_xticks(np.arange(-cap,cap+1,10),[f"{abs(v):.0f}%" for v in np.arange(-cap,cap+1,10)],fontsize=8)
    rates.set_xlim(-cap,cap)
    rates.set_title("Practical changes in the later sky position",loc="left",fontweight="bold",fontsize=12)
    rates.set_xlabel("Worsened                         Improved")
    rates.grid(axis="x",alpha=.15)
    for ax in (sky,rates):
        ax.spines[["right","top"]].set_visible(False)
    fig.text(.06,.02,"Held-out days 180–540. Practical change requires both a factor of 1.25 and at least 1 arcsec. Bar labels count comets.",fontsize=9)
    fig.subplots_adjust(left=.09,bottom=.18,right=.98,top=.89,wspace=.47)
    fig.savefig(Path(__file__).resolve().parents[1]/"figures/comet_weighting_cohort.png",dpi=190)
    plt.close(fig)
    plot_matched_records(Path(__file__).resolve().parents[1]/"figures/comet_same_records.png")


if __name__=="__main__":
    main()
