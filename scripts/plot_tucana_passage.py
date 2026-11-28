"""Plot one measured sky component and the conditional mass needed for a passage."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from tucana_measurements import OUT


def main():
    observed = json.loads((OUT/"measurements.json").read_text())["galaxies"]["Tucana"]
    bounds = json.loads((OUT/"bounds.json").read_text())["scenarios"]["HST"]
    times = json.loads((OUT/"return_envelope.json").read_text())["scenarios"]["HST"]
    mu = bounds["nominal"]["measured_projected_pm_masyr"]*1000
    emu = 1000*observed["pm_east_masyr"][1]  # equal component errors at zero covariance
    pred = bounds["nominal"]["comoving_projected_pm_masyr"]*1000
    interval = bounds["uncertainty"]["0.0"]["comoving_projected_pm_masyr"]
    blue, brown, gray = "#146478", "#a34824", "#556778"
    plt.rcParams.update({"font.size":10, "axes.titlesize":12, "axes.titleweight":"bold",
                         "axes.labelcolor":"#263e4a", "xtick.color":"#405561", "ytick.color":"#263e4a"})
    fig, (motion,mass) = plt.subplots(1,2,figsize=(10.8,4.1))
    fig.subplots_adjust(left=.16, right=.975, top=.85, bottom=.21, wspace=.44)
    motion.set_title("Tucana’s motion on the sky",loc="left",pad=12)
    motion.set_yticks([0,1],["If comoving\nwith M31","Hubble\nmeasurement"])
    for val, err, level, color in [(pred,[[pred-interval["p16"]*1000],[interval["p84"]*1000-pred]],0,gray),
                                  (mu,emu,1,blue)]:
        motion.errorbar(val,level,xerr=err,fmt="o",color=color,capsize=5,ms=8,lw=2.3,zorder=3)
        motion.text(val,level+.16,f"{val:.1f}".replace("-","−"),ha="center",color=color,weight="bold")
    motion.set(xlim=(-82,3),ylim=(-.42,1.62),xlabel="Proper motion toward M31 (µas/yr)")
    motion.set_xticks([-80,-60,-40,-20,0])
    mass.set_title("Mass required for a past M31 passage",loc="left",pad=12)
    y = np.arange(3)
    values = [np.mean(times[t]["necessary_mass_interval_msun"])/1e12 for t in ("13.8","11.0","6.0")]
    mass.axvline(4,color=gray,ls="--",lw=1.5)
    mass.text(4.9,2.45,"Tested ceiling of 4",va="center",color=gray,fontsize=9)
    mass.hlines(y,0,values,color=brown,alpha=.45,lw=2.2)
    mass.scatter(values,y,color=brown,s=50,zorder=3)
    for yy,val in zip(y,values,strict=True):
        mass.text(val+1.5,yy,f"{val:.1f}",va="center",weight="bold",color=brown)
    mass.set_yticks(y,["13.8 Gyr","11 Gyr","6 Gyr"])
    mass.set(xlim=(0,48),ylim=(-.48,2.79),xlabel="Enclosed mass ceiling (trillion solar masses)")
    mass.set_xticks([0,10,20,30,40])
    for ax in (motion,mass):
        ax.grid(axis="x",color="#dbe2e7",lw=.7)
        ax.set_axisbelow(True)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.spines["bottom"].set_color("#94a3aa")
        ax.tick_params(axis="y",length=0,pad=8)
        ax.xaxis.labelpad=8
    fig.savefig(OUT.parents[1]/"figures/tucana_passage.png",dpi=180,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
