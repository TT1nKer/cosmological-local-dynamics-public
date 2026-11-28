"""Illustrate the two matched expansion histories and their outward-moving tracer."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np

from check_cosmological_history_pair import END, ROOT, History, physical_scales, reduced_geodesic


def main():
    for family in ("Noto Sans CJK SC", "HarmonyOS Sans SC", "Noto Sans CJK JP"):
        if any(font.name == family for font in font_manager.fontManager.ttflist):
            plt.rcParams["font.family"] = family
            break
    scales = physical_scales(1e12)
    period = scales["T_Gyr"]
    fig, (bg, orbit) = plt.subplots(2, 1, figsize=(7.5,5.9), layout="constrained")
    t = np.linspace(0,1.22,300)
    change = np.where(t < 1, np.expm1(-.003*np.sin(np.pi*t)**4), 0.)
    blue, orange = "#245983", "#b65324"
    bg.axhline(0,color=blue,lw=1.6)
    bg.plot(t*period, 100*change, color=orange, lw=2.3)
    bg.axvline(period, ls=":", color="0.5")
    bg.text(period-.3,-.27,"此后两个背景完全相同",ha="right",fontsize=9)
    bg.set(xlabel="从今天起（十亿年）", ylabel="相对标准模型的尺度差（%）",
           xlim=(0,t[-1]*period), ylim=(-.33,.05))
    bg.set_title("只在中间改变宇宙的膨胀过程",loc="left")
    orbit.axvspan(0,period,color="#e9edf1",zorder=0)
    for delta,color,label in [(0,blue,"标准背景"),(-.003,orange,"中途改变过的背景")]:
        sol = reduced_geodesic(History(delta), scales["epsilon"], .05)
        t = np.linspace(0,sol.t[-1],650)
        x = sol.sol(t)[0]*scales["R_Mpc"]
        orbit.plot(t*period, x, color=color, lw=2.1, label=label)
    orbit.set(xlabel="从今天起（十亿年）", ylabel="到中心的距离（百万秒差距）",
              xlim=(0,END*period), ylim=(.30,2.35))
    orbit.set_title("同一起点、同一初速度的天体，随后走出两条轨道",loc="left")
    orbit.legend(loc="upper left",frameon=False)
    for ax in (bg,orbit):
        ax.grid(axis="y",alpha=.17)
        ax.spines[["right","top"]].set_visible(False)
    fig.savefig(ROOT/"figures/cosmological_history_pair.png",dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
