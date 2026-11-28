"""Show how distance assumptions, host mass and past history affect two real targets."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parents[1]


def main():
    runs = json.loads((ROOT/"results/escape_edge/lg_fates.json").read_text())["updated_target_measurements"]
    font = Path("/usr/share/fonts/noto-cjk/NotoSansCJK-Regular.ttc")
    if font.exists():
        font_manager.fontManager.addfont(font)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=font).get_name()
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.size":10})
    fig,(a,b) = plt.subplots(1,2,figsize=(10.6,3.7),gridspec_kw={"width_ratios":[1.3,1.]})
    fig.subplots_adjust(left=.13,right=.97,top=.80,bottom=.23,wspace=.38)
    for y, (name,near,far) in enumerate([("Aquarius (DDO 210)","Higgs 2021","Ordonez 2016"),
                                          ("Andromeda XVIII","INT 2026","Makarova 2017")]):
        data = {(s["distance_source"],s["tag"]):s["rows"][0] for s in runs if s["rows"][0]["name"]==name}
        def fraction(src, tag, history="0.0"):
            return 100*data[src,tag]["P"][history]["retained"]
        weak,strong = fraction(near,"light_host"),fraction(near,"heavy_host")
        a.plot([weak,strong],[y,y],color="#bbc6cc",lw=3,zorder=1,
               label="群质量从 1 到 4 万亿太阳质量（短距离）" if y==0 else "")
        a.scatter(fraction(near,"primary"),y,color="#156780",s=56,zorder=2,label="短距离估计" if y==0 else "")
        a.scatter(fraction(far,"primary"),y,marker="s",facecolors="white",edgecolors="#156780",
                  s=45,zorder=2,label="长距离估计" if y==0 else "")
        diff = abs(fraction(near,"primary","0.003")-fraction(near,"primary","-0.003"))
        tv = 100*data[near,"primary"]["tv"]["-0.003 to 0.003"]["full_upper"]
        b.plot([diff,tv],[y,y],color="#ddbcaa",lw=2)
        b.scatter(diff,y,color="#ae512c",s=52,zorder=3,label="轨道计算值" if y==0 else "")
        b.scatter(tv,y,marker="|",color="#654737",s=130,linewidth=2,label="分布差异给出的上限" if y==0 else "")
        b.annotate(f"{diff:.3f}",(diff,y),xytext=(0,9),textcoords="offset points",ha="center")
    for ax in (a,b):
        ax.set_ylim(-.43,1.48)
        ax.set_yticks([0,1],["宝瓶座矮星系","仙女座 XVIII"] if ax is a else [])
        ax.grid(axis="x",color="#dfe6e9",lw=.6)
        ax.legend(frameon=False,loc="lower left",bbox_to_anchor=(-.02,.99),fontsize=8.5,
                  ncol=2 if ax is b else 1)
    a.set(xlim=(-3,103),xlabel="模型中可判定留下的比例（%）")
    b.set(xlim=(0,.105),xlabel="只换过去膨胀历史，留下比例改变多少（百分点）")
    b.set_xticks(np.arange(0,.11,.025))
    fig.text(.13,.04,"左图方块与圆点采用 2 万亿太阳质量。右图采用短距离估计，比较两种峰值相差约 0.6% 的过去尺度因子历史。",fontsize=9,color="#475a65")
    fig.savefig(ROOT/"figures/escape_edge_candidates.png",dpi=180)
    plt.close(fig)


def plot_orbits():
    case = json.loads((ROOT/"results/escape_edge/common_past_validation.json").read_text())["fixed_measurement_mass_search"]
    fig,(left,right) = plt.subplots(1,2,figsize=(10.8,3.85),gridspec_kw={"width_ratios":[1.65,1.]})
    fig.subplots_adjust(left=.085,right=.97,top=.84,bottom=.24,wspace=.38)
    left.set_title("同一个过去状态，未来的轨道逐渐分开",loc="left",fontweight="bold")
    right.set_title("两条轨道都符合今天的测量",loc="left",fontweight="bold")
    left.axvline(0,color="#666",ls=":",lw=1)
    left.text(1,3.25,"今天",color="#495866",fontsize=9)
    right.axvspan(-1,1,color="#e9f2f4",zorder=0)
    right.axvline(0,color="#7a8a8a",lw=1,ls=":")
    for key,label,color,mark in [("positive","过去的尺度因子稍大，逃走","#be572c","s"),
                                  ("negative","过去的尺度因子稍小，留下","#146481","o")]:
        track = case[key]["trajectory"]
        left.plot(track["time_gyr"],track["group_r_mpc"],color=color,lw=1.9,label=label)
        obs = case[key]["observables"]
        right.scatter([obs["distance_sigma"],obs["vhel_sigma"]],[1,0],color=color,marker=mark,s=38)
    left.set(xlim=(-12,101),ylim=(0,3.85),xlabel="距今天的时间（十亿年）",ylabel="距本星系群中心（百万秒差距）")
    left.legend(frameon=False,loc="upper left",bbox_to_anchor=(.15,.99),fontsize=9)
    left.grid(axis="y",color="#dce4e5",lw=.6)
    right.set(ylim=(-.65,1.57),xlim=(-1.35,1.35),xlabel="预报偏离实测中心值的标准差数")
    right.set_yticks([1,0],["距离","视向速度"]); right.set_xticks([-1,-.5,0,.5,1])
    fig.text(.085,.045,"仙女座 XVIII 的一组模型轨道。两次计算使用相同的群质量和邻居引力；早期速度与群质量经过选择。",color="#465b66",fontsize=9)
    fig.savefig(ROOT/"figures/andromeda_xviii_orbits.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
    plot_orbits()
