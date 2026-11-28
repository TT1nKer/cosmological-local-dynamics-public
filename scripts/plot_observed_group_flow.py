"""Plot the observed projected flow and the size of matched-history predictions."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

from fit_observed_group_flow import DEST, Flow, observations

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((DEST / name).read_text())


def main():
    # The first face of Noto Sans CJK contains all Chinese glyphs used here.
    candidate = Path("/usr/share/fonts/noto-cjk/NotoSansCJK-Regular.ttc")
    if candidate.exists():
        font_manager.fontManager.addfont(candidate)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=candidate).get_name()
    else:
        plt.rcParams["font.family"] = ["Noto Sans CJK SC", "sans-serif"]
    plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False})
    rows, m31 = observations()
    flow = Flow(rows, m31, read("neighbors.json")["variants"])
    fit = read("fits.json")["experiments"]["primary"]["fits"]["0.0"]
    run = read("environment_3d.json")["runs"][0]
    by_name = {g["name"].replace("A/B","A+B"): g for g in run["galaxies"]}
    assert set(by_name) == {r["name"] for r in rows}
    radius = np.array([by_name[r["name"]]["group_r_Mpc"] for r in rows])
    velocities = [by_name[r["name"]]["runs"] for r in rows]
    n = len(rows)
    apex = 100 * flow.n @ np.array(fit["params"][1:4])
    predicted = np.array(fit["pred"]) + apex
    pulse = np.abs([g["0.003"]["full_v_kms"] - g["0.0"]["full_v_kms"] for g in velocities])
    neighbors = np.abs([g["0.0"]["full_v_kms"] - g["0.0"]["central_v_kms"] for g in velocities])

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.4, 4.5),
                                     gridspec_kw=dict(width_ratios=[1.25, 1]))
    fig.subplots_adjust(left=.085, right=.95, bottom=.21, top=.83, wspace=.57)
    left.set_title("本星系群周围的实测速度", loc="left", weight="bold", pad=13)
    central = flow.radius.shape[1] // 2
    # Propagate the measured distance error to the group radius along each sightline.
    xr = np.abs(flow.dot[:,central])*flow.distance_err
    left.errorbar(radius, flow.y+apex, xerr=xr, yerr=flow.err, fmt="o", ms=4,
                  color="#19637f", ecolor="#9dc2d0", lw=.9, label="实测，扣除观测者运动")
    left.scatter(radius, predicted, s=25, color="#bc552f", marker="_", label="基准模型，各视向预报")
    left.set(xlabel="距本星系群中心（百万秒差距）", ylabel="沿地球视线的速度（公里/秒）")
    left.grid(axis="y", color="#dce2e4", lw=.6)
    left.legend(frameon=False, fontsize=9, loc="upper left")
    right.set_title("同一批方向上的速度尺度", loc="left", weight="bold", pad=13)
    measures = (
        ("过去膨胀偏移 0.3%", pulse, np.sqrt(np.mean(pulse**2)), "#bc552f"),
        ("光谱测量误差", flow.err, np.median(flow.err), "#387891"),
        ("加入三个邻居的引力", neighbors, np.sqrt(np.mean(neighbors**2)), "#71568a"),
        ("拟合剩余散度", [], fit["scatter_kms"], "#334959"),
    )
    for i, (_, values, marker, color) in enumerate(measures):
        y = 3-i
        if len(values):
            right.scatter(values, y+np.linspace(-.11,.11,n), s=9, color=color, alpha=.35)
        right.scatter(marker, y, s=47, marker="D", color=color)
        right.annotate(f"{marker:.3g}", (marker,y), xytext=(0,10), textcoords="offset points",
                       ha="center", fontsize=9, color=color)
    right.set_xscale("log")
    right.set(xlim=(.0008,100),ylim=(-.45,3.55), xlabel="速度（公里/秒，对数刻度）")
    right.set_yticks([3,2,1,0],[m[0] for m in measures])
    right.set_xticks([.001,.01,.1,1,10,100],["0.001","0.01","0.1","1","10","100"])
    right.grid(axis="x",color="#dce2e4",lw=.6)
    right.tick_params(axis="y",length=0)
    fig.text(.085,.045,"右图每个小点代表一个视向。菱形表示模型改变量的均方根、测量误差的中位数或拟合散度。",fontsize=9,color="#445766")
    fig.savefig(ROOT / "figures/observed_group_flow.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
