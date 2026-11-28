"""Execute the exploratory cycle's numerical experiments (no network required)."""
from pathlib import Path
import csv
import json
import platform
import sys
import time
import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.stats import linregress
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cosmolocal.model import (LCDM, ConstantTide, J_CRIT, X_FOLD, extrema,
                             circular_j, integrate, integrate_comoving, energy,
                             potential, physical_scales)
from cosmolocal.classify import classify, frozen_bound
from cosmolocal.relativity import integrate_gr, normalization

RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"


def table(name, rows):
    with (RESULTS / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)


def threshold(bg, method="DOP853", rtol=2e-11, atol=2e-13, max_step=.1,
              width=2e-9):
    a0 = bg.alpha(0)
    # All launches restricted to the frozen stable branch.
    frozen = (1/(4*a0))**(1/3)
    lo, hi = 0.25, frozen*(1-1e-5)
    calls = 0
    while hi-lo > width:
        mid = (lo+hi)/2
        out = classify(mid, 0, circular_j(mid, a0), bg, t_end=45,
                       method=method, rtol=rtol, atol=atol, max_step=max_step,
                       guard=2e-12)
        calls += 1
        if out.label == "bound": lo = mid
        elif out.label == "escape": hi = mid
        else:
            raise RuntimeError(f"Unresolved threshold at {mid}: {out}")
    return {"lower_bound": lo, "upper_bound": hi, "midpoint": (lo+hi)/2,
            "width": hi-lo, "classification_calls": calls,
            "frozen_stable_limit": frozen,
            "future_well_limit": brentq(lambda x: circular_j(x,a0)-J_CRIT, .2, frozen)}


def main():
    started = time.perf_counter()
    RESULTS.mkdir(exist_ok=True); FIGURES.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "figure.dpi": 130})
    bg = LCDM()
    summary = {"research_date": "2026-11-06", "status": "exploratory; no novelty claim",
               "environment": {"python":sys.version, "numpy":np.__version__,
                               "scipy":scipy.__version__, "platform":platform.platform()},
               "fiducial": {"omega_m":bg.omega_m, "omega_lambda":1-bg.omega_m,
                            "H0_km_s_Mpc":67.4, "alpha0":float(bg.alpha(0)),
                            "J_crit":J_CRIT, "x_fold_infinity":X_FOLD},
               "scales_1e12_Msun":physical_scales(),
               "scales_1e15_Msun":physical_scales(1e15)}
    conv = []
    for method,rtol,atol,step in [("DOP853",1e-8,1e-10,.2),
                                  ("DOP853",2e-11,2e-13,.1),
                                  ("DOP853",3e-13,3e-15,.04),
                                  ("Radau",2e-10,2e-12,.08)]:
        row = {"method":method,"rtol":rtol,"atol":atol,"max_step":step,
               **threshold(bg,method,rtol,atol,step)}
        conv.append(row)
        print("threshold",row,flush=True)
    table("threshold_convergence.csv",conv)
    summary["threshold"] = conv[2]
    crit = conv[2]["midpoint"]

    # Audit the old benchmark: agreement must be measured, never assumed.
    old = threshold(LCDM(omega_m=.3))
    old["physical_Mpc"] = old["midpoint"]*physical_scales(1e15,70,.3)["R_Mpc"]
    old["published_bracket_Mpc"] = [5.575,5.58]
    old["relative_difference_from_5_575"] = old["physical_Mpc"]/5.575-1
    old["status"] = "qualitative replication; numerical discrepancy unresolved"
    summary["nandra_benchmark_audit"] = old

    history=[]
    for om,a in [(.2,1),(.25,1),(.3,1),(.315,.8),(.315,1),(.315,1.25),(.315,1.5),(.35,1),(.4,1)]:
        history.append({"omega_m":om,"a_initial":a,**threshold(LCDM(om,a),width=2e-8)})
    table("history_sensitivity.csv",history)
    print("history sweep complete",flush=True)

    # Circular-family curves and frozen/limiting-well checks.
    circular=[]
    for x in np.linspace(.44,.68,121):
        j = circular_j(x,bg.alpha(0)); out = classify(x,0,j,bg)
        circular.append({"x0":x,"j":j,"fate":out.label,
                         "certificate_time":out.time,"reason":out.reason,
                         "frozen_bound":frozen_bound(x,0,j,bg.alpha(0)),
                         "future_well_exists":j<J_CRIT})
    table("circular_scan.csv",circular)

    # General phase-space initial states at fixed J, not an orbit population.
    xs=np.linspace(.36,.90,55); vs=np.linspace(-.35,.35,57); j=.46
    phase=[]; labels=np.empty((len(vs),len(xs))); times=np.empty_like(labels)
    for iv,v in enumerate(vs):
        for ix,x in enumerate(xs):
            out=classify(float(x),float(v),j,bg,t_end=25,rtol=2e-9,atol=2e-11)
            frozen=frozen_bound(x,v,j,bg.alpha(0))
            phase.append({"x0":x,"v0":v,"j":j,"frozen_bound":frozen,
                          "fate":out.label,"certificate_time":out.time,
                          "reason":out.reason})
            labels[iv,ix]={"bound":0,"escape":1,"unresolved":2}[out.label]
            times[iv,ix]=out.time
        if iv%14==0: print(f"phase grid {iv+1}/{len(vs)} rows",flush=True)
    table("phase_space.csv",phase)
    summary["phase_grid"]={"size":len(phase),"J":j,
                            "x_range":[float(xs[0]),float(xs[-1])],
                            "v_range":[float(vs[0]),float(vs[-1])],
                            "counts":{k:sum(r["fate"]==k for r in phase)
                                      for k in ["bound","escape","unresolved"]},
                            "frozen_bound_count":sum(r["frozen_bound"] for r in phase),
                            "frozen_bound_but_escape":sum(r["frozen_bound"] and r["fate"]=="escape" for r in phase),
                            "frozen_unbound_but_bound":sum(not r["frozen_bound"] and r["fate"]=="bound" for r in phase)}
    # Look for two states with exactly equal radius, J and energy, opposite v.
    pair=None
    for ix,x in enumerate(xs):
        for iv in range(len(vs)//2):
            other=len(vs)-1-iv
            if labels[iv,ix]!=labels[other,ix] and max(labels[iv,ix],labels[other,ix])<2:
                pair={"x0":float(x),"speed":float(abs(vs[iv])),"J":j,
                      "inward_fate":"bound" if labels[iv,ix]==0 else "escape",
                      "outward_fate":"bound" if labels[other,ix]==0 else "escape"}
                break
        if pair: break
    summary["opposite_velocity_example"]=pair

    fig,axs=plt.subplots(1,2,figsize=(12,4.7),layout="constrained")
    cmap=matplotlib.colors.ListedColormap(["#267d86","#c65b38","#d8d5cb"])
    axs[0].pcolormesh(xs,vs,labels,cmap=cmap,vmin=0,vmax=2,shading="nearest")
    X,V=np.meshgrid(xs,vs)
    xu=extrema(j,bg.alpha(0))[1]
    gap=potential(xu,j,bg.alpha(0))-energy(X,V,j,bg.alpha(0))
    axs[0].contour(X,V,gap,levels=[0],colors=["#171717"],linewidths=1.4)
    axs[0].axvline(xu,color="#171717",ls=":",lw=1)
    axs[0].set(title="Future fate at fixed angular momentum J = 0.46",xlabel="Initial radius x = r / R",ylabel="Initial radial velocity dx / dτ")
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    axs[0].legend(handles=[Patch(color="#267d86",label="Confined"),
                           Patch(color="#c65b38",label="Escape"),
                           Line2D([0],[0],color="k",label="Frozen energy boundary")],loc="upper left",fontsize=8)
    im=axs[1].pcolormesh(xs,vs,times,shading="nearest",cmap="viridis")
    axs[1].set(title="Time at which a sufficient condition is met",xlabel="Initial radius x = r / R",ylabel="Initial radial velocity dx / dτ")
    fig.colorbar(im,ax=axs[1],label="τ = HΛ (t − t_initial)")
    fig.savefig(FIGURES/"phase_space.png");plt.close(fig)

    # Near-separatrix residence time: no-escape-by-T is not a bound criterion.
    delays=[]
    for delta in np.logspace(-7,-2,16):
        x=crit+delta; jj=circular_j(x,bg.alpha(0))
        sol=integrate(x,0,jj,bg,t_end=40,rtol=3e-12,atol=3e-14,max_step=.04)
        out=classify(x,0,jj,bg,rtol=3e-12,atol=3e-14,max_step=.04,guard=2e-12)
        delays.append({"delta_x":delta,"x0":x,"time_to_x2":float(sol.t[-1]),
                       "reached_x2":len(sol.t_events[0])>0,
                       "certificate_time":out.time,"fate":out.label})
    table("escape_delays.csv",delays)
    fitrows=[r for r in delays if 2e-7<r["delta_x"]<2e-4]
    fit=linregress(-np.log([r["delta_x"] for r in fitrows]),[r["time_to_x2"] for r in fitrows])
    ju=circular_j(crit,bg.alpha(0));xu=extrema(ju,1)[1]
    prediction=1/np.sqrt(4-1/xu**3)
    summary["delay_fit"]={"slope":float(fit.slope),"intercept":float(fit.intercept),
                          "r_squared":float(fit.rvalue**2),"slope_stderr":float(fit.stderr),
                          "asymptotic_prediction":float(prediction),
                          "fit_delta_range":[float(fitrows[0]["delta_x"]),float(fitrows[-1]["delta_x"])],
                          "interpretation":"deterministic regression; not observational uncertainty"}

    # Energy identity and coordinate change as independent numerical checks.
    diagnostics=[]
    for x in [.50,.52,.525]:
        jj=circular_j(x,bg.alpha(0))
        p=integrate(x,0,jj,bg,t_end=6,rtol=2e-12,atol=2e-14,max_step=.025)
        q=integrate_comoving(x,0,jj,bg,t_end=6,rtol=2e-12,atol=2e-15)
        t=np.linspace(0,6,1201); y=p.sol(t)
        residual=energy(y[0],y[1],jj,bg.alpha(t))-energy(x,0,jj,bg.alpha(0))-y[2]
        diagnostics.append({"x0":x,"max_energy_work_error":float(max(abs(residual))),
                            "max_coordinate_radius_error":float(max(abs(y[0]-q.sol(t)[0]*bg.scale_factor(t))))})
    table("invariants_and_coordinates.csv",diagnostics)

    # Controlled GR comparison, with initial circularity imposed independently.
    relativistic=[]
    x=.52
    newton=integrate(x,0,circular_j(x,bg.alpha(0)),bg,t_end=6,rtol=2e-12,atol=2e-14,max_step=.025)
    for eps in [1e-3,1e-4,1e-5,1e-6,1e-7,physical_scales()["epsilon"],physical_scales(1e15)["epsilon"]]:
        gr,jj=integrate_gr(x,eps,bg,t_end=6)
        relativistic.append({"epsilon":eps,"x0":x,"J_GR":jj,
                             "max_radius_difference":float(max(abs(gr.y[1]-newton.sol(gr.y[0])[0]))),
                             "max_norm_error":float(max(abs(normalization(gr.y,jj,eps,bg)+1)))})
    table("relativistic_comparison.csv",relativistic)

    # Representative histories with both certificate and brute-force trajectories.
    fig,axs=plt.subplots(1,2,figsize=(12,4.5),layout="constrained")
    traj=[]
    for x,color in [(.50,"#267d86"),(.52,"#397a40"),(.525,"#c65b38"),(crit+1e-6,"#9256ac")]:
        jj=circular_j(x,bg.alpha(0));sol=integrate(x,0,jj,bg,t_end=18,max_step=.04,rtol=2e-12,atol=2e-14)
        t=np.linspace(0,sol.t[-1],900);y=sol.sol(t)
        axs[0].plot(t,y[0],label=f"x₀ = {x:.6f}",color=color)
        traj.extend({"x0":x,"tau":tt,"x":xx,"v":vv} for tt,xx,vv in zip(t,y[0],y[1]))
    axs[0].axhline(1,color="gray",ls=":",label="Late-time force-balance radius")
    axs[0].set(xlabel="Elapsed time τ = HΛ Δt",ylabel="Radius x = r / R",title="Initially circular does not ensure future confinement",ylim=(.45,2))
    axs[0].legend(fontsize=8,loc="upper left")
    axs[1].semilogx([r["delta_x"] for r in delays],[r["time_to_x2"] for r in delays],"o-",color="#c65b38",label="Time to r = 2R")
    axs[1].semilogx([r["delta_x"] for r in delays],[r["certificate_time"] for r in delays],"s--",color="#267d86",label="Escape condition met")
    axs[1].set(xlabel="Initial radius above numerical threshold, δx",ylabel="Elapsed time τ",title="Escape delay grows near the boundary")
    axs[1].legend(fontsize=9)
    fig.savefig(FIGURES/"escape_threshold.png");plt.close(fig)
    table("representative_trajectories.csv",traj)

    summary["runtime_seconds"]=time.perf_counter()-started
    (RESULTS/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)


if __name__ == "__main__":
    main()
