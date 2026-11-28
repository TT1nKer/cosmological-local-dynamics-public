"""Targeted follow-up to the observed phase asymmetry and benchmark discrepancy."""
from pathlib import Path
import csv,json,sys
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from cosmolocal.model import LCDM,ConstantTide,circular_j,extrema,potential,energy,integrate,physical_scales
from cosmolocal.classify import classify


def cartesian(x0,v0,j,bg,t_end=7):
    """Independent Cartesian equations, no centrifugal term in RHS."""
    def rhs(t,y):
        x,ypos,vx,vy=y
        r=np.hypot(x,ypos)
        f=-1/r**3+bg.alpha(t)
        return [vx,vy,f*x,f*ypos]
    def stop(t,y):return np.hypot(y[0],y[1])-2
    stop.terminal=True;stop.direction=1
    s=solve_ivp(rhs,(0,t_end),[x0,0,v0,np.sqrt(j)/x0],
                method="DOP853",rtol=2e-12,atol=2e-14,max_step=.025,
                events=stop,dense_output=True)
    assert s.success
    return s


def main():
    bg=LCDM();j=.46;pair=[];traces=[]
    us_inf=potential(extrema(j,1)[1],j,1)
    for v in [-.05,.05]:
        sol=integrate(.49,v,j,bg,t_end=40,rtol=3e-13,atol=3e-15,max_step=.025)
        out=classify(.49,v,j,bg,rtol=3e-13,atol=3e-15,max_step=.025)
        cs=cartesian(.49,v,j,bg,t_end=7)
        t=np.linspace(0,min(cs.t[-1],sol.t[-1]),801)
        cy=cs.sol(t)
        r=np.hypot(cy[0],cy[1]); py=sol.sol(t)
        le=cy[0]*cy[3]-cy[1]*cy[2]
        e_end=float(energy(sol.y[0,-1],sol.y[1,-1],j,bg.alpha(sol.t[-1])))
        pair.append({"x0":.49,"v0":v,"j":j,"initial_energy":float(energy(.49,v,j,bg.alpha(0))),
                     "final_energy":e_end,"final_work":float(sol.y[2,-1]),
                     "limiting_barrier_minus_final_energy":float(us_inf-e_end),
                     "fate":out.label,"certificate_time":out.time,
                     "integration_end_time":float(sol.t[-1]),"max_radius":float(max(sol.y[0])),
                     "max_cartesian_radial_difference":float(max(abs(r-py[0]))),
                     "max_cartesian_angular_momentum_error":float(max(abs(le-np.sqrt(j))))})
        ts=np.linspace(0,min(6,sol.t[-1]),900);ys=sol.sol(ts)
        traces.append((v,ts,ys))
    # Both constant-background controls are time-reversal symmetric in energy.
    controls=[]
    for a in [float(bg.alpha(0)),1.0]:
        barrier=potential(extrema(j,a)[1],j,a)
        for v in [-.05,.05]:
            e=float(energy(.49,v,j,a))
            s=integrate(.49,v,j,ConstantTide(a),t_end=40,max_step=.05)
            controls.append({"alpha":a,"v0":v,"energy":e,"barrier":barrier,
                             "static_prediction":"bound" if e<barrier else "escape",
                             "reached_x2":bool(len(s.t_events[0]))})

    # Every phase-grid point rerun with tighter accuracy: map errors would matter.
    rows=list(csv.DictReader((ROOT/"results/phase_space.csv").open()))
    disagreements=[];min_opposite=None
    for i,r in enumerate(rows):
        out=classify(float(r["x0"]),float(r["v0"]),float(r["j"]),bg,
                     rtol=3e-12,atol=3e-14,max_step=.05)
        if out.label!=r["fate"]:disagreements.append({"row":i,"before":r["fate"],"after":out.label})
    print("tight-grid audit",len(rows),"disagreements",len(disagreements),flush=True)

    # Independent dimensional system: Mpc and Gyr, absolute cosmic time.
    mpc=3.085677581491367e22;gyr=365.25*86400*1e9
    gm=1.3271244e20*1e15*gyr*gyr/mpc**3
    h0=70000/mpc*gyr;hl=h0*np.sqrt(.7)
    age=2*np.arcsinh(np.sqrt(.7/.3))/(3*hl)
    dimrows=[]
    for ri in [5.575,5.58,5.67,5.68]:
        def a_abs(t):return hl*hl*(1-.5/np.sinh(1.5*hl*t)**2)
        l2=gm*ri-a_abs(age)*ri**4
        def rhs(t,y):return [y[1],l2/y[0]**3-gm/y[0]**2+a_abs(t)*y[0]]
        def stop(t,y):return y[0]-25
        stop.terminal=True;stop.direction=1
        s=solve_ivp(rhs,(age,age+700),[ri,0],method="DOP853",rtol=2e-12,atol=2e-13,max_step=.5,events=stop)
        dimrows.append({"ri_Mpc":ri,"xmax_Mpc":float(max(s.y[0])),
                        "elapsed_Gyr":float(s.t[-1]-age),"reached_25Mpc":bool(len(s.t_events[0]))})

    result={"phase_pair":pair,"constant_tide_controls":controls,
            "phase_grid_tight_audit":{"points":len(rows),"disagreements":disagreements,
                                      "rtol":3e-12,"atol":3e-14,"max_step":.05},
            "independent_dimensional_benchmark":{"H0_km_s_Mpc":70,"omega_lambda":.7,
                        "mass_Msun":1e15,"derived_initial_age_Gyr":float(age),"trajectories":dimrows},
            "discrepancy_status":"No explanation established; do not call this a correction of the paper."}
    (ROOT/"results/audit.json").write_text(json.dumps(result,indent=2)+"\n")
    fig,axs=plt.subplots(1,2,figsize=(11.7,4.2),layout="constrained")
    for v,t,y in traces:
        c="#267d86" if v>0 else "#c65b38"
        label="Initially outward: confined" if v>0 else "Initially inward: escape"
        axs[0].plot(t,y[0],color=c,label=label)
        axs[1].plot(t,energy(y[0],y[1],j,bg.alpha(t))-us_inf,color=c,label=label)
    axs[0].set(title="Equal initial energy and angular momentum",xlabel="Elapsed time τ = HΛ Δt",ylabel="Radius x = r / R",ylim=(.47,1.15))
    axs[0].legend(fontsize=9)
    axs[1].axhline(0,color="k",lw=1,ls="--",label="Limiting outer barrier")
    axs[1].set(title="The changing tide does different work",xlabel="Elapsed time τ = HΛ Δt",ylabel="E(τ) − U∞(outer saddle)")
    axs[1].legend(fontsize=9)
    fig.savefig(ROOT/"figures/phase_memory.png",dpi=150);plt.close(fig)
    print(json.dumps(result,indent=2),flush=True)


if __name__=="__main__":main()
