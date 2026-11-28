"""Second research cycle: profile sensitivity and tidal certificate coverage.

No astronomical population is implied by any grid count. Exact symmetry is
used only when present in the specified ODE. Run locally without network access.
"""
from pathlib import Path
import sys, json, csv, time, platform
from collections import Counter
import numpy as np
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from cosmolocal.extended import SphericalPotential, classify_spherical
from cosmolocal.model import LCDM
from cosmolocal.tides import integrate_tides, initial_state, angular_momentum

OUT=ROOT/"results/environment"
OUT.mkdir(parents=True,exist_ok=True)
FIG=ROOT/"figures"


def save_csv(name,rows):
    with (OUT/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def profile_configs():
    yield "point",SphericalPotential(),"total"
    for kind in ["plummer","hernquist"]:
        for scale in [.01,.03,.05,.1,.2]:
            for norm in ["total","enclosed_at_0.49"]:
                p=SphericalPotential(kind,scale)
                if norm!="total":p=p.matched_enclosed(.49)
                yield f"{kind}_{scale:g}_{norm}",p,norm


def transition(profile,vr,rtol=2e-10,atol=2e-12,max_step=.1):
    """Find a single transition only after checking a 41-point broad grid.

    Sampling is evidence for this launch family, not a proof of monotonicity.
    An unresolved midpoint leaves the two certified bracket endpoints intact.
    """
    def label(j):
        return classify_spherical(.49,vr,j,profile,t_end=60,rtol=rtol,
                                  atol=atol,max_step=max_step).label
    grid=np.linspace(.05,profile.fold(1)[1]*1.03,41)
    labels=[label(j) for j in grid]
    if "unresolved" in labels:raise RuntimeError("Unresolved coarse profile scan")
    changes=[i for i in range(40) if labels[i]!=labels[i+1]]
    if len(changes)!=1 or labels[0]!="bound" or labels[-1]!="escape":
        raise RuntimeError(f"Nonmonotone profile family: {changes}, {labels}")
    i=changes[0];lo,hi=grid[i:i+2]
    for _ in range(25):
        mid=(lo+hi)/2;fate=label(mid)
        if fate=="unresolved":
            print("boundary refinement stopped at unresolved midpoint",profile,vr,
                  float(lo),float(hi),flush=True)
            break
        if fate=="bound":lo=mid
        else:hi=mid
    return float(lo),float(hi)


def run_profiles():
    rows=[];boundaries=[]
    for name,p,norm in profile_configs():
        common=dict(profile=name,kind=p.kind,scale=p.scale,mass=p.mass,
                    normalization=norm,enclosed_mass_at_launch=float(p.enclosed_mass(.49)))
        for vr in [-.05,.05]:
            run=classify_spherical(.49,vr,.46,p)
            rows.append(dict(**common,radial_speed=vr,J=.46,label=run.label,
                             certificate_time=run.time,reason=run.reason))
            lo,hi=transition(p,vr)
            boundaries.append(dict(**common,radial_speed=vr,J_bound=lo,J_escape=hi))
        print("profile",name,rows[-2]["label"],rows[-1]["label"],
              boundaries[-2]["J_bound"],boundaries[-1]["J_bound"],flush=True)
        save_csv("profile_pair.csv",rows);save_csv("phase_boundaries.csv",boundaries)
    save_csv("profile_pair.csv",rows);save_csv("phase_boundaries.csv",boundaries)
    # Independent Cartesian dynamics at the midpoint of every observed split.
    controls=[]
    for (name,p,norm),a,b in zip(profile_configs(),boundaries[::2],boundaries[1::2]):
        j=(a["J_escape"]+b["J_bound"])/2
        for vr in [-.05,.05]:
            radial=classify_spherical(.49,vr,j,p,rtol=2e-12,atol=2e-14,max_step=.025)
            cart=integrate_tides(initial_state(j=j,radial_speed=vr,inclination=.37),
                                 p,t_end=60,rtol=2e-12,atol=2e-14,max_step=.025)
            controls.append(dict(profile=name,J=j,radial_speed=vr,
                                  radial_label=radial.label,cartesian_label=cart.outcome,
                                  work_error=cart.work_error))
            if radial.label!=cart.outcome:raise RuntimeError("Radial/Cartesian disagreement")
    save_csv("profile_cartesian_controls.csv",controls)
    # Tight boundary remeasurement for compact/diffuse examples of both profiles.
    audits=[]
    for name,p,norm in profile_configs():
        if p.kind!="point" and p.scale not in [.01,.2]:continue
        for vr in [-.05,.05]:
            lo,hi=transition(p,vr,rtol=2e-12,atol=2e-14,max_step=.025)
            old=next(r for r in boundaries if r["profile"]==name and r["radial_speed"]==vr)
            audits.append(dict(profile=name,radial_speed=vr,J_bound=lo,J_escape=hi,
                               baseline_bound=old["J_bound"],baseline_escape=old["J_escape"],
                               brackets_overlap=bool(max(lo,old["J_bound"])<=min(hi,old["J_escape"]))))
    save_csv("profile_convergence.csv",audits)
    return rows,boundaries,controls,audits


def tidal_configs():
    profiles=[("point",SphericalPotential()),
              ("plummer_matched",SphericalPotential("plummer",.05).matched_enclosed(.49))]
    for name,p in profiles:
        for shape in ["axisymmetric","triaxial"]:
            for k in [.01,.03,.1]:
                K=np.diag([-k/2,-k/2,k] if shape=="axisymmetric" else [-k,0,k])
                for inc in [0,15,30,45,60,90]:
                    for az in ([0] if shape=="axisymmetric" else [0,30,60]):
                        for vr in [-.05,.05]:
                            y=initial_state(radial_speed=vr,inclination=np.deg2rad(inc),azimuth=np.deg2rad(az))
                            meta=dict(profile=name,shape=shape,k=k,inclination_deg=inc,
                                      azimuth_deg=az,radial_speed=vr)
                            yield meta,p,K,y


def tide_row(meta,run):
    return dict(**meta,label=run.outcome,reason=run.reason,mode=run.mode,
                time=run.time,initial_energy=run.initial_energy,final_energy=run.final_energy,
                work_error=run.work_error,lz_change=run.lz_error,nfev=run.nfev)


def run_tides():
    rows=[];configs=list(tidal_configs())
    for i,(meta,p,K,y) in enumerate(configs):
        run=integrate_tides(y,p,K,t_end=20)
        rows.append(dict(id=i,**tide_row(meta,run)))
        if (i+1)%24==0:print("tides",i+1,len(configs),dict(Counter(r["label"] for r in rows)),flush=True)
    save_csv("tides_grid.csv",rows)
    # A predetermined evenly spaced subset of unresolved IDs; not selected for a story.
    unresolved=[i for i,r in enumerate(rows) if r["label"]=="unresolved"]
    selection=[unresolved[i] for i in np.linspace(0,len(unresolved)-1,min(32,len(unresolved)),dtype=int)]
    continuations=[]
    for i in selection:
        meta,p,K,y=configs[i]
        run=integrate_tides(y,p,K,t_end=80,rtol=2e-12,atol=2e-14,max_step=.05)
        continuations.append(dict(id=i,**tide_row(meta,run)))
    save_csv("long_continuations.csv",continuations)
    print("continuations",dict(Counter(r["label"] for r in continuations)),flush=True)
    # All certified-bound states plus evenly spaced states of the other classes.
    chosen=[i for i,r in enumerate(rows) if r["label"]=="bound"]
    for label in ["escape","unresolved"]:
        ids=[i for i,r in enumerate(rows) if r["label"]==label]
        chosen += [ids[j] for j in np.linspace(0,len(ids)-1,min(12,len(ids)),dtype=int)]
    audit=[]
    for i in chosen:
        meta,p,K,y=configs[i]
        run=integrate_tides(y,p,K,t_end=20,rtol=2e-12,atol=2e-14,max_step=.025)
        audit.append(dict(id=i,baseline_label=rows[i]["label"],tight_label=run.outcome,
                          work_error=run.work_error,lz_change=run.lz_error))
    save_csv("tides_convergence.csv",audit)
    return rows,continuations,audit


def run_symmetry_control():
    p=SphericalPotential("plummer",.05).matched_enclosed(.49)
    y=initial_state(radial_speed=.05,inclination=0,azimuth=.4)
    results=[];sample_times=np.linspace(0,60,2401);baseline=None
    for delta in [0,1e-8,1e-6,1e-4,.01,.03]:
        K=np.diag([-.015-delta,-.015+delta,.03])
        run=integrate_tides(y,p,K,t_end=60,rtol=1e-12,atol=1e-14,
                            max_step=.025,stop_on_certificate=False)
        t=sample_times[sample_times<=run.solution.t[-1]];states=run.solution.sol(t)
        if baseline is None:baseline=states
        r=np.linalg.norm(states[:3],axis=0)
        results.append(dict(delta=delta,label=run.outcome,mode=run.mode,time=run.time,
                            max_radius=float(r.max()),max_position_difference=float(
                                np.linalg.norm(states[:3]-baseline[:3,:len(t)],axis=0).max()),
                            work_error=run.work_error,lz_change=run.lz_error,
                            barrier_energy=run.barrier_energy,initial_energy=run.initial_energy,
                            final_energy=run.final_energy))
    save_csv("symmetry_control.csv",results)
    return results


def make_figures(boundaries,tides,symmetry):
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig,axes=plt.subplots(1,2,figsize=(10.4,4.6),sharey=True,layout="constrained")
    for ax,kind in zip(axes,["plummer","hernquist"]):
        for norm,color in [("total","#156f9c"),("enclosed_at_0.49","#b44b29")]:
            inward=[r for r in boundaries if r["kind"]==kind and r["normalization"]==norm and r["radial_speed"]<0]
            outward=[r for r in boundaries if r["kind"]==kind and r["normalization"]==norm and r["radial_speed"]>0]
            x=[r["scale"] for r in inward];lo=[r["J_escape"] for r in inward];hi=[r["J_bound"] for r in outward]
            ax.fill_between(x,lo,hi,color=color,alpha=.35)
            ax.plot(x,lo,"o-",color=color,lw=1,label="Equal total mass" if norm=="total" else "Equal enclosed mass at launch")
            ax.plot(x,hi,"-",color=color,lw=1)
        ax.axhline(.46,ls="--",color="0.35",label="Original J = 0.46")
        ax.set(title=kind.capitalize(),xlabel="Profile scale s / reference R")
        ax.set_xscale("log");ax.grid(alpha=.2)
    axes[0].set_ylabel("J = squared angular momentum")
    axes[1].legend(fontsize=8,loc="lower left")
    fig.suptitle("Opposite-fate windows move when the mass profile changes\nShading: inward launch escapes, outward launch is confined",fontsize=12)
    fig.savefig(FIG/"profile_sensitivity.png",dpi=180);plt.close(fig)

    groups=[(p,s) for p in ["point","plummer_matched"] for s in ["axisymmetric","triaxial"]]
    fig,ax=plt.subplots(figsize=(8.4,4.6),layout="constrained")
    colors={"bound":"#227b75","escape":"#d67b3c","unresolved":"#9099a4"}
    base=np.zeros(len(groups))
    for label in ["bound","escape","unresolved"]:
        n=np.array([sum(r["label"]==label for r in tides if (r["profile"],r["shape"])==g) for g in groups])
        ax.bar(np.arange(4),n,bottom=base,color=colors[label],label=label.capitalize())
        for i,num in enumerate(n):
            if num:ax.text(i,base[i]+num/2,str(num),ha="center",va="center",color="white")
        base+=n
    ax.set_xticks(range(4),["Point\nAxisymmetric","Point\nTriaxial","Plummer matched\nAxisymmetric","Plummer matched\nTriaxial"])
    ax.set_ylabel("Number of specified grid states")
    ax.set_title("Many outer orbits remain uncertified at τ = 20\nUnequal group sizes: three azimuths only for triaxial tides")
    ax.legend(ncols=3,loc="upper left");ax.set_ylim(0,130)
    fig.savefig(FIG/"tidal_coverage.png",dpi=180);plt.close(fig)


def main():
    start=time.perf_counter()
    pairs,boundaries,controls,paudit=run_profiles()
    tides,long,audit=run_tides()
    symmetry=run_symmetry_control()
    make_figures(boundaries,tides,symmetry)
    windows=[b["J_bound"]-a["J_escape"] for a,b in zip(boundaries[::2],boundaries[1::2])]
    result=dict(date="2026-11-06",seconds=time.perf_counter()-start,
                versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
                assumptions=dict(reference_mass="Fixed first-cycle M_ref; profiles may have different total masses",
                                 launch_radius=.49,radial_speeds=[-.05,.05],original_J=.46,
                                 tides="Constant inertial, symmetric, trace-free K in H_Lambda^2 units",
                                 grid_horizon=20,long_horizon=80,guard=1e-9,
                                 rigor="Analytical sufficient conditions; ordinary floating-point evaluations",
                                 population="Designed stress-test grid, not an astronomical population"),
                profiles=dict(configurations=21,phase_windows_positive=sum(w>0 for w in windows),
                              width_min=min(windows),width_max=max(windows),
                              cartesian_controls=len(controls),boundary_audits=len(paudit),
                              boundary_bracket_disagreements=sum(not r["brackets_overlap"] for r in paudit)),
                tides=dict(states=len(tides),counts=dict(Counter(r["label"] for r in tides)),
                           max_work_error=max(r["work_error"] for r in tides),
                           max_axial_lz_error=max(r["lz_change"] for r in tides if r["shape"]=="axisymmetric"),
                           long_subset=len(long),long_counts=dict(Counter(r["label"] for r in long)),
                           tight_audits=len(audit),label_disagreements=sum(r["baseline_label"]!=r["tight_label"] for r in audit)),
                symmetry_control=symmetry)
    (OUT/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2),flush=True)


if __name__=="__main__":main()
