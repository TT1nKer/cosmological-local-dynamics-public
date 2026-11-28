"""Independent equilibrium, orbit, folded-cell mass and outcome checks."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import ellipk, roots_legendre

from check_equilibrium_windows import (case_key, suite, A2, BAND, B4, DEFICIT, DEST, EPS, ETA,
    FRACTION, K, L, LEVELS, P, PERIOD, PROTOCOL, R, RAW, ROOT, WINDOWS,
    dm, eccentricity, k0, orbit_state, positivity_bound, residual_ratio)


def check_distribution(sigma):
    amplitude=eccentricity(sigma)
    # A fresh quadrature in eccentric anomaly, independent of the uniform
    # time-angle quadrature used to build the circular density correction.
    nodes,weight=roots_legendre(144)
    u=.5*np.pi*(1+nodes)
    r=np.r_[np.linspace(.002*R,.999*R,200),P][:,None]
    a=np.broadcast_to(r,(len(r),len(u))).copy()
    for _ in range(8):
        e=amplitude*(1-a*a/L)
        q=np.sqrt(1+e*e-2*e*np.cos(2*u))
        jac=q-2*amplitude*a*a*(e-np.cos(2*u))/(L*q)
        a-=(a*q-r)/jac
    third=2*A2/B4-2*a*a*(1+e*e)
    nu=np.sqrt(.5*B4*(third-a*a*(1-e)**2))
    m=2*B4*a*a*e/nu**2
    dn=np.sqrt(1-m*np.sin(u)**2)
    mass_per_radius=FRACTION*dm(a)/jac*(np.pi/4)*weight/(ellipk(m)*dn)
    vr=a*4*e*nu*np.sin(u)*np.cos(u)*dn/q
    grid=np.linspace(0,R,2049)
    mu=CubicSpline(grid,residual_ratio(grid,amplitude,96))
    radius=r[:,0]
    circular_density=(3*mu(radius)+radius*mu(radius,1))*radius**2
    ratio=(mass_per_radius.sum(axis=1)+circular_density)/dm(radius)
    recovered=np.sqrt(np.sum(mass_per_radius[-1]*vr[-1]**2)/dm(P))/(P*np.sqrt(k0(P)-1))
    if np.max(abs(ratio-1))>5e-7 or abs(recovered-sigma)>1e-10:
        raise ValueError("independent equilibrium density or width check failed")
    # Independently integrate an intermediate eccentricity orbit in the exact
    # potential over the full experiment horizon; compare absolute motion.
    guide=.71*R
    theta=.87
    init_q,init_v,j=orbit_state(guide,amplitude,theta)
    e=amplitude*(1-guide**2/L)
    gap=2*A2/B4-2*guide**2*(1+e**2)-guide**2*(1-e)**2
    radial_frequency=np.pi*np.sqrt(B4*gap/2)/ellipk(4*guide**2*e/gap)
    def rhs(t,state):
        q,v=state
        return v,j/q**3-(k0(guide*q)-1)*q
    ts=np.linspace(0,27*PERIOD,151)
    numerical=solve_ivp(rhs,(0,ts[-1]),(init_q,init_v),method="DOP853",
                        t_eval=ts,rtol=1e-12,atol=1e-14)
    q2,v2,_=orbit_state(guide,amplitude,theta+radial_frequency*ts)
    orbit_error=np.max(abs(numerical.y-np.array([q2,v2])))
    if not numerical.success or orbit_error>1e-8:
        raise ValueError("elliptic orbit disagrees with independent dynamics")
    return dict(sigma=sigma,recovered_sigma=recovered,eccentricity_scale=amplitude,
                certified_min_circular_density_fraction=positivity_bound(amplitude),
                min_sampled_circular_fraction=float(np.min(circular_density/dm(radius))),
                max_relative_density_closure_error=float(np.max(abs(ratio-1))),
                orbit_absolute_error=float(orbit_error))


def check_folded_mass():
    # Give the production code a many-valued radius map and request its field
    # at time zero. Compare with direct positive initial-cell integrals.
    cells=256
    a=np.linspace(0,R,cells+1)
    r=a+.085*R*np.sin(7*np.pi*a/R)*np.sin(np.pi*a/R)
    h=np.zeros_like(a)
    h[1:]=r[1:]/a[1:]-1
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/"source"
        buf=Path(td)/"field"
        subprocess.run(["c++","-O3","-std=c++17",ROOT/"scripts/evolve_warm_escape_source.cpp",
                        "-o",exe],check=True)
        # Both requested epochs equal zero, so the writer emits one frame.
        header=[cells,1,1,0,0,0,0,.002,ETA,EPS,3]
        source=" ".join(map(str,header))+"\n1\n"+"\n".join(" ".join(map(str,x))
            for x in (0*a,0*a,h))
        sim=subprocess.run([exe,buf,"--initial-stretch"],input=source,text=True,
                           capture_output=True,check=True)
        measured=np.fromfile(buf)*EPS+k0(a)*a**3
    mass=lambda x:k0(x)*x**3
    expected=[]
    for x in a:
        fraction=np.clip((x-r[:-1])/np.diff(r),0,1)
        cut=mass(a[:-1]+np.diff(a)*fraction)
        expected.append(np.sum(np.where(np.diff(r)>0,cut-mass(a[:-1]),mass(a[1:])-cut)))
    err=float(np.max(abs(measured-expected)))
    folds=json.loads(sim.stdout)["max_folded_cells"]
    if err>3e-14 or folds<1:
        raise ValueError("folded mass check failed")
    return dict(negative_slope_cells=folds, max_absolute_mass_error=err)


def plot(runs):
    fig,axes=plt.subplots(1,2,figsize=(9,3.5),layout="constrained")
    for sigma,color in [(.01,"#117c78"),(.02,"#6c5aa2"),(.03,"#ae4739")]:
        r=runs[f"fine_A_{sigma:g}_{'sheet' if sigma>=.02 else 'shared'}_scan"]
        axes[0].plot([e["cycle"] for e in r["epochs"]],[e["escapes"] for e in r["epochs"]],
                     marker=".",color=color,label=f"{100*sigma:g}%")
    for x in WINDOWS:
        axes[0].axvline(x,color="0.55",ls=":",lw=1)
    axes[0].set(xlabel="Reference window",ylabel="Escapes per 384 launches",title="Time of first passage")
    axes[0].set_ylim(-6,195)
    axes[0].legend(title="Initial radial dispersion",loc="upper center",ncol=3,
                   frameon=False,fontsize=8,title_fontsize=8)
    for cycle,color in [(17,"#117c78"),(25,"#ae4739")]:
        sigmas=[0,.003,.01,.02,.03]
        records=[runs[f"fine_A_{s:g}_{'sheet' if s>=.02 else 'shared'}"+("_scan" if s==.02 else "")] for s in sigmas]
        axes[1].plot(100*np.array(sigmas),[next(e["peak"] for e in row["epochs"] if e["cycle"]==cycle)
                     for row in records],color=color,marker="o",label=f"Window {cycle}")
    axes[1].axhline(DEFICIT,ls="--",color=".35",lw=1,label="Escape threshold")
    axes[1].set(xlabel="Radial dispersion at pericentre (% of circular speed)",
                ylabel="Largest scaled energy gain",title="Energy margin")
    axes[1].legend(frameon=False,fontsize=8)
    fig.savefig(ROOT/"figures/equilibrium_escape_windows.png",dpi=180)
    plt.close(fig)


def audit(runs):
    if not all(len(e["work"])==384 and sum(w>DEFICIT for w in e["work"])==e["escapes"]
               and max(e["work"])==e["peak"] and min(e["work"])==e["minimum"]
               for r in runs.values() for e in r["epochs"]):
        raise ValueError("phase-data integrity check failed")
    geometry={s:check_distribution(s) for s in [.003,.01,.02,.03]}
    primary={}
    for sigma in PROTOCOL["target_sigma_over_circular_speed"]:
        route="sheet" if sigma==.03 else "shared"
        base=runs[f"fine_A_{sigma:g}_{route}"]
        control=runs[f"fine_control_{sigma:g}_{route}"]
        selected=[r for r in runs.values() if r["sigma"]==sigma and r["mode"]=="A"
                  and len(r["epochs"])==2 and not r.get("waiting_time",0)]
        counts=[e["escapes"] for e in base["epochs"]]
        peaks=np.array([e["peak"] for e in base["epochs"]])
        shifts=np.max([abs(peaks-[e["peak"] for e in r["epochs"]]) for r in selected],axis=0)
        control_max=max(max(abs(e["minimum"]),abs(e["peak"])) for e in control["epochs"])
        for r in (r for r in runs.values() if r["mode"]=="control" and r["sigma"]==sigma):
            if any(e["escapes"] or max(abs(e["minimum"]),abs(e["peak"]))>=.0375 for e in r["epochs"]):
                raise ValueError("unforced control failed")
        if np.any(abs(peaks-DEFICIT)<=shifts):
            raise ValueError("unresolved primary work margin")
        primary[sigma]=dict(counts=counts,peaks=peaks.tolist(),peak_changes=shifts.tolist(),
             count_ranges=[[min(r["epochs"][i]["escapes"] for r in selected),
                            max(r["epochs"][i]["escapes"] for r in selected)] for i in (0,1)],
             control_max_abs_work=control_max,control_diagnostics=control["diagnostics"])
    old=json.loads((ROOT/"results/live_escape_modes/checks.json").read_text())["window_test"]["modes"][0]
    if [e["escapes"] for e in runs["fine_A_0_shared"]["epochs"]]!=[e["escape_counts"][0] for e in old["epochs"]]:
        raise ValueError("cold control failed")
    quiet={}
    for sigma in (.01,.02,.03):
        scanned=[r for key,r in runs.items() if key.endswith("_scan") and r["sigma"]==sigma and r["mode"]=="A"]
        quiet[sigma]=[e["cycle"] for e in scanned[0]["epochs"] if e["escapes"]==0]
        if any([e["cycle"] for e in r["epochs"] if e["escapes"]==0]!=quiet[sigma] for r in scanned):
            raise ValueError("scan timing differs across resolutions")
    delays={}
    for s in (.01,.03):
        r=runs[f"fine_A_{s:g}_sheet_wait5.375"]
        delays[s]=dict(counts=[e["escapes"] for e in r["epochs"]],waiting_time=r["waiting_time"],
                       max_mass_offset_at_impulse=r["diagnostics"]["mass_offset_at_delayed_kick"])
    forecast=json.loads((DEST/"intermediate_forecast.json").read_text())
    measured=[e["escapes"] for e in runs["fine_A_0.02_sheet_scan"]["epochs"]]
    return dict(distributions=geometry,fold_test=check_folded_mass(),primary=primary,
                quiet_windows=quiet,delayed_kicks=delays,intermediate_forecast=dict(predicted=forecast["quiet_windows"],
                actual=quiet[.02],count_errors=(np.array(measured)-forecast["counts"]).tolist()),
                cases={key:{**r,"epochs":[{k:v for k,v in e.items() if k!="work"} for e in r["epochs"]]}
                       for key,r in runs.items()})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package",action="store_true",help="archive the completed production suite")
    args=parser.parse_args()
    archive=DEST/"work.json.gz"
    if args.package:
        runs={}
        for lev,m,s,route,scan,delay in suite():
            key=case_key(lev,m,s,route)+("_scan" if scan else "")+(f"_wait{delay:g}" if delay else "")
            runs[key]=json.loads((RAW/(key+".json")).read_text())
    else:
        runs=json.loads(gzip.decompress(archive.read_bytes()))
    result=audit(runs)
    if args.package:
        archive.write_bytes(gzip.compress(json.dumps(runs,separators=(",",":"),sort_keys=True).encode(),mtime=0))
    (DEST/"checks.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    plot(runs)
    print(len(runs),"simulations;",sum(len(r["epochs"])*384 for r in runs.values()),"launch classifications")


if __name__=="__main__":
    main()
