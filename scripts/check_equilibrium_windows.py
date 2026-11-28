"""A phase-mixed, self-gravitating warm equilibrium with the original density profile."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import ellipj, ellipk

from check_warm_escape_windows import BAND, DEFICIT, EPS, ETA, K, L, OM, PERIOD, PHASES, R, ROOT, WINDOWS, follow, geometry

DEST = ROOT/"results/equilibrium_escape_windows"
RAW = ROOT/"tmp/equilibrium_escape_windows"
PROTOCOL = json.loads((DEST/"protocol.json").read_text())
FRACTION = .70
P = R*np.sqrt(BAND[0])
A2 = K*(1+ETA)-1
B4 = K*ETA/L
# Radial cells, orbit phases plus one circular sheet, source dt, output stride, tracer dt
LEVELS = {"coarse": (448, 8, .004, 2, .001),
          "fine": (896, 16, .002, 3, .0005),
          "radial": (1344, 16, .002, 3, .0005),
          "phase": (896, 24, .002, 3, .0005),
          "time": (896, 16, .001, 3, .00025),
          "combined": (1792, 32, .0015, 3, .000375),
          "refined": (2048, 48, .001, 4, .00025)}


def k0(a):
    return K*(1+ETA*(1-a*a/L))


def dm(a):
    return K*a*a*(3*(1+ETA)-5*ETA*a*a/L)


def orbit_state(a, amplitude, theta):
    """Return r/a, radial velocity/a and angular momentum squared/a^4."""
    e = amplitude*(1-a*a/L)
    lower = a*a*(1-e)**2
    third = 2*A2/B4-2*a*a*(1+e*e)
    nu = np.sqrt(.5*B4*(third-lower))
    m = 4*a*a*e/(third-lower)
    sn, cn, dn, _ = ellipj(theta*ellipk(m)/np.pi, m)
    q = np.sqrt((1-e)**2+4*e*sn*sn)
    return q, 4*e*nu*sn*cn*dn/q, .5*B4*(1-e*e)**2*third


def angles(n):
    return (np.arange(n)+.5)*2*np.pi/n


def moments_at_focus(amplitude, n=128):
    theta = angles(n)
    a = np.full(n, P)
    h = 2e-6*R
    for _ in range(6):
        q = orbit_state(a, amplitude, theta)[0]
        hi = (a+h)*orbit_state(a+h, amplitude, theta)[0]
        lo = (a-h)*orbit_state(a-h, amplitude, theta)[0]
        derivative = (hi-lo)/(2*h)
        a -= (a*q-P)/derivative
    q, rate, _ = orbit_state(a, amplitude, theta)
    assert np.max(abs(a*q-P)) < 1e-12
    weight = FRACTION*dm(a)/(derivative*dm(P))
    sigma = np.sqrt(np.mean(weight*(a*rate)**2))/(P*np.sqrt(k0(P)-1))
    return float(sigma), float(np.mean(weight)), float(np.mean(weight*a*rate))


@lru_cache
def eccentricity(sigma):
    if sigma == 0:
        return 0.
    return brentq(lambda b:moments_at_focus(b)[0]-sigma, 0, .09, xtol=1e-14)


def positivity_bound(amp):
    # Bound occupied density using eccentric anomaly rather than time phase.
    m_bound = 4*L*amp/(2*A2/B4-3*L*(1+amp)**2)
    upper = (FRACTION*3*(1+ETA)/(3-2*ETA)
             /((1-amp)**2*(1-2*amp)*np.sqrt(1-m_bound)))
    return float(1-upper)


def residual_ratio(grid, amp, samples):
    """Return M_c(r)/r^3 after averaging eccentric-orbit masses at fixed radius."""
    eccentric = np.zeros_like(grid)
    for theta in angles(samples):
        q = orbit_state(grid, amp, theta)[0]
        h = CubicSpline(grid*q, q-1)(grid)
        inv = 1/(1+h)
        eccentric += k0(grid*inv)*inv**3
    return k0(grid)-FRACTION*eccentric/samples


def impulse_at_radius(r,mode):
    if mode in ("reversal", "coarse_candidate"):
        from reverse_escape_profile import coefficients_for, fractional_rate
        return EPS*fractional_rate((r/R)**2, coefficients_for(mode))
    pair=json.loads((ROOT/"results/escape_inverse/checks.json").read_text())["ambiguities"][-1]
    g=CubicSpline(np.square(pair["radius"]), pair["profiles"][{"A":0,"B":1}[mode]])
    return -2*EPS*OM*(g(r*r,1)-g(L,1))/(K*(3*(1+ETA)-5*ETA*r*r/L))


def initialization(cells, phases, sigma, mode):
    a = np.linspace(0, R, cells+1)
    amp = eccentricity(sigma)
    if positivity_bound(amp) <= 0:
        raise ValueError("residual density not certified positive")
    # Use an independent, finer quadrature for the stationary density closure.
    grid = np.linspace(0, R, 2*cells+1)
    residual = residual_ratio(grid, amp, 96)
    mu = np.cbrt(residual)
    cold_target = np.cbrt((1-FRACTION)*k0(a))
    cold_q = cold_target*CubicSpline(grid*mu, 1/mu)(a*cold_target)
    cold_q[-1]=1
    q, v, j = orbit_state(a[None,:], amp, angles(phases)[:,None])
    stretch = np.vstack((q-1, cold_q-1))
    rate = np.vstack((v, np.zeros_like(a)))
    jbar = np.vstack((np.broadcast_to(j,q.shape),cold_q**4*(k0(a*cold_q)-1)))
    if mode != "control":
        rate += (1+stretch)*impulse_at_radius(a*(1+stretch),mode)
    correction = jbar-(k0(a)-1)
    stretch[:,-1]=0
    rate[:,-1]=0
    correction[:,-1]=0
    weights=np.r_[np.full(phases,FRACTION/phases),1-FRACTION]
    return weights, correction, rate, stretch


def case_key(level,mode,sigma,route):
    return f"{level}_{mode}_{sigma:g}_{route}"


def run_case(exe, tmp, case, scan=False, wait_periods=0, work_bins=0, last_window=28):
    level,mode,sigma,route=case
    cells, phases, dt, stride, tracer_dt = LEVELS[level]
    if sigma==0:
        phases=1
    key=case_key(*case)+("_scan" if scan else "")
    if scan and last_window != 28:
        key += f"_to{last_window}"
    if work_bins:
        key += f"_bins{work_bins}"
    if wait_periods:
        key+=f"_wait{wait_periods:g}"
    w,dj,v,h=initialization(cells, phases, sigma, "control" if wait_periods else mode)
    tau=geometry(BAND[0],ETA)[2]
    frame=stride*dt
    cycles=list(range(1,last_window+1)) if scan else WINDOWS
    windows=[(int(np.floor((c*PERIOD-tau)/frame))-1,
              int(np.ceil(((c+1)*PERIOD+2.2*tau)/frame))+3) for c in cycles]
    segments=windows
    if scan:
        mid=(windows[0][0]+windows[-1][1])//2
        segments=[(windows[0][0],mid),(mid+1,windows[-1][1])]
    header=[cells,len(w),stride,*segments[0],*segments[1],dt,ETA,EPS,
            {"shared":2,"direct":1,"sheet":3}[route]]
    stream=" ".join(map(str,header))+"\n"+"\n".join(" ".join(map(str,ar.ravel())) for ar in (w,dj,v,h))
    burn=round(wait_periods*PERIOD/dt)
    if burn:
        kick=impulse_at_radius(np.linspace(0,R,cells+1),mode)
        stream+="\n"+str(burn)+"\n"+" ".join(map(str,kick))
    field=tmp/(key+".bin")
    sim=subprocess.run([exe,field,"--delayed-impulse" if burn else "--initial-stretch"],input=stream,capture_output=True,text=True)
    if sim.returncode:
        raise RuntimeError(f"{key}: {sim.stderr.strip()}")
    diag=json.loads(sim.stdout)
    packets=np.memmap(field,dtype=np.float64,mode="r").reshape(-1,cells+1)
    epochs=[]
    edges = np.linspace(P, R, work_bins+1) if work_bins else None
    used=0
    for cycle,(lo,hi) in zip(cycles,windows):
        offset=lo-segments[0][0] if scan else used
        size=hi+1-lo
        data=follow(packets[offset:offset+size],lo*frame,frame,tracer_dt,ETA,EPS,cycle,BAND,PHASES,work_edges=edges)
        if data["energy_classification_disagreements"] or data["max_scaled_energy_residual"]>1e-6:
            raise ArithmeticError(f"{key}: tracer energy mismatch")
        work=data["kicks"][0]
        epochs.append(dict(cycle=cycle,escapes=data["escape_counts"][0],peak=max(work),
                           minimum=min(work),energy_check=data["max_scaled_energy_residual"],work=work))
        if work_bins:
            epochs[-1].update(harmonic_real=data["bin_harmonic_real"][0],
                              harmonic_imag=data["bin_harmonic_imag"][0],
                              bin_closure_error=data["bin_closure_error"])
        used+=size
    assert len(packets)==sum(hi-lo+1 for lo,hi in segments)
    del packets
    field.unlink()
    out=dict(level=level,mode=mode,sigma=sigma,route=route,phases=phases,cells=cells,dt=dt,
             epsilon=EPS,waiting_time=burn*dt,diagnostics=diag,epochs=epochs)
    (RAW/(key+".json")).write_text(json.dumps(out,separators=(",",":"))+"\n")
    print(key,[(e['escapes'],round(e['minimum'],5),round(e['peak'],5)) for e in epochs],
          'mass',format(diag['max_mass_offset_sampled'],'.3g'),'spacing',round(diag['min_sheet_jacobian'],3),flush=True)


def suite():
    """Key experiments, successful independent refinements and exploratory scans."""
    cases=[(level,mode,s,"shared",False) for level in ("coarse","fine")
           for s in (0.,.003,.01) for mode in ("control","A")]
    cases.extend((level,"A",s,"shared",False) for level in ("radial","phase","time")
                 for s in (.003,.01))
    cases.extend(("fine","A",s,"direct",False) for s in (.01,.02))
    cases.append(("fine","A",.01,"sheet",False))
    cases.extend((level,mode,.03,"sheet",False)
                 for level in ("coarse","fine","radial","phase","time","combined")
                 for mode in ("control","A"))
    cases.extend((level,"A",.01,"shared",True) for level in ("fine","phase"))
    cases.extend((level,"A",s,"sheet",True) for level in ("fine","radial") for s in (.02,.03))
    cases.append(("fine","control",.02,"sheet",True))
    cases.extend((level,mode,.02,"sheet",False) for level in ("phase","time")
                 for mode in ("control","A"))
    return [(*case,0) for case in cases]+[("fine","A",s,"sheet",False,5.375) for s in (.01,.03)]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels",nargs="+",default=["coarse","fine"],choices=LEVELS)
    p.add_argument("--sigmas",nargs="+",type=float,default=PROTOCOL["target_sigma_over_circular_speed"])
    p.add_argument("--modes",nargs="+",default=["control","A"],choices=["A","B","control","reversal","coarse_candidate"])
    p.add_argument("--route",default="auto",choices=["auto","direct","shared","sheet"])
    p.add_argument("--wait-periods",type=float,default=0,help="evolve the source freely before applying the impulse")
    p.add_argument("--suite",action="store_true",help="reproduce the archived experiment suite")
    p.add_argument("--work-bins",type=int,default=0,help="track passive radial work contributions on the live tracer orbits")
    p.add_argument("--last-window",type=int,default=28,help="last reference window when scanning")
    p.add_argument("--scan",action="store_true",help="exploratory scan of reference periods 1 through 28")
    p.add_argument("--workers",type=int,default=2)
    args=p.parse_args()
    if args.last_window < 1:
        p.error("last window must be positive")
    if args.wait_periods<0 or args.work_bins<0 or args.workers<1 or any(s<0 for s in args.sigmas):
        p.error("width, delay and bin count must be nonnegative, and at least one worker is needed")
    if not args.suite and args.wait_periods and "control" in args.modes:
        p.error("select an impulse with --modes A or B for delayed launches")
    RAW.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        tmp=Path(folder)
        exe=tmp/"source"
        subprocess.run(["c++","-O3","-std=c++17","-Wall","-Wextra",
                        ROOT/"scripts/evolve_warm_escape_source.cpp","-o",exe],check=True)
        cases=(suite() if args.suite else [(l,m,s,("sheet" if s>=.02 else "shared") if args.route=="auto" else args.route,
                                            args.scan,args.wait_periods) for l in args.levels
                                           for s in args.sigmas for m in args.modes])
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(lambda c: run_case(exe,tmp,c[:4],c[4],c[5],args.work_bins,args.last_window),cases))


if __name__=="__main__":
    main()
