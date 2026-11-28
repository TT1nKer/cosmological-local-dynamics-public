"""Linearized self-gravity, followed by static-orbit work quadratures."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.special import roots_legendre

from check_equilibrium_windows import (B4, A2, BAND, DEFICIT, EPS, ETA, K, L, OM,
    P, PERIOD, PHASES, R, ROOT, geometry, impulse_at_radius,
    initialization)

TMP=ROOT/"tmp/escape_response_dynamics"
LEVELS={"screen":(256,12,.006,2),"coarse":(448,12,.004,2),"fine":(896,24,.002,4),
        "high":(1536,32,.0015,4),"extra":(2048,48,.001,6)}
CYCLES=np.arange(1,29)


def work_on_transit(table, field_dt, bins=24, cycles=CYCLES):
    # Inbound and outbound work are evaluated at the same static radius.
    # h=sqrt(r^2-p^2) removes the square-root transit singularity.
    j=geometry(BAND[0],ETA)[0]
    z,w=roots_legendre(12)
    rad_edges=np.linspace(P,R,bins+1)
    h_edges=np.sqrt(np.maximum(rad_edges**2-P**2,0))
    dh=np.diff(h_edges)
    h=(h_edges[:-1,None]+.5*dh[:,None]*(1+z)).ravel()
    quadrature=(.5*dh[:,None]*w).ravel()*h
    r=np.sqrt(P**2+h*h)
    rr=P**2+(.5*h[:,None]*(1+z))**2
    tau=.5*h*((1/np.sqrt(rr*(j/(rr*P**2)-A2+.5*B4*(rr+P**2))))@w)
    x=r/R*(table.shape[1]-1)
    ix=x.astype(int)
    fx=x-ix
    def field(t):
        u=t/field_dt
        it=u.astype(int)
        ft=u-it
        return ((1-ft)*((1-fx)*table[it,ix]+fx*table[it,ix+1])
                +ft*((1-fx)*table[it+1,ix]+fx*table[it+1,ix+1]))
    clock_vector=np.exp(-1j*PHASES)
    rows=[]
    for cycle in cycles:
        t=(cycle*PERIOD+PHASES/OM)[:,None]
        bands=((field(t+tau)-field(t-tau))*quadrature).reshape(len(PHASES),bins,-1).sum(axis=2)
        work=bands.sum(axis=1)
        harmonics=2*np.mean(bands*clock_vector[:,None],axis=0)
        total=harmonics.sum()
        fit=work.mean()+np.real(total*np.exp(1j*PHASES))
        rows.append(dict(cycle=int(cycle),escapes=int(sum(work>DEFICIT)),peak=float(work.max()),
                         work=work.tolist(),harmonic_real=harmonics.real.tolist(),
                         harmonic_imag=harmonics.imag.tolist(),sum_band_amplitudes=float(sum(abs(harmonics))),
                         net_amplitude=float(abs(total)),harmonic_max_residual=float(max(abs(work-fit)))))
    return rows


def run(exe,tmp,sigma,level,locked, *, profile=None, prefix="", output=TMP, last_window=28):
    cells,phases,dt,stride=LEVELS[level]
    if sigma==0: phases=1
    weights,dj,v,stretch=initialization(cells,phases,sigma,"control")
    a=np.linspace(0,R,cells+1)
    q=1+stretch
    jbar=dj+(K*(1+ETA*(1-a*a/L))-1)
    # impulse_at_radius returns the fractional radial rate, U(r)/r.
    kick=q*(impulse_at_radius(q*a,"A")/EPS if profile is None else profile(q*a))
    nframe=int(np.ceil(((last_window+1)*PERIOD+1)/(dt*stride)))+2
    header=[cells,len(weights),nframe*stride,stride,dt,ETA,int(locked)]
    lines=[" ".join(map(str,header))]
    for i,weight in enumerate(weights):
        lines.append(str(weight))
        lines.extend(" ".join(map(str,b[i])) for b in (q,v,jbar,kick))
    key=prefix+f"{level}_{sigma:g}"+("_locked" if locked else "")
    field_file=tmp/(key+".bin")
    sub=subprocess.run([exe,field_file],input="\n".join(lines),text=True,capture_output=True,check=True)
    field=np.memmap(field_file,dtype=np.float64,mode="r").reshape(nframe+1,cells+1)
    rows=work_on_transit(field,dt*stride,cycles=np.arange(1,last_window+1))
    del field
    field_file.unlink()
    result=dict(sigma=sigma,level=level,cells=cells,phases=phases,dt=dt,locked=locked,
                min_background_jacobian=float(sub.stdout),radial_bins=24,epochs=rows)
    (output/(key+".json")).write_text(json.dumps(result,separators=(",",":"))+"\n")
    print(key,[e["cycle"] for e in rows if e["escapes"]==0],
          [rows[i-1]["escapes"] for i in (17,25)],flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sigmas",nargs="+",type=float,required=True)
    p.add_argument("--level",choices=LEVELS,default="fine")
    p.add_argument("--locked",action="store_true")
    p.add_argument("--workers",type=int,default=2)
    args=p.parse_args()
    TMP.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        exe=tmp/"linear"
        subprocess.run(["c++","-O3","-Wall","-Wextra","-std=c++17",
                        ROOT/"scripts/linear_orbit_response.cpp","-o",exe],check=True)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(lambda s:run(exe,tmp,s,args.level,args.locked),args.sigmas))


if __name__=="__main__":
    main()
