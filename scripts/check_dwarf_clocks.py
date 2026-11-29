"""Compare resolved-star t90 to forward-time entries in a bracket of MW/M31 histories."""
from itertools import combinations,product
import json

import numpy as np
from passage_forcing import FlatLCDM,G,KPC_OVER_KMS_GYR as UNIT,MEASUREMENTS
from tucana_moving_hosts import M31_PM,phases,potential,quasi_normals

OUT=MEASUREMENTS.parent/"tucana_followup"
# Table 2 of Albers et al. 2019: logarithmic years, lower/upper total errors.
CLOCK={"Tucana":(9.88,.13,.04),"Cetus":(9.95,.05,.04)}
SKY=FlatLCDM(.0674,.315)


def ages(name):
    c,l,u=CLOCK[name]
    return 10**(np.array([c-l,c,c+u])-9)


def integrate_entries(x,v,m0,cores,ac,steps,years=11.):
    """Interpolate signed-radius crossings. Return oldest known entry and ancient censor."""
    x,v=x.copy(),-v.copy()
    ts=np.linspace(0,years,steps+1)
    a,h,k=SKY.at(ts/UNIT)
    fac=np.exp(-2*ac*(1/a-1))
    # Static mass scenarios keep their potential cores fixed. The R200c
    # sensitivity always follows the instantaneous critical density.
    rfac=(fac*(SKY.h0/h)**2)**(1/3)
    ef=np.ones_like(a) if ac==0 else rfac
    dt=(ts[1]-ts[0])/UNIT
    pairs=list(combinations(range(len(m0)),2))
    host_r0=(G*m0[:2]/(100*SKY.h0**2))**(1/3)
    def field(i):
        acc=k[i]*x
        for m,n in pairs:
            d=x[n]-x[m]
            r2=(d*d).sum(axis=1)+(cores[m]**2+cores[n]**2)*ef[i]**2
            q=G*fac[i]*d/r2[:,None]**1.5
            if m0[n]:acc[m]+=m0[n]*q
            acc[n]-=m0[m]*q
        return acc
    def gaps(i):
        dist=np.linalg.norm(x[-1]-x[:2],axis=2)
        return np.stack([dist-300.,dist-host_r0[:,None]*rfac[i]])
    old=gaps(0)
    if np.any(old<0):raise ValueError("A present member needs a separate censor rule")
    oldest=np.zeros(old.shape)
    entered_by6=np.zeros(old.shape,dtype=bool)
    acc=field(0)
    for j in range(1,steps+1):
        v+=.5*dt*acc
        x+=dt*v
        acc=field(j);v+=.5*dt*acc
        nxt=gaps(j)
        if ts[j]<=6+1e-10:entered_by6|=(nxt<0)
        # Leaving the aperture when integrating backward is entry in forward time.
        cross=(old<=0)&(nxt>0)
        if np.any(cross):
            f=-old[cross]/(nxt[cross]-old[cross])
            oldest[cross]=ts[j-1]+(ts[j]-ts[j-1])*f
        old=nxt
    censor=old<=0
    oldest[censor]=years
    return oldest,censor,entered_by6


def stats(t,cut,seen,clocks):
    oldest=t.max(axis=0)
    hit=oldest>0
    complete=hit & ~np.any(cut,axis=0)
    finite=oldest[complete]
    return dict(n=len(hit),any_in_6=int(np.any(seen,axis=0).sum()),any_in_11=int(hit.sum()),
                inside_at_11=int(np.any(cut,axis=0).sum()),earliest_entry_observed_p10_p50_p90_gyr=np.quantile(finite,[.1,.5,.9]).tolist() if len(finite) else None,
                oldest_entry_at_least_clock=[int((oldest>=tq).sum()) for tq in clocks],
                by_host_at_least_central_clock=[int((s>=clocks[1]).sum()) for s in t],
                by_host_inside_at_11=cut.sum(axis=1).tolist())


def main():
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    z=np.vstack([np.zeros(11),quasi_normals(10,11,74239)])
    settings=[(.8,1.),(1.,2.),(2.,4.)]
    output=dict(clocks_source="https://doi.org/10.1093/mnras/stz2903",orbit_source="https://arxiv.org/html/2509.11299v2",
                growth_law="M(a)/M0 = exp[-2 ac (1/a - 1)]",sobol_draws=1024,seed=74239,clock_order=["lower_total","central","upper_total"],runs=[])
    for name in CLOCK:
        clocks=ages(name)
        for pm,(mw,m31),ac in product(M31_PM,settings,(0.,.35)):
            x,v=phases(data,z,"HST",pm,True,galaxy=name)
            masses,cores=potential(mw,m31,True)
            t,censor,seen=integrate_entries(x,v,masses,cores,ac,1760)
            # Includes fragile classifications as well as a fixed subset.
            margins=np.min(abs(t[:,:,:,None]-clocks),axis=(0,1,3))
            ix=np.unique(np.r_[np.arange(33),np.argsort(margins)[:20]])
            fine,c2,s2=integrate_entries(x[:,ix],v[:,ix],masses,cores,ac,3520)
            maxdiff=float(abs(fine-t[:,:,ix]).max())
            changed=int(np.count_nonzero((fine[:,:,:,None]>=clocks)!=(t[:,:,ix,None]>=clocks)))
            # Use the finer histories for threshold-adjacent draws and disclose the changes.
            censor_changes=int(np.count_nonzero(c2!=censor[:,:,ix]))
            t[:,:,ix]=fine;censor[:,:,ix]=c2;seen[:,:,ix]=s2
            row=dict(galaxy=name,pm=pm,mass_1e12=[mw,m31],ac=ac,t90_gyr=clocks.tolist(),
                     refinement=dict(n=len(ix),max_entry_change_gyr=maxdiff,clock_classifications_changed=changed,
                                     censor_changes=censor_changes))
            for q,aperture in enumerate(("fixed300","R200c")):
                row[aperture]=stats(t[q,:,1:],censor[q,:,1:],seen[q,:,1:],clocks)
                row[aperture]["nominal_oldest_entry_by_host_gyr"]=t[q,:,0].tolist()
            output["runs"].append(row)
        print(name,clocks,flush=True)
    (OUT/"quenching.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
