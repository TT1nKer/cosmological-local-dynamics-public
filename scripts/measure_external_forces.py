"""Resolve actual signed force histories in the moving Local Group controls."""
from itertools import combinations
import json

import numpy as np

from passage_forcing import (CASES,G,KPC_OVER_KMS_GYR,MEASUREMENTS,OUT,Halo,basis,
                             boundary_table,expansion,quasi_normals)
from tucana_moving_hosts import EQ_TO_GAL, phases, potential, stats

SOURCES=("MW","M33","LMC")


def measure(pos,vel,masses,cores,n,sky,steps,years=6.):
    t=np.linspace(0.,years/KPC_OVER_KMS_GYR,steps+1)
    a,h,k=sky.at(t)
    dt=t[1]
    x,v=pos.copy(),vel.copy()
    pairs=list(combinations(range(len(x)),2))
    source_rows={0:0,2:1,3:2}
    def field(x,kappa):
        acc=kappa*x
        contributions=np.zeros((4,x.shape[1]))
        for i,j in pairs:
            d=x[j]-x[i]
            delta=d/(np.einsum("ij,ij->i",d,d)+cores[i]**2+cores[j]**2)[:,None]**1.5
            from_i=-G*masses[i]*delta
            from_j=G*masses[j]*delta
            acc[i]+=from_j
            acc[j]+=from_i
            if j==4 and i in source_rows:
                contributions[source_rows[i]]+=from_i@n
            if j==1:
                contributions[source_rows[i]]-=from_i@n
            if i==1 and j in source_rows:
                contributions[source_rows[j]]-=from_j@n
            if i==1 and j==4:
                contributions[3]=from_i@n
        return acc,contributions
    r=x[4]-x[1]
    start=-(r@n)
    B=(v[4]-v[1])@n
    p0=B+h[0]*start
    acc,f=field(x,k[0])
    q=np.zeros_like(f)
    displacement=np.zeros_like(f)
    positive=np.zeros_like(B)
    peak=np.zeros_like(B)
    peak_components=q[:3].copy()
    when=np.zeros_like(B)
    lam=0.
    minimum=np.linalg.norm(r,axis=1)
    reconstruction_error=0.
    series=[]
    for j in range(1,steps+1):
        v-=.5*dt*acc
        x-=dt*v
        acc,nxt=field(x,k[j])
        v-=.5*dt*acc
        qnext=q+.5*dt*(a[j-1]*f+a[j]*nxt)
        displacement+=.5*dt*(q/a[j-1]**2+qnext/a[j]**2)
        positive+=.5*dt*(a[j-1]*np.maximum(0,f[:3].sum(axis=0))+a[j]*np.maximum(0,nxt[:3].sum(axis=0)))
        lam+=.5*dt*(a[j-1]**-2+a[j]**-2)
        measure=displacement[:3]/lam
        total=measure.sum(axis=0)
        higher=total>peak
        peak[higher]=total[higher]
        peak_components[:,higher]=measure[:,higher]
        when[higher]=t[j]*KPC_OVER_KMS_GYR
        r=x[4]-x[1]
        radius=np.linalg.norm(r,axis=1)
        minimum=np.minimum(minimum,radius)
        location=-(r@n)
        reconstructed=p0+(start-location/a[j])/lam-displacement[3]/lam
        reconstruction_error=max(reconstruction_error,float(max(abs(reconstructed-total))))
        if j%(steps//60)==0:
            series.append([t[j]*KPC_OVER_KMS_GYR,*measure[:,0],total[0],reconstructed[0]])
        f,q=nxt,qnext
    return dict(X=start,B=B,peak=peak,positive=positive,when=when,components=peak_components,
                signed_end=q[:3].sum(axis=0),minimum=minimum,end=radius,
                reconstruction_error=reconstruction_error,series=series)


def main():
    info=json.loads((MEASUREMENTS/"measurements.json").read_text())
    prior=json.loads((MEASUREMENTS/"moving_hosts.json").read_text())
    draws=np.vstack([np.zeros(11),quasi_normals(10,11,160331)])
    pos,vel=phases(info,draws,"HST","Santos2023",True)
    n=basis(info["M31"]["center_deg"])[0] @ EQ_TO_GAL.T
    out=dict(years=6.,error_draws=len(draws)-1,external_sources=SOURCES,curve_halo="point4",
             series_columns=["lookback_gyr",*SOURCES,"sum","reconstructed"],cases=[])
    for case in CASES:
        sky=expansion(case)
        curve=boundary_table(0.,6./KPC_OVER_KMS_GYR,300.,Halo("point4"),sky,launches=8001)
        for mw,m31 in ((1.,2.),(2.,4.)):
            masses,cores=potential(mw,m31,True)
            full=measure(pos,vel,masses,cores,n,sky,600)
            J=np.maximum(0.,full["B"]-curve(full["X"]))
            gap=J-full["peak"]
            ids=np.unique(np.r_[0:33,np.argmin(gap),np.argmax(full["peak"])])
            fine=measure(pos[:,ids],vel[:,ids],masses,cores,n,sky,1200)
            conv=float(max(abs(full["peak"][ids]-fine["peak"])))
            if conv>1. or fine["reconstruction_error"]>.4:
                raise ArithmeticError((conv,fine["reconstruction_error"]))
            if case=="static":
                ref=next(r for r in prior["runs"] if r["tucana"]=="HST" and r["M31_PM"]=="Santos2023"
                         and r["satellites"] and r["MW_mass_1e12"]==mw and r["M31_mass_1e12"]==m31)
            else:
                ref=next(r for r in prior["cosmology"] if not r.get("paired") and r["MW_mass_1e12"]==mw
                         and r["M31_mass_1e12"]==m31 and (r["delta"]>0)==(case=="rolling_plus"))
            reference_error=full["end"][0]-ref["summary"]["M31"]["direct_at_six_gyr_kpc"]
            if abs(reference_error)>.02:
                raise ArithmeticError(reference_error)
            out["cases"].append(dict(background=case,MW_mass_1e12=mw,M31_mass_1e12=m31,
                central=dict(required_kms=J[0],supplied_effective_kms=full["peak"][0],
                    epoch_of_peak_gyr=full["when"][0],sources_at_peak_kms=dict(zip(SOURCES,full["components"][:,0])),
                    positive_weighted_total_kms=full["positive"][0],signed_weighted_net_kms=full["signed_end"][0],
                    min_3d_separation_kpc=full["minimum"][0]),
                sampled=dict(gap_kms=stats(gap[1:]),effective_kms=stats(full["peak"][1:]),
                    insufficient_count=int(sum(gap[1:]>0)),entered_count=int(sum(full["minimum"][1:]<=300))),
                coarse_force_position_reconstruction_max_error_kms=full["reconstruction_error"],
                refined_force_position_reconstruction_max_error_kms=fine["reconstruction_error"],
                max_refinement_effective_change_kms=conv,earlier_end_separation_difference_kpc=reference_error,
                central_series=full["series"]))
            print(case,mw,m31,J[0],full["peak"][0],gap[1:].min(),flush=True)
    (OUT/"moving_sources.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
