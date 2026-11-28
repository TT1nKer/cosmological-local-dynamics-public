"""Out-of-sample orbit histories in a public hydrodynamical Local Group analog."""
import argparse
import json

import numpy as np
from scipy.integrate import cumulative_trapezoid

from passage_forcing import G,KPC_OVER_KMS_GYR,OUT,FlatLCDM,Halo,boundary_table


def effective(t,r,row,sky,b):
    """Residual equals all acceleration beyond the fixed 4e12 point reference."""
    n=np.array(row["axis"])
    x=-r@n
    end=t[-1]
    crossed=np.flatnonzero(x<=b)
    if len(crossed):
        j=crossed[0]
        fraction=(x[j-1]-b)/(x[j-1]-x[j])
        end=t[j-1]+fraction*(t[j]-t[j-1])
        r=np.vstack([r[:j],r[j-1]+fraction*(r[j]-r[j-1])])
        t=np.r_[t[:j],end]
        x=-r@n
    a,h,_=sky.at(t)
    lam=cumulative_trapezoid(1/a**2,t,initial=0.)
    proj=G*4e12*x/np.linalg.norm(r,axis=1)**3
    q=cumulative_trapezoid(a*proj,t,initial=0.)
    work=cumulative_trapezoid(q/a**2,t,initial=0.)
    # Use the root from the published tree to cancel the small coordinate
    # quantization at s=0. Catalog and tree relative positions are cross-checked.
    C=row["B"]+h[0]*x[0]+(x[0]-x[1:]/a[1:]-work[1:])/lam[1:]
    ok=t[1:]*KPC_OVER_KMS_GYR>.25
    return dict(at_plane_or_end_kms=float(C[-1]),peak_lookback_gyr=float(t[1:][np.argmax(C)]*KPC_OVER_KMS_GYR),max_kms=max(0.,float(np.max(C))),
                max_after_first_250Myr_kms=max(0.,float(np.max(C[ok]))) if any(ok) else None,
                plane_lookback_gyr=float(end*KPC_OVER_KMS_GYR) if len(crossed) else None)


def run(destination):
    data=json.loads((destination/"fire_selection.json").read_text())
    rows=data["assignments"]
    sky=FlatLCDM(data["hubble"],data["omega_m"])
    outputs=[]
    tracks=np.load(destination/"fire_tracks.npz")
    clock=tracks["clock"]
    time=sky.lookback(clock[:,1])
    clock_err=max(abs(clock[:,4]-time*KPC_OVER_KMS_GYR))
    b=300.
    for years in (6.,11.):
        end=years/KPC_OVER_KMS_GYR
        curve=boundary_table(0.,end,b,Halo("point4"),sky,launches=8001)
        result=[]
        for i,row in enumerate(rows):
            snap=tracks[f"snap_{i}"]
            good=~tracks[f"phantom_{i}"]
            s=time[snap[good]]
            r=tracks[f"r_{i}"][good].astype(float)
            if s[0]>1e-7 or s[-1]<end:
                raise ValueError("Incomplete history")
            k=np.searchsorted(s,end)
            start_radius=np.linalg.norm(r[:k],axis=1)
            hit=np.flatnonzero(start_radius<=b)
            # Primary historical label requires an actual non-phantom snapshot.
            # Interpolation is used only for the signed reconstruction and a
            # separately reported continuous piecewise-linear sensitivity check.
            final=r[k-1]+(end-s[k-1])/(s[k]-s[k-1])*(r[k]-r[k-1])
            r=np.vstack([r[:k],final])
            s=np.r_[s[:k],end]
            deltas=np.diff(r,axis=0)
            fraction=np.clip(-np.einsum("ij,ij->i",r[:-1],deltas)/np.maximum(1e-16,(deltas*deltas).sum(axis=1)),0,1)
            line_min=min(np.linalg.norm(r[:-1]+fraction[:,None]*deltas,axis=1))
            signed=effective(s,r,row,sky,b)
            half=np.unique(np.r_[np.arange(0,len(s),2),len(s)-1])
            reduced=effective(s[half],r[half],row,sky,b)
            req=max(0.,row["B"]-float(curve(row["X"])))
            matched=bool(abs(row["X"]-1045)<=250 and abs(row["R"]-1323)<=250)
            observer_r=np.linalg.norm(np.array(row["r"])+data["pair_separation_kpc"]*np.array(row["axis"]))
            result.append(dict(assignment=i,host=row["host"],root=row["root"],geometry_match=matched,
                observer_distance_kpc=observer_r,sdist_kpc=row["X"],distance_kpc=row["R"],B_kms=row["B"],
                required_kms=req,crossed_at_stored_snapshot=bool(len(hit)),min_stored_kpc=float(min(start_radius)),
                min_linear_kpc=float(line_min),max_snapshot_gap_myr=1000*max(np.diff(s))*KPC_OVER_KMS_GYR,
                first_inside_lookback_gyr=float(s[hit[0]]*KPC_OVER_KMS_GYR) if len(hit) else None,
                **signed,half_sampling_late_peak_change_kms=(reduced["max_after_first_250Myr_kms"] or 0.)-(signed["max_after_first_250Myr_kms"] or 0.),
                half_sampling_endpoint_change_kms=reduced["at_plane_or_end_kms"]-signed["at_plane_or_end_kms"]))
        hits=[r for r in result if r["crossed_at_stored_snapshot"]]
        analog=[r for r in result if r["geometry_match"]]
        pos=[r for r in hits if r["required_kms"]>0]
        summary=dict(years=years,assignments=len(rows),distinct_halos=len({r["root"] for r in rows}),
            geometry_matched=len(analog),geometry_matched_B_ge_134_4=sum(r["B_kms"]>=134.4 for r in analog),
            geometry_matched_B_ge_181_65=sum(r["B_kms"]>=181.65 for r in analog),
            geometry_matched_max_B_kms=max(r["B_kms"] for r in analog),
            total_encounters=len(hits),geometry_matched_encounters=sum(r["crossed_at_stored_snapshot"] for r in analog),
            positive_floor_count=sum(r["required_kms"]>0 for r in result),
            positive_floor_encounters=len(pos),holdout_predicted_examples=sum(
                r["required_kms"]>10 and r["at_plane_or_end_kms"]<=r["required_kms"]-5
                and (r["max_after_first_250Myr_kms"] or 0.)>=r["required_kms"] for r in pos),
            signed_comparison_violations=sum(r["max_kms"]+.1<r["required_kms"] for r in hits),
            changed_labels_interpolating=sum((r["min_linear_kpc"]<=b)!=r["crossed_at_stored_snapshot"] for r in result),
            max_omitted_alternate_snap_endpoint_change_kms=max(abs(r["half_sampling_endpoint_change_kms"]) for r in result))
        outputs.append(dict(summary=summary,tracks=result))
        print(summary,flush=True)
        print("positive-floor hits",[(r["root"],round(r["required_kms"],1),round(r["at_plane_or_end_kms"],1),
                                     round(r["observer_distance_kpc"],1)) for r in pos],flush=True)
    out=dict(pair=data["pair"],cosmology=dict(h0=data["hubble"],omega_m=data["omega_m"]),clock_max_difference_gyr=clock_err,
             results=outputs)
    (destination/"fire_checks.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair",choices=["RomeoJuliet","RomulusRemus","ThelmaLouise"],default="RomeoJuliet")
    pair=parser.parse_args().pair
    run(OUT if pair=="RomeoJuliet" else OUT/pair)
