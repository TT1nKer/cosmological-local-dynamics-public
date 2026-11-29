"""Directional forces from disjoint particle masks along actual FIRE-2 trajectories."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from passage_forcing import G,KPC_OVER_KMS_GYR as UNIT,MEASUREMENTS

OUT=MEASUREMENTS.parent/"tucana_followup"
SETTINGS=((5000.,30.),(3000.,30.),(8000.,30.),(5000.,60.))
LABELS=("companion","other_resolved","outside_resolved")
# Per-particle summation, physical kpc, km/s, Gyr, solar masses. Positive
# points from the observer halo to the primary as seen at the present epoch.


def wrap(x,box):
    return x-box*np.rint(x/box)


def verify_coverage(cache,design,headers):
    by_snap={s["snap"]:s for s in headers}
    for snap in design["snapshots"]:
        head=by_snap[snap];nfiles=head["nfiles"];total=np.zeros(6,dtype=np.int64)
        if nfiles!=design["nfiles"]:raise ValueError("Incomplete snapshot file set")
        for i in range(nfiles):
            with np.load(cache/f"particle_{snap:03}_{i}.npz") as f:
                total[:5]+=[int(f[f"n{s}"]) if f"n{s}" in f else 0 for s in range(5)]
                if not np.isclose(f["a"],head["a"]) or not np.isclose(f["box"],head["box_raw"]):raise ValueError("Unexpected source metadata")
        if total.tolist()!=head["particle_counts"]:raise ValueError(f"Species count does not close at snapshot {snap}")


def norm(x):
    return np.sqrt(np.einsum("ij,ij->i",x,x))


def shell_weights(time,radius,threshold=1000):
    """Integrate linearly interpolated forces only where interpolated r >= threshold."""
    w=np.zeros(len(time))
    for i,dt in enumerate(np.diff(time)):
        left,right=radius[i:i+2]-threshold
        if min(left,right)>=0:a,b=0.,1.
        elif max(left,right)<=0:continue
        else:
            root=-left/(right-left)
            a,b=(0.,root) if left>=0 else (root,1.)
        slope=.5*(b*b-a*a)
        w[i]+=dt*(b-a-slope);w[i+1]+=dt*slope
    return w


def velocity_impulse(radius,speed,threshold=1000.):
    # Speed is forward physical velocity along n, tabulated at increasing lookback.
    value=0.
    for left,right,change in zip(radius[:-1]-threshold,radius[1:]-threshold,-np.diff(speed),strict=True):
        if min(left,right)>=0:part=1.
        elif max(left,right)<=0:part=0.
        else:part=max(left,right)/abs(right-left)
        value+=part*change
    return value


def snapshot(cache,epoch,track_info,h0,om):
    box=epoch["box_kpc"]
    halos={h["id"]:h for h in epoch["halos"]}
    anchors=[halos[k] for k in epoch["anchors"]]
    outside_centers=[v for k,v in halos.items() if k not in epoch["anchors"]]
    objects=epoch["objects"]
    shape=(len(objects),len(SETTINGS),len(LABELS))
    total=np.zeros(shape);cov=np.zeros((*shape,3))
    closed=np.zeros(shape[:2]);closed_var=np.zeros_like(closed)
    self_shell=np.zeros((len(objects),2));shell_var=np.zeros_like(self_shell)
    particle_m_est=0.;nrows=0;max_error=0.;potential_error=0.
    paths=sorted(cache.glob(f"particle_{epoch['snap']:03}_*.npz"))
    for file in range(len(paths)):
        path=cache/f"particle_{epoch['snap']:03}_{file}.npz"
        pts=[];mass=[];starts=[];ids=[];count=0
        with np.load(path) as f:
            scale=f["a"]/f["h"]
            if not np.isclose(float(f["box"])*scale,box,rtol=3e-6) or not np.isclose(.1*f["h"],h0):raise ArithmeticError("Simulation coordinate units")
            for species in range(5):
                if f"id{species}" not in f:continue
                for b,(stratum,rep,_,_,_) in enumerate(f[f"id{species}"]):
                    raw=f[f"p{species}_{b}"]
                    starts.append(count);ids.append((species,stratum,rep));count+=len(raw)
                    if sum(f[f"id{species}"][:,0]==stratum)==1 and len(raw)!=f[f"id{species}"][b,3]:
                        raise ValueError("Singleton stratum needs an extra within-block variance term")
                    pts.append(raw[:,:3]*scale)
                    mass.append(raw[:,3]*(1e10/f["h"])*f[f"w{species}"][b])
        pos=np.concatenate(pts);m=np.concatenate(mass)
        nrows+=len(pos);groups=np.array(ids)
        # Replicate expansion: inside each stratum two independent sampled
        # blocks contribute estimates of its total. Singleton strata carry one.
        def accumulate(block):
            by_stratum=[]
            for s,j in np.unique(groups[:,:2],axis=0):
                sel=(groups[:,0]==s)&(groups[:,1]==j)
                by_stratum.append(block[sel])
            value=sum(v.mean(axis=0) for v in by_stratum)
            return value,by_stratum
        particle_m_est+=float(accumulate(np.add.reduceat(m,starts))[0])
        in_other=np.zeros(len(pos),dtype=bool)
        for h in outside_centers:
            in_other|=norm(wrap(pos-h["p"],box))<=h["r"]
        dh=[wrap(pos-h["p"],box) for h in anchors]
        dist_host=[norm(d) for d in dh]
        for j,obj in enumerate(objects):
            track=track_info[obj["i"]];host=track["host"]
            n=np.array(track["axis"]);r=np.array(obj["r"])
            hd=dh[host];dd=wrap(hd-r,box)
            dh2=dist_host[host]**2;dd2=np.einsum("ij,ij->i",dd,dd)
            central=dh2<=anchors[host]["r"]**2
            dwarf=(~central)&(dd2<=obj["rad"]**2)
            external=~(central|dwarf)
            comp=dist_host[1-host]<=anchors[1-host]["r"]
            masks=np.column_stack([comp,~comp&in_other,~comp&~in_other])
            mid=norm(wrap(hd-.5*r,box))
            dp,hp=dd@n,hd@n
            for k,(rad,eps) in enumerate(SETTINGS):
                use=external&(mid<=rad)
                direct=(G/UNIT)*m*(dp/(dd2+eps**2)**1.5-hp/(dh2+eps**2)**1.5)
                parts=direct[:,None]*(use[:,None]&masks)
                err=abs(parts.sum()-(direct*use).sum())
                max_error=max(max_error,float(err))
                if file==0 and k==0 and j==0:
                    def potential_shift(d,shift):
                        shape=wrap(d-shift*n,box)
                        return -G*np.sum(m[use]/np.sqrt((shape[use]**2).sum(axis=1)+eps**2))
                    delta=.02
                    fd=(potential_shift(dd,-delta)-potential_shift(dd,delta)
                        -potential_shift(hd,-delta)+potential_shift(hd,delta))/(2*delta*UNIT)
                    potential_error=max(potential_error,float(abs(fd-(direct*use).sum())))
                # In each object's own sphere drop its *self* acceleration but
                # include its pull on the other centre. Compare to the observed
                # change in halo velocities separately from the source ranking.
                near=(G/UNIT)*m*(central*dp/(dd2+eps**2)**1.5-dwarf*hp/(dh2+eps**2)**1.5)
                full=direct*use+near*(mid<=rad)
                columns=[parts,full]
                if k==0:
                    for inner in (50.,100.):
                        own=(G/UNIT)*m*(dwarf*(dd2>inner**2)*dp/(dd2+eps**2)**1.5
                                        -central*(dh2>inner**2)*hp/(dh2+eps**2)**1.5)
                        columns.append(full+own*(mid<=rad))
                value,strata=accumulate(np.add.reduceat(np.column_stack(columns),starts,axis=0))
                total[j,k]+=value[:3];closed[j,k]+=value[3]
                if k==0:self_shell[j]+=value[4:]
                # Block-level design variance, retaining cross-source covariance.
                for v in strata:
                    if len(v)>1:
                        vc=np.cov(v.T,ddof=1)/len(v)
                        cov[j,k]+=vc[:3,:3];closed_var[j,k]+=vc[3,3]
                        if k==0:shell_var[j]+=np.diag(vc)[4:]
    moments=[]
    for i,obj in enumerate(objects):
        tr=track_info[obj["i"]];r=np.array(obj["r"])
        obs=anchors[1-tr["host"]];host=anchors[tr["host"]]
        sep=wrap(np.array(obs["p"])-host["p"],box);axis=np.array(tr["axis"])
        # Rvir DM mass monopole only. Restrict its interpretation to exterior points.
        def truncated(d):
            rr=np.linalg.norm(d)
            return d/max(rr,obs["r"])**3
        point=G*obs["m"]*((truncated(sep-r)-truncated(sep))@axis)/UNIT
        homogeneous=-.5*om*h0**2*(r@axis)/epoch["a"]**3/UNIT
        lam=h0**2*(1-om)*(r@axis)/UNIT
        moments.append(dict(i=obj["i"],r_kpc=float(np.linalg.norm(r)),monopole_companion=float(point),speed_kms=obj["B_at_snap_kms"],
                            homogeneous_kms_per_gyr=float(homogeneous),mean=total[i].tolist(),cov=cov[i].tolist(),
                            physical_total_kms_per_gyr=(closed[i]+lam).tolist(),physical_total_variance=closed_var[i].tolist(),
                            including_self_outer_shell_kms_per_gyr=(self_shell[i]+lam).tolist(),shell_total_variance=shell_var[i].tolist()))
    return dict(snap=epoch["snap"],lookback_gyr=epoch["lookback_gyr"],snapshot_files=len(paths),particle_rows=nrows,
                estimated_fullbox_msun=particle_m_est,partition_error=max_error,force_fd_error=potential_error,objects=moments)


def integrations(epochs,track_info):
    out=[];times=np.array([e["lookback_gyr"] for e in epochs])
    for i in track_info:
        rows=[next((v for v in e["objects"] if v["i"]==i),None) for e in epochs]
        if any(v is None for v in rows):raise ValueError("Missing epoch for integration")
        radius=np.array([r["r_kpc"] for r in rows]);mean=np.array([r["mean"] for r in rows]);cov=np.array([r["cov"] for r in rows])
        homogeneous=np.array([r["homogeneous_kms_per_gyr"] for r in rows])
        direct=np.array([r["monopole_companion"] for r in rows])
        physical=np.array([r["physical_total_kms_per_gyr"] for r in rows])
        var_full=np.array([r["physical_total_variance"] for r in rows])
        shells=np.array([r["including_self_outer_shell_kms_per_gyr"] for r in rows])
        shell_variance=np.array([r["shell_total_variance"] for r in rows])
        speed=np.array([r["speed_kms"] for r in rows])
        schedules=[np.arange(len(rows)),np.unique(np.r_[np.arange(0,len(rows),2),len(rows)-1])]
        models=[]
        for ix in schedules:
            w=shell_weights(times[ix],radius[ix])
            if len(ix)>2 and w.sum()==0 and max(radius[ix])>1000:raise ValueError("Lost exterior interval")
            net=np.einsum("i,ijk->jk",w,mean[ix])
            variance=np.einsum("i,ijkl->jkl",w**2,cov[ix])
            models.append(dict(exterior_gyr=w.sum(),signed_kms=net.tolist(),sum_signed_kms=net.sum(axis=1).tolist(),
                source_sampling_covariance=variance.tolist(),
                source_sampling_se_kms=np.sqrt(np.maximum(0,np.diagonal(variance,axis1=1,axis2=2))).tolist(),
                sum_sampling_se_kms=np.sqrt(np.maximum(0,variance.sum(axis=(1,2)))).tolist(),
                homogeneous_signed_kms=float(w@homogeneous[ix]),companion_monopole_kms=float(w@direct[ix]),
                total_physical_kms=(w@physical[ix]).tolist(),total_physical_se_kms=np.sqrt(w**2@var_full[ix]).tolist(),
                including_self_outer_shell_kms=(w@shells[ix]).tolist(),shell_total_se_kms=np.sqrt(w**2@shell_variance[ix]).tolist(),
                catalog_velocity_change_kms=float(velocity_impulse(radius[ix],speed[ix]))))
        out.append(dict(i=i,base=models[0],half_epochs=models[1]))
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--pair",choices=("RomeoJuliet","RomulusRemus","ThelmaLouise"),default="RomeoJuliet")
    parser.add_argument("--half-gyr",action="store_true",help="Retain the primary result and evaluate the denser follow-up grid")
    args=parser.parse_args();dest=OUT if args.pair=="RomeoJuliet" else OUT/args.pair
    geo=json.loads((dest/"fire_geometry.json").read_text())
    design=json.loads((dest/("sampling_half_gyr.json" if args.half_gyr else "sampling.json")).read_text())
    verify_coverage(args.cache,design,json.loads((dest/"snapshot_headers.json").read_text()))
    for name,expected in design["sample_sha256"].items():
        with (args.cache/name).open("rb") as stream:
            if hashlib.file_digest(stream,"sha256").hexdigest()!=expected:raise ValueError(f"Sample checksum mismatch for {name}")
    info={r["i"]:r for r in geo["tracks"]}
    epochs=[]
    existing={}
    if args.half_gyr:
        prior=json.loads((dest/"particle_forces.json").read_text())
        existing={row["snap"]:row for row in prior["epochs"]}
    for e in geo["snapshots"][::(1 if args.half_gyr else 2)]:
        row=existing.get(e["snap"])
        epochs.append(row if row is not None else snapshot(args.cache,e,info,geo["hubble"],geo["omega_m"]))
        print(e["snap"],epochs[-1]["particle_rows"],flush=True)
    answer=dict(source_labels=LABELS,settings_radius_softening_kpc=SETTINGS,epochs=epochs,integrals=integrations(epochs,info))
    if [e["snap"] for e in epochs]!=design["snapshots"] or any(e["snapshot_files"]!=design["nfiles"] for e in epochs):raise ValueError("Incomplete sampling")
    output=dest/("particle_forces_half_gyr.json" if args.half_gyr else "particle_forces.json")
    output.write_text(json.dumps(answer,separators=(",",":"),allow_nan=False)+"\n")


if __name__=="__main__":
    main()
