"""Locate the exterior signal by particle species and distance in the discrepant held-out orbit."""
import argparse
import json
from pathlib import Path
import numpy as np
from check_tucana_particles import OUT,G,UNIT,wrap,norm,shell_weights


def run(cache):
    dest=OUT/"ThelmaLouise"
    geo=json.loads((dest/"fire_geometry.json").read_text())
    prior=json.loads((dest/"particle_forces_half_gyr.json").read_text())
    track=next(t for t in geo["tracks"] if t["analogue"])
    n=np.array(track["axis"])
    epochs=[]
    for ep,base in zip(geo["snapshots"],prior["epochs"],strict=True):
        obj=next(o for o in ep["objects"] if o["i"]==track["i"])
        r=np.array(obj["r"]);halo={h["id"]:h for h in ep["halos"]}
        primary=halo[ep["anchors"][track["host"]]]
        box=ep["box_kpc"]
        total=np.zeros((5,4));cov=np.zeros((5,4,4))
        for file in range(base["snapshot_files"]):
            with np.load(cache/f"particle_{ep['snap']:03}_{file}.npz") as f:
                for sp in range(5):
                    if f"id{sp}" not in f:continue
                    blocks=[]
                    for j,ids in enumerate(f[f"id{sp}"]):
                        raw=f[f"p{sp}_{j}"]
                        p=raw[:,:3]*(f["a"]/f["h"]);m=raw[:,3]*1e10/f["h"]*f[f"w{sp}"][j]
                        dh=wrap(p-primary["p"],box)
                        dd=wrap(dh-r,box);rh,rd=norm(dh),norm(dd)
                        use=(rd>obj["rad"])&(norm(wrap(dh-r/2,box))<=5000.)
                        for h in halo.values():use&=norm(wrap(p-h["p"],box))>h["r"]
                        a=G/UNIT*m*((dd@n)/(rd**2+30.**2)**1.5-(dh@n)/(rh**2+30.**2)**1.5)
                        bin_id=np.searchsorted([300.,1000.,3000.],np.minimum(rd,rh),side="right")
                        blocks.append(np.bincount(bin_id[use],a[use],minlength=4))
                    ids=f[f"id{sp}"][:,0];blocks=np.array(blocks)
                    for group in np.unique(ids):
                        values=blocks[ids==group];total[sp]+=values.mean(axis=0)
                        if len(values)>1:cov[sp]+=np.cov(values.T)/len(values)
        expected=next(o["mean"][0][2] for o in base["objects"] if o["i"]==obj["i"])
        if abs(total.sum()-expected)>1e-6:raise ArithmeticError("Independent mask does not reproduce original")
        epochs.append(dict(t=ep["lookback_gyr"],r=np.linalg.norm(r),total=total.tolist(),cov=cov.tolist()))
    w=shell_weights(np.array([e["t"] for e in epochs]),np.array([e["r"] for e in epochs]))
    vals=np.einsum("t,tsb->sb",w,np.array([e["total"] for e in epochs]))
    cov=np.einsum("t,tsij->sij",w*w,np.array([e["cov"] for e in epochs]))
    return dict(track=track["i"],species=["gas","high_resolution_dark_matter","coarse_dark_matter_type2",
                "coarse_dark_matter_type3","stars"],distance_to_nearest_of_two_centres_kpc=["<300","300-1000","1000-3000",">=3000"],
                species_by_shell_kms=vals.tolist(),by_species_kms=vals.sum(axis=1).tolist(),
                by_species_se_kms=np.sqrt(np.maximum(0,cov.sum(axis=(1,2)))).tolist(),by_shell_kms=vals.sum(axis=0).tolist(),
                by_shell_se_kms=np.sqrt(np.maximum(0,np.diag(cov.sum(axis=0)))).tolist(),
                coarse_particle_total_kms=float(vals[2:4].sum()),coarse_particle_se_kms=float(np.sqrt(max(0,cov[2:4].sum()))),
                sum_kms=float(vals.sum()),sum_se_kms=float(np.sqrt(max(0,cov.sum()))))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("cache",type=Path)
    out=run(parser.parse_args().cache)
    (OUT/"thelma_resolution.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out["by_species_kms"],out["by_shell_kms"],flush=True)
