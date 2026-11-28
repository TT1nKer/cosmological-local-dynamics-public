"""Extract the registered Local Group analog main branches from the FIRE-2 public DR2.

Requires h5py and requests only for acquisition. All subsequent analyses can
read the archived main-branch extract using NumPy alone.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from fire_tree_reader import Tree, session

from passage_forcing import OUT

CORE="https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core"
PAIRS={"RomeoJuliet":"3500","ThelmaLouise":"4000","RomulusRemus":"4000"}


def fetch_small(url,path):
    if not path.exists():
        response=session().get(url,timeout=90)
        response.raise_for_status()
        path.write_bytes(response.content)


def select(snapshot):
    mass=snapshot["mass"][:]
    clean=(mass>0)&(snapshot["mass.lowres"][:]<.01*mass)&(snapshot["am.phantom"][:]==0)
    largest=np.flatnonzero(clean)[np.argsort(mass[clean])[-2:][::-1]]
    pos=snapshot["position"][:].astype(float)
    vel=snapshot["velocity"][:].astype(float)
    roots=snapshot["tree.index"][:]
    box=snapshot["info:box.length"][()]
    hubble=.1*snapshot["cosmology:hubble"][()]
    peak=snapshot["mass.peak"][:]
    def delta(r,s):
        d=r-s
        return d-box*np.rint(d/box)
    clean&=(peak>=1e9)&(peak<=3e10)&(roots>=0)
    result=[]
    for host,(primary,observer) in enumerate((largest,largest[::-1])):
        sep=delta(pos[primary],pos[observer])
        axis=sep/np.linalg.norm(sep)
        dr=delta(pos,pos[primary])
        dist=np.linalg.norm(dr,axis=1)
        x=-dr @ axis
        speed=vel-vel[primary]+hubble*dr
        eligible=clean&(dist>=300)&(dist<=1500)&(x>300)&(np.linalg.norm(delta(pos,pos[observer]),axis=1)<1600)
        for idx in np.flatnonzero(eligible):
            result.append(dict(idx=int(idx),host=host,root=int(roots[idx]),r=dr[idx].tolist(),
                               v=speed[idx].tolist(),axis=axis.tolist(),B=float(speed[idx]@axis),
                               X=float(x[idx]),R=float(dist[idx]),peak_mass=float(peak[idx])))
    metadata=dict(host_rows=largest.tolist(),host_mass_dm=mass[largest].tolist(),
        pair_separation_kpc=float(np.linalg.norm(delta(*pos[largest]))),
        hubble=hubble,omega_m=snapshot["cosmology:omega_matter"][()],
        omega_lambda=snapshot["cosmology:omega_lambda"][()])
    return result,np.sort(roots[roots>=0]),metadata


def branch(tree,root,stop,hosts):
    # Each z=0 root is the first row of its own tree. Read that tree's links,
    # then follow its main progenitors. All selected indices are checked.
    links=tree.array("link",root,stop)
    rows=[0]
    while links[rows[-1]]>=0:
        i=int(links[rows[-1]])-root
        if i<=rows[-1] or i>=len(links):
            raise ValueError("Main-branch pointer outside expected tree block")
        rows.append(i)
    size=rows[-1]+1
    rows=np.array(rows)
    data={}
    for name in ("snap","phantom",*("dis"+str(h) for h in hosts)):
        data[name]=tree.array(name,root,root+size)[rows]
    for h in hosts:
        data["vel"+str(h)]=tree.array("vel"+str(h),root,root+1)[0]
    if data["snap"][0]!=600 or np.any(np.diff(data["snap"])>=0):
        raise ValueError("Invalid main-branch time order")
    return root,data


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--snapshot",type=Path)
    parser.add_argument("--pair",choices=PAIRS,default="RomeoJuliet")
    args=parser.parse_args()
    base=f"{CORE}/m12_elvis_{args.pair}_res{PAIRS[args.pair]}"
    source=base+"/halo/rockstar_dm/catalog_hdf5"
    destination=OUT if args.pair=="RomeoJuliet" else OUT/args.pair
    destination.mkdir(exist_ok=True)
    args.cache.mkdir(parents=True,exist_ok=True)
    catalog=args.snapshot or args.cache/"halo_600.hdf5"
    clock=args.cache/"snapshot_times.txt"
    fetch_small(source+"/halo_600.hdf5",catalog)
    fetch_small(base+"/snapshot_times.txt",clock)
    with h5py.File(catalog,"r") as snap:
        selected,roots,meta=select(snap)
    tree=Tree(source+"/tree.hdf5")
    unique={}
    for row in selected:
        unique.setdefault(row["root"],[]).append(row["host"])
    def work(key):
        matches=args.cache/f"branch_{key}.npz"
        hosts=sorted(unique[key])
        if matches.exists():
            with np.load(matches) as f:
                if all("dis"+str(h) in f for h in hosts):
                    return key,dict(f)
        end=int(roots[np.searchsorted(roots,key)+1])
        key,data=branch(tree,key,end,hosts)
        np.savez_compressed(matches,**data)
        return key,data
    tracks={}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for key,rec in pool.map(work,sorted(unique)):
            tracks[key]=rec
    times=np.loadtxt(clock)
    print("Clock row",times[-1],flush=True)
    extracted={"clock":times}
    velocity_diffs=[]
    for j,row in enumerate(selected):
        maintrack=tracks[row["root"]]
        h=str(row["host"])
        r=maintrack["dis"+h]
        dv=np.linalg.norm(maintrack["vel"+h]-row["v"])
        velocity_diffs.append(dv)
        if np.linalg.norm(r[0]-row["r"])>.1 or dv>2.:
            raise ValueError(f"Tree host or velocity convention mismatch {row['idx']}: {r[0]} {row['r']} {dv}")
        extracted[f"snap_{j}"]=maintrack["snap"].astype(np.int16)
        extracted[f"phantom_{j}"]=maintrack["phantom"].astype(bool)
        extracted[f"r_{j}"]=r
    np.savez_compressed(destination/"fire_tracks.npz",**extracted)
    meta.update(pair=args.pair,source=source,tree_size_bytes=tree.size,
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        clock_sha256=hashlib.sha256(clock.read_bytes()).hexdigest(),
        tree_vs_catalog_max_z0_velocity_difference_kms=max(velocity_diffs),
        registered_commit="9ae8c79" if args.pair=="RomeoJuliet" else "3c979f1",assignments=selected)
    (destination/"fire_selection.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n")
    print(len(selected),"assignments,",len(unique),"distinct roots",flush=True)


if __name__=="__main__":
    main()
