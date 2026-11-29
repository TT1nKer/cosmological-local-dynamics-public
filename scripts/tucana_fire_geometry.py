"""Place archived main branches in the absolute frame of FIRE-2 snapshot catalogs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.spatial import cKDTree
from fetch_fire_passage_tracks import CORE,PAIRS,fetch_small
from passage_forcing import OUT as FIRE

OUT=FIRE.parent/"tucana_followup"
def release(pair):
    if pair not in PAIRS:raise ValueError(pair)
    return f"{CORE}/m12_elvis_{pair}_res{PAIRS[pair]}"


def directory(base,pair):
    return base if pair=="RomeoJuliet" else base/pair


def wrap(x,box):
    return x-box*np.rint(x/box)


def build(cache,pair="RomeoJuliet"):
    catalog=release(pair)+"/halo/rockstar_dm/catalog_hdf5"
    source=directory(FIRE,pair)
    dest=directory(OUT,pair);dest.mkdir(exist_ok=True)
    selection=json.loads((source/"fire_selection.json").read_text())
    prior=json.loads((source/"fire_checks.json").read_text())["results"][-1]["tracks"]
    rows=selection["assignments"]
    with np.load(source/"fire_tracks.npz") as src:
        tracks={k:src[k] for k in src}
    clock=tracks["clock"]
    snaps=[int(np.argmin(abs(clock[:,4]-s))) for s in np.arange(0,11.01,.5)]
    cache.mkdir(parents=True,exist_ok=True)
    files=[f"halo_{snap:03}.hdf5" for snap in snaps]+["star_600.hdf5"]
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda f:fetch_small(f"{catalog}/{f}",cache/f),files))
    hashes={}
    for f in files:
        with (cache/f).open("rb") as stream:hashes[f]=hashlib.file_digest(stream,"sha256").hexdigest()
    with h5py.File(cache/"star_600.hdf5") as star,h5py.File(cache/"halo_600.hdf5") as halo:
        if not np.array_equal(star["id"][:],halo["id"][:]):raise ValueError("Incompatible catalog row IDs")
        mstar=star["star.mass"][:]
    selected=[]
    for i,rec in enumerate(prior):
        m=float(mstar[rows[i]["idx"]])
        matched=abs(rec["observer_distance_kpc"]-855)<=250 and abs(rec["distance_kpc"]-1323)<=250 and 1e5<=m<=1e7
        control=rec["crossed_at_stored_snapshot"] and rec["required_kms"]>0
        if matched or control:
            selected.append(dict(i=i,root=rows[i]["root"],host=rows[i]["host"],mstar_msun=m,B_kms=rows[i]["B"],
                                 analogue=bool(matched),encounter_control=bool(control),axis=rows[i]["axis"]))
    series=[]
    for snap in snaps:
        a=float(clock[snap,1])
        name=f"halo_{snap:03}.hdf5"
        with h5py.File(cache/name) as f:
            pos=f["position"][:].astype(float)*a
            vel=f["velocity"][:].astype(float)
            box=float(f["info:box.length"][()])*a
            mass=f["mass"][:].astype(float)
            radius=f["radius"][:].astype(float)
            clean=(f["am.phantom"][:]==0)&(mass>0)&(f["mass.lowres"][:]<.01*mass)
            halo_ids=f["id"][:]
        tree=cKDTree(pos%box,boxsize=box)
        massive=np.where(clean & (mass>=1e10))[0]
        candidates=massive[np.argsort(mass[massive])[-40:]]
        def live(i):
            ids=np.flatnonzero((tracks[f"snap_{i}"]==snap)&~tracks[f"phantom_{i}"])
            return tracks[f"r_{i}"][ids[0]].astype(float) if len(ids) else None
        anchors=[];errors=[]
        for host in (0,1):
            cloud=np.array([r for i,row in enumerate(rows) if row["host"]==host and (r:=live(i)) is not None])
            if len(cloud)<10:raise ValueError("Insufficient anchor matches")
            scatter=[np.median(tree.query((pos[j]+cloud)%box)[0]) for j in candidates]
            best=int(candidates[np.argmin(scatter)])
            if min(scatter)>.12 or (snap==600 and best!=selection["host_rows"][host]):
                raise ValueError((snap,host,min(scatter),best))
            anchors.append(best);errors.append(float(min(scatter)))
        if len(set(anchors))!=2:raise ValueError("Distinct host centers required")
        objects=[]
        for row in selected:
            r=live(row["i"])
            if r is None:continue
            j=anchors[row["host"]]
            discrepancy,dwarf=tree.query((pos[j]+r)%box)
            if discrepancy>.15:raise ValueError((snap,row["i"],discrepancy))
            hubble=selection["hubble"]*np.sqrt(selection["omega_m"]/a**3+selection["omega_lambda"])
            speed=(vel[dwarf]-vel[j]+hubble*r)@row["axis"]
            if snap==600 and abs(speed-row["B_kms"])>.01:raise ArithmeticError("Velocity frame at present")
            objects.append(dict(i=row["i"],r=r.tolist(),rad=float(radius[dwarf]),halo_id=int(halo_ids[dwarf]),B_at_snap_kms=float(speed)))
        # Only halos whose virial spheres intersect either 8-Mpc force aperture
        # can affect any membership mask. Keep them all, including substructure.
        near=np.minimum(*(np.linalg.norm(wrap(pos-pos[j],box),axis=1) for j in anchors))
        use=massive[near[massive] < 11e3+radius[massive]]
        data=[dict(id=int(halo_ids[j]),p=pos[j].tolist(),r=float(radius[j]),m=float(mass[j])) for j in use]
        series.append(dict(snap=snap,a=a,lookback_gyr=float(clock[snap,4]),box_kpc=box,
                           anchors=[int(halo_ids[j]) for j in anchors],median_registration_errors_kpc=errors,objects=objects,halos=data))
    (dest/"fire_geometry.json").write_text(json.dumps(dict(pair=pair,catalog_url=catalog,input_sha256=hashes,
        hubble=selection["hubble"],omega_m=selection["omega_m"],tracks=selected,snapshots=series),separators=(",",":"),allow_nan=False)+"\n")
    print(len(selected),"tracks",len(snaps),"epochs",max(max(s["median_registration_errors_kpc"]) for s in series),"kpc",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--pair",choices=PAIRS,default="RomeoJuliet")
    args=parser.parse_args()
    build(args.cache,args.pair)
