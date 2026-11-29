"""Extract the individual collisionless FIRE stars assigned to one tracked dwarf."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from zipfile import ZipFile, ZipInfo
from pathlib import Path

import h5py
import numpy as np

from check_tucana_particles import OUT,wrap
from fetch_thelma_potential import BASE,PAIR,sha256
from fire_tree_reader import Metadata


def extract(args):
    cache,e,axis = args
    i = e["snap"]
    target = next(o for o in e["objects"] if o["i"]==84)
    host = next(h for h in e["halos"] if h["id"]==e["anchors"][1])
    outfile = cache/f"cohort_{i:03}.npz"
    if outfile.exists():
        return outfile.name
    with h5py.File(cache/f"halo_{i:03}.hdf5") as halo:
        j = np.flatnonzero(halo["id"][:]==target["halo_id"]).item()
        vhost = halo["velocity"][np.flatnonzero(halo["id"][:]==host["id"]).item()].astype(float)
        vdwarf = halo["velocity"][j].astype(float)
    catalog = f"{BASE}/halo/rockstar_dm/catalog_hdf5/star_{i:03}.hdf5"
    name = cache/f"star_{i:03}.hdf5"
    handle = None if name.exists() else Metadata(catalog)
    with h5py.File(name if handle is None else handle,"r") as f:
        if int(f["id"][j])!=target["halo_id"]:
            raise ValueError("Stellar and halo catalogues do not align")
        count = int(f["star.number"][j])
        ids = np.sort(f["star.indices"][j].astype(np.int64)) if count>0 else np.array([],dtype=np.int64)
        cvs = f["star.velocity"][j].astype(float)
        if len(ids)!=max(count,0) or len(np.unique(ids))!=len(ids):
            raise ValueError("Unexpected catalogue membership")
    if handle is not None:
        handle.page.cache_clear()
    counts = []
    for file in range(8):
        with np.load(cache/f"particle_{i:03}_{file}.npz") as f:
            counts.append(int(f["n4"]) if "n4" in f else 0)
    starts = np.r_[0,np.cumsum(counts)]
    if len(ids) and (ids[0]<0 or ids[-1]>=starts[-1]):
        raise ValueError("Star indices outside the full snapshot")
    fields = ("ParticleIDs","ParticleChildIDsNumber","ParticleIDGenerationNumber","Coordinates","Velocities")
    rows = {k:[] for k in fields}
    for file,(left,right) in enumerate(zip(starts[:-1],starts[1:],strict=True)):
        sel = ids[(ids>=left)&(ids<right)]-left
        if not len(sel):
            continue
        handle = Metadata(f"{BASE}/output/snapdir_{i:03}/snapshot_{i:03}.{file}.hdf5")
        with h5py.File(handle,"r") as src:
            a = float(src["Header"].attrs["Time"])
            h = float(src["Header"].attrs["HubbleParam"])
            if int(src["Header"].attrs["NumPart_ThisFile"][4])!=right-left or abs(a-e["a"])>2e-6:
                raise ValueError("Unexpected particle part or snapshot")
            for field in fields:
                ds = src["PartType4/"+field]
                rows[field].append(ds[sel])
        handle.page.cache_clear()
    keys = np.column_stack([np.concatenate(rows[k]).astype(np.uint64) if rows[k] else np.empty(0,np.uint64) for k in fields[:3]])
    if len(np.unique(keys,axis=0))!=len(keys):
        raise ValueError("Nonunique composite particle IDs")
    coords = np.concatenate(rows["Coordinates"]).astype(float)*a/h if len(ids) else np.zeros((0,3))
    vel = np.concatenate(rows["Velocities"]).astype(float)*np.sqrt(a) if len(ids) else np.zeros((0,3))
    relative = wrap(coords-host["p"],e["box_kpc"])
    offsets = relative-target["r"]
    if len(ids) and np.median(np.linalg.norm(offsets,axis=1))>target["rad"]:
        raise ValueError("Indexed particles do not lie near the catalogued dwarf")
    saved = dict(ids=keys,index=ids,projected_position=relative@axis,peculiar_velocity=vel@axis,
                 radius_from_dwarf=np.linalg.norm(offsets,axis=1),snapshot=i, catalog_star_velocity=cvs@axis,
                 halo_velocity=vdwarf@axis,host_velocity=vhost@axis)
    tmp = outfile.with_suffix(".part")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream,**saved)
    tmp.replace(outfile)
    return outfile.name


def pack(cache,names):
    # Preserve each original extract byte-for-byte and use a fixed zip timestamp.
    with ZipFile(OUT/PAIR/"stellar_tracer_series.zip","w") as archive:
        for name in sorted(names):
            archive.writestr(ZipInfo(name), (cache/name).read_bytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    geo = json.loads((OUT/PAIR/"fire_geometry.json").read_text())
    axis = np.array(next(v["axis"] for v in geo["tracks"] if v["i"]==84))
    tasks = [(args.cache,e,axis) for e in geo["snapshots"]]
    with ProcessPoolExecutor(args.workers) as pool:
        names = []
        for name in pool.map(extract,tasks):
            print(name,flush=True)
            names.append(name)
    pack(args.cache,names)
    (OUT/PAIR/"stellar_tracer_inputs.json").write_text(json.dumps(dict(source=BASE,
        sha256={n:sha256(args.cache/n) for n in names}),indent=2)+"\n")


if __name__ == "__main__":
    main()
