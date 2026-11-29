"""Probability sample of FIRE particle masses and coordinates across all snapshot files."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from fire_tree_reader import Metadata,download_range
from tucana_fire_geometry import OUT,PAIRS,directory,release

STRATA=4
REPS=2
ROWS=512
TYPES=range(5)


def inventory(pair,snaps):
    rows=[]
    for s in snaps:
        url=f"{release(pair)}/output/snapdir_{s:03}/snapshot_{s:03}.0.hdf5"
        header=Metadata(url)
        with h5py.File(header,"r") as f:
            h=f["Header"].attrs
            count=np.asarray(h["NumPart_Total"],dtype=np.uint64)
            if "NumPart_Total_HighWord" in h:
                count=count+(np.asarray(h["NumPart_Total_HighWord"],dtype=np.uint64)<<32)
            if np.any(count[5:]):raise ValueError("Additional populated species requires force integration")
            rows.append(dict(snap=s,nfiles=int(h["NumFilesPerSnapshot"]),particle_counts=count.tolist(),
                             a=float(h["Time"]),h=float(h["HubbleParam"]),box_raw=float(h["BoxSize"])))
        header.page.cache_clear()
    return rows


def read_blocks(file,url,ptype,indices,verify):
    coords=file[f"PartType{ptype}/Coordinates"]
    masses=file[f"PartType{ptype}/Masses"]
    width=coords.chunks[0] if coords.chunks else 1024
    if masses.chunks!=(width,) or coords.chunks!=(width,1):
        # GIZMO chooses different chunk widths for some species and files.
        # Ordinary HDF5 hyperslabs handle those layouts and all filters.
        result=[]
        for block,rows in indices:
            start=block*width
            stop=min(start+width,len(coords))
            result.append(np.column_stack([coords[start:stop][rows],masses[start:stop][rows]]))
        return result
    pieces=[]
    # Let HDF5 apply its own filter pipeline and validate Fletcher checksums.
    with h5py.File("memory.h5","w",driver="core",backing_store=False) as memory:
        out=[]
        for i,ds in enumerate((coords,masses)):
            filters=ds.id.get_create_plist()
            if [filters.get_filter(l)[0] for l in range(filters.get_nfilters())]!=[2,1,3]:
                raise ValueError("Unknown compression/filter order")
            out.append(memory.create_dataset(str(i),(width,),dtype=ds.dtype,chunks=(width,),shuffle=True,
                                             compression="gzip",compression_opts=ds.compression_opts,fletcher32=True))
        for block,rows in indices:
            offset=block*width
            chunks=[coords.id.get_chunk_info_by_coord((offset,c)) for c in range(3)]
            first=min(c.byte_offset for c in chunks)
            last=max(c.byte_offset+c.size for c in chunks)
            # Some chunks are not adjacent. Avoid reading unrelated particle fields.
            adjacent=last-first<sum(c.size for c in chunks)+65536
            raw=download_range(url,first,last-1)[0] if adjacent else None
            data=[]
            for c in chunks:
                payload=raw[c.byte_offset-first:c.byte_offset-first+c.size] if adjacent else download_range(url,c.byte_offset,c.byte_offset+c.size-1)[0]
                out[0].id.write_direct_chunk((0,),payload,filter_mask=c.filter_mask)
                data.append(out[0][:][rows])
            c=masses.id.get_chunk_info_by_coord((offset,))
            payload=download_range(url,c.byte_offset,c.byte_offset+c.size-1)[0]
            out[1].id.write_direct_chunk((0,),payload,filter_mask=c.filter_mask)
            data.append(out[1][:][rows])
            points=np.column_stack(data)
            if verify:
                direct=coords[offset+int(rows[0])]
                if not np.array_equal(points[0,:3],direct) or masses[offset+int(rows[0])]!=points[0,3]:
                    raise ValueError("Independent HDF5 slice mismatch")
                verify=False
            pieces.append(points)
    return pieces


def fetch(task):
    cache,pair,snap,file_index,nfiles=task
    dest=cache/f"particle_{snap:03}_{file_index}.npz"
    if dest.exists():return dest.name
    url=f"{release(pair)}/output/snapdir_{snap:03}/snapshot_{snap:03}.{file_index}.hdf5"
    handle=Metadata(url)
    output={}
    with h5py.File(handle,"r") as file:
        head=file["Header"].attrs
        if head["NumFilesPerSnapshot"]!=nfiles:raise ValueError("Unexpected file count")
        if np.any(head["NumPart_ThisFile"][5:]):raise ValueError("Unaccounted particle species")
        output["a"]=head["Time"];output["h"]=head["HubbleParam"];output["box"]=head["BoxSize"]
        for ptype in TYPES:
            total=int(head["NumPart_ThisFile"][ptype])
            if not total:continue
            chunks=file[f"PartType{ptype}/Coordinates"].chunks
            width=chunks[0] if chunks else 1024
            nblocks=(total+width-1)//width
            groups=np.array_split(np.arange(nblocks),min(STRATA,max(1,nblocks//REPS)))
            rng=np.random.default_rng([20261129,snap,file_index,ptype])
            entries=[];weights=[];ids=[]
            for j,group in enumerate(groups):
                selected=rng.choice(group,min(REPS,len(group)),replace=False)
                for k,b in enumerate(selected):
                    count=min(total-b*width,width)
                    samples=np.sort(rng.choice(count,min(ROWS,count),replace=False))
                    entries.append((int(b),samples))
                    # Per-replicate Horvitz-Thompson expansion, averaged downstream.
                    weights.append(len(group)*count/len(samples))
                    ids.append([j,k,int(b),count,len(group)])
            arrays=read_blocks(file,url,ptype,entries,verify=(file_index==0 and snap==600))
            for ix,(points,w) in enumerate(zip(arrays,weights,strict=True)):
                output[f"p{ptype}_{ix}"]=points
            output[f"w{ptype}"]=np.array(weights)
            output[f"id{ptype}"]=np.array(ids)
            output[f"n{ptype}"]=total
    handle.page.cache_clear()
    temp=dest.with_suffix(".part")
    with temp.open("wb") as stream:np.savez_compressed(stream,**output)
    temp.replace(dest)
    return dest.name


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--pair",choices=PAIRS,default="RomeoJuliet")
    parser.add_argument("--stride",type=int,choices=(1,2),default=2,help="Stride in the grid of half-Gyr catalog snapshots")
    parser.add_argument("--headers-only",action="store_true",help="Verify global species counts and units directly from the released snapshot headers")
    args=parser.parse_args()
    args.cache.mkdir(exist_ok=True,parents=True)
    series=json.loads((directory(OUT,args.pair)/"fire_geometry.json").read_text())["snapshots"]
    snaps=[s["snap"] for s in series[::args.stride]]
    if args.headers_only:
        rows=inventory(args.pair,snaps)
        (directory(OUT,args.pair)/"snapshot_headers.json").write_text(json.dumps(rows,indent=2)+"\n")
        return
    first=snaps[0]
    url=f"{release(args.pair)}/output/snapdir_{first:03}/snapshot_{first:03}.0.hdf5"
    with h5py.File(Metadata(url),"r") as file:nfiles=int(file["Header"].attrs["NumFilesPerSnapshot"])
    tasks=[(args.cache,args.pair,s,i,nfiles) for s in snaps for i in range(nfiles)]
    with ProcessPoolExecutor(args.workers) as pool:
        for name in pool.map(fetch,tasks):print(name,flush=True)
    hashes={}
    for _,_,s,i,_ in tasks:
        name=f"particle_{s:03}_{i}.npz"
        with (args.cache/name).open("rb") as stream:hashes[name]=hashlib.file_digest(stream,"sha256").hexdigest()
    design=dict(pair=args.pair,nfiles=nfiles,snapshots=snaps,strata=STRATA,replicate_blocks=REPS,rows_per_block=ROWS,sample_sha256=hashes)
    dest=directory(OUT,args.pair)
    manifest=dest/("sampling.json" if args.stride==2 else "sampling_half_gyr.json")
    for previous in {manifest,dest/"sampling.json"}:
        if not previous.exists():continue
        prior=json.loads(previous.read_text())
        for name,digest in hashes.items():
            known=prior["sample_sha256"].get(name)
            if known is not None and digest!=known:raise ValueError(f"Different extraction for {args.pair}/{name}")
    manifest.write_text(json.dumps(design,indent=2)+"\n")


if __name__=="__main__":
    main()
