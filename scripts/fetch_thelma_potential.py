"""Match GIZMO potentials to the original FIRE rows and retain nearby full-block rows."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from check_tucana_particles import norm, wrap
from fetch_tucana_particles import REPS, ROWS, STRATA
from fire_tree_reader import Metadata, download_range
from tucana_fire_geometry import OUT, release

PAIR = "ThelmaLouise"
BASE = release(PAIR)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_blocks(handle, url, dataset, rows, column=None):
    """Decode complete HDF5 chunks with the file's shuffle, gzip and Fletcher filters."""
    ds = handle[dataset]
    width = ds.chunks[0]
    if ds.ndim == 2 and ds.chunks[1] != 1:
        return ds[rows[0]:rows[-1]+1, column]
    chunks = []
    with h5py.File("decoder.h5", "w", driver="core", backing_store=False) as memory:
        dest = memory.create_dataset("data", (width,), chunks=(width,), dtype=ds.dtype,
                                     compression=ds.compression, compression_opts=ds.compression_opts,
                                     shuffle=ds.shuffle, fletcher32=ds.fletcher32)
        src_filters = ds.id.get_create_plist()
        dst_filters = dest.id.get_create_plist()
        assert ([src_filters.get_filter(i)[0] for i in range(src_filters.get_nfilters())] ==
                [dst_filters.get_filter(i)[0] for i in range(dst_filters.get_nfilters())])
        for block in range(rows[0]//width, rows[-1]//width+1):
            start = block * width
            key = (start,) if ds.ndim == 1 else (start, column)
            info = ds.id.get_chunk_info_by_coord(key)
            raw = download_range(url, info.byte_offset, info.byte_offset + info.size - 1)[0]
            dest.id.write_direct_chunk((0,), raw, filter_mask=info.filter_mask)
            lo, hi = max(rows[0]-start, 0), min(rows[-1]-start+1, width)
            chunks.append(dest[lo:hi])
    return np.concatenate(chunks)


def extract(args):
    cache, epoch, index, host_index, expected_hash = args
    snap = epoch["snap"]
    prev = cache/f"particle_{snap:03}_{index}.npz"
    out = cache/f"potential_{snap:03}_{index}.npz"
    if sha256(prev) != expected_hash:
        raise ValueError(f"Original sample changed: {prev}")
    if out.exists():
        return out.name
    url = f"{BASE}/output/snapdir_{snap:03}/snapshot_{snap:03}.{index}.hdf5"
    header = Metadata(url)
    host = next(v for v in epoch["halos"] if v["id"] == epoch["anchors"][host_index])
    dwarf = next(o for o in epoch["objects"] if o["i"] == 84)
    saved = {}
    fields = "PartType1/Coordinates", "PartType1/Potential"
    with np.load(prev) as old, h5py.File(header, "r") as f:
        pos = f[fields[0]]
        width = pos.chunks[0]
        total = len(pos)
        if total != int(old["n1"]) or len(f[fields[1]]) != total:
            raise ValueError("Inconsistent dark-particle counts")
        blocks = (total+width-1)//width
        strata = np.array_split(np.arange(blocks), min(STRATA, max(1, blocks//REPS)))
        rng = np.random.default_rng([20261129, snap, index, 1])
        n = 0
        for j, group in enumerate(strata):
            for k, block in enumerate(rng.choice(group, min(REPS,len(group)), replace=False)):
                start = int(block)*width
                size = min(width, total-start)
                draw = np.sort(rng.choice(size, min(ROWS,size), replace=False))
                assert old["id1"][n].tolist() == [j,k,block,size,len(group)]
                span = (start,start+size-1)
                xyz = np.column_stack([read_blocks(f,url,fields[0],span,axis) for axis in range(3)])
                phi = read_blocks(f,url,fields[1],span)
                if not np.array_equal(xyz[draw],old[f"p1_{n}"][:,:3]):
                    raise ValueError("Particle rows misaligned")
                if n == 0:
                    row = int(draw[len(draw)//2])
                    if phi[row] != f[fields[1]][start+row]:
                        raise ValueError("Independent potential scalar mismatch")
                saved[f"original_{n}"] = phi[draw]
                delta = wrap(xyz.astype(float)*(old["a"]/old["h"])-host["p"],epoch["box_kpc"])
                other = wrap(delta-dwarf["r"],epoch["box_kpc"])
                near = np.minimum(norm(delta),norm(other)) <= 450.
                saved[f"near_{n}"] = np.column_stack((xyz[near],phi[near]))
                saved[f"n_{n}"] = size
                n += 1
        saved["nblocks"] = n
        with out.with_suffix(".part").open("wb") as stream:
            np.savez_compressed(stream, **saved)
        out.with_suffix(".part").replace(out)
    header.page.cache_clear()
    return out.name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    parser.add_argument("--workers",type=int,default=6)
    args = parser.parse_args()
    geo = json.loads((OUT/PAIR/"fire_geometry.json").read_text())
    old = json.loads((OUT/PAIR/"sampling_half_gyr.json").read_text())
    track = next(t for t in geo["tracks"] if t["i"] == 84)
    names = []
    jobs = [(args.cache,e,i,track["host"],old["sample_sha256"][f"particle_{e['snap']:03}_{i}.npz"])
            for e in geo["snapshots"] for i in range(old["nfiles"])]
    stellar = args.cache/"host_stellar_centres.npz"
    url = f"{BASE}/track/host_coordinates.hdf5"
    with h5py.File(Metadata(url),"r") as cat:
        np.savez_compressed(stellar, position=cat["host.position"][:], velocity=cat["host.velocity"][:],
                            reference_snapshot=cat["snapshot.index"][()], indices=np.arange(len(cat["host.position"])))
    with ProcessPoolExecutor(args.workers) as pool:
        for name in pool.map(extract,jobs):
            names.append(name)
            if len(names)%8 == 0:
                print(len(names),"/",len(jobs),flush=True)
    rec = dict(source=BASE, stellar_url=url, block_field="PartType1/Potential",
               original_seed=20261129, nearby_radius_proper_kpc=450.,
               sha256={name:sha256(args.cache/name) for name in [stellar.name,*names]})
    (OUT/PAIR/"potential_sampling.json").write_text(json.dumps(rec,indent=2)+"\n")


if __name__ == "__main__":
    main()
