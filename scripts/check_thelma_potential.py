"""Recover local accelerations from the GIZMO potential, including spatial support checks."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_thelma_closure import band_weights,change
from check_tucana_particles import OUT,UNIT,norm,wrap


def sufficient_statistics(offset, potential, inclusion, files, radius, interior_dipole=False):
    """Normal equations grouped by file and sky octant for an equal-octant fit."""
    length = norm(offset)
    use = (length>=.35*radius)&(length<=1.65*radius)
    u = offset[use]/radius
    q = length[use]/radius
    x,y,z = u.T
    columns = [np.ones(len(q)),1/q,q,q*q,x,y,z,x*y,x*z,y*z,x*x-y*y,3*z*z-q*q]
    if interior_dipole:
        # The exterior field of an internal dipole has potential ~ x_i / r^3.
        columns.extend((u/q[:,None]**3).T)
    matrix = np.column_stack(columns)
    phi = potential[use]
    if len(phi):
        phi = phi-np.median(phi)
    combined = np.column_stack((matrix,phi))
    n = combined.shape[1]
    gram = np.zeros((8,8,n,n))
    weights = np.zeros((8,8))
    counts = np.zeros((8,8),dtype=int)
    octants = ((x>=0).astype(int)+2*(y>=0).astype(int)+4*(z>=0).astype(int))
    idx = 8*files[use]+octants
    inclusion = inclusion[use]
    for k in np.unique(idx):
        mask = idx==k
        here = combined[mask]
        weight = inclusion[mask]
        slot = divmod(int(k),8)
        gram[slot] = here.T@(weight[:,None]*here)
        counts[slot] = len(here)
        weights[slot] = np.sum(weight)
    return gram,counts,weights


def fit_shell(stats,radius,axis,exclude=None):
    gram,counts,weight = stats
    keep = np.arange(8)!=(-1 if exclude is None else exclude)
    occupation = counts[keep].sum(axis=0)
    result = dict(rows=int(occupation.sum()),octants=occupation.tolist(),
                  occupied_files=int(sum(counts[keep].sum(axis=1)>0)),
                  rows_per_file=counts.sum(axis=1).tolist(),supported=False,condition=None,projected=None)
    if min(occupation)==0 or result["rows"]<32:
        return result
    # The selection weight is normalized within octant. A stellar stream or
    # a dense satellite cannot set the normalization of a whole hemisphere.
    moments = (gram[keep].sum(axis=0)/weight[keep].sum(axis=0)[:,None,None]).mean(axis=0)
    scales = np.sqrt(np.diag(moments)[:-1])
    if np.any(scales<=0):
        return result
    gram_norm = moments[:-1,:-1]/scales[:,None]/scales[None,:]
    eigen = np.linalg.eigvalsh(gram_norm)
    if eigen[0]<=0:
        return result
    cond = np.sqrt(eigen[-1]/eigen[0])
    result["condition"] = float(cond)
    if cond>1000:
        return result
    params = np.linalg.solve(gram_norm,moments[:-1,-1]/scales)/scales
    grad = params[4:7]/radius
    result.update(supported=True,projected=float(-grad@axis/UNIT),
                  rms_km2s2=float(np.sqrt(max(0,moments[-1,-1]-params@moments[:-1,-1]))))
    return result


def synthetic():
    rng = np.random.default_rng(11419)
    vectors = rng.normal(size=(16000,3))
    vectors /= norm(vectors)[:,None]
    r = rng.uniform(35,165,len(vectors))
    x = vectors*r[:,None]
    axis = np.array([1.,-2.,3.])/np.sqrt(14.)
    g = np.array([11.,4.,-7.])
    potential = 5.2e5-4.30091e6/r+x@g+.013*(3*x[:,2]**2-r*r)
    file = rng.integers(8,size=len(r))
    expected = -g@axis/UNIT
    answer = {}
    for mode in (False,True):
        phi = potential + (4e6*x[:,0]/r**3 if mode else 0)
        stats = sufficient_statistics(x,phi,np.ones(len(x)),file,100.,mode)
        projected = fit_shell(stats,100.,axis)["projected"]
        if abs(projected-expected)>1e-7:
            raise ArithmeticError("Monopole, gradient and quadrupole recovery")
        answer[str(mode)] = abs(projected-expected)
    return answer


def load_epoch(cache,ep,host,manifest):
    samples = {mode:[] for mode in ("original","full_blocks")}
    total_full = 0
    for index in range(8):
        base = f"particle_{ep['snap']:03}_{index}.npz"
        name = base.replace("particle_","potential_")
        if manifest:
            with (cache/name).open("rb") as stream:
                if hashlib.file_digest(stream,"sha256").hexdigest()!=manifest["sha256"][name]:
                    raise ValueError("Potential extract checksum mismatch")
        with np.load(cache/name) as pot,np.load(cache/base) as old:
            dims = float(old["a"]/old["h"])
            for j,(stratum,rep,block,block_len,n_group) in enumerate(old["id1"]):
                archive = pot[f"near_{j}"]
                full = np.column_stack((old[f"p1_{j}"][:,:3],pot[f"original_{j}"]))
                total_full += int(pot[f"n_{j}"])
                for mode,raw,weight in (("original",full,float(old["w1"][j])),
                                        ("full_blocks",archive,float(n_group))):
                    delta = wrap(raw[:,:3].astype(float)*dims-host["p"],ep["box_kpc"])
                    # The published GizmoAnalysis reader divides raw potential by a.
                    phi = raw[:,3].astype(float)/ep["a"]
                    n = len(raw)
                    samples[mode].append((delta,phi,np.full(n,weight),np.full(n,index,dtype=np.int8)))
    return {k:tuple(np.concatenate(s) for s in zip(*blocks,strict=True)) for k,blocks in samples.items()},total_full


def evaluate_epoch(cache,ep,geo,manifest):
    track = next(v for v in geo["tracks"] if v["i"]==84)
    host = next(v for v in ep["halos"] if v["id"]==ep["anchors"][track["host"]])
    dwarf = next(v for v in ep["objects"] if v["i"]==84)
    axis = np.array(track["axis"])
    dr = np.array(dwarf["r"])
    background = (geo["hubble"]**2*(1.-geo["omega_m"]-.5*geo["omega_m"]/ep["a"]**3)
                  *(dr@axis)/UNIT)
    sample, nread = load_epoch(cache,ep,host,manifest)
    intervals = {}
    for mode,(delta,phi,weight,files) in sample.items():
        centered = [delta,wrap(delta-dr,ep["box_kpc"])]
        scale = [np.clip(.6*host["r"],45,140),np.clip(2*dwarf["rad"],60,180)]
        for factor in (.75,1.,1.5):
            for internal in ((False,True) if factor==1. else (False,)):
                key = f"{mode}_{factor:g}"+("_inner_dipole" if internal else "")
                fits = []
                for offsets,rad in zip(centered,scale,strict=True):
                    rr = float(rad*factor)
                    stats = sufficient_statistics(offsets,phi,weight,files,rr,internal)
                    fit = fit_shell(stats,rr,axis)
                    fit["radius_kpc"] = rr
                    fit["delete_file"] = [fit_shell(stats,rr,axis,i)["projected"] for i in range(8)]
                    fits.append(fit)
                h,d = fits
                difference = None
                if h["supported"] and d["supported"]:
                    difference = d["projected"]-h["projected"]+background
                jack = [None if a is None or b is None else b-a+background
                        for a,b in zip(h["delete_file"],d["delete_file"],strict=True)]
                intervals[key] = dict(primary=h,dwarf=d,physical_diff=difference,delete_file_kms_gyr=jack)
    return dict(snap=ep["snap"],t=ep["lookback_gyr"],original_rows=len(sample["original"][1]),
                full_rows_scanned=nread,nearby_rows=len(sample["full_blocks"][1]),background_kms_gyr=background,
                fits=intervals)


def score(epochs,kinematics,key):
    t = np.array([row["t"] for row in epochs])
    vel = [r["catalogue_speed"] for r in kinematics["epochs"]]
    base = np.array([r["force"] for r in kinematics["epochs"]])
    fits = [row["fits"][key] for row in epochs]
    arr = [r["physical_diff"] for r in fits]
    complete = np.array([v is not None for v in arr])
    adjacent = complete[:-1]&complete[1:]
    # Only intervals with both ends supported enter either side of the comparison.
    weights = np.zeros(len(t))
    for i in np.flatnonzero(adjacent):
        weights[i:i+2] += (t[i+1]-t[i])/2
    vals = np.array([v if v is not None else np.nan for v in arr])
    valid = weights>0
    measured = float(np.dot(weights[valid],vals[valid])) if np.any(valid) else None
    cat = float(np.sum(-np.diff(vel)[adjacent])) if np.any(valid) else None
    baseline = float(weights@base) if np.any(valid) else None
    bands = []
    for a,b in ((0.,4.),(4.,8.),(8.,t[-1])):
        ws = np.zeros(len(t))
        target = 0.
        for i in np.flatnonzero(adjacent):
            l,r = max(a,t[i]),min(b,t[i+1])
            if l<r:
                ws += band_weights(t,l,r)
                target += change(t,vel,l,r)
        ok = ws>0
        bands.append(dict(range_gyr=[a,b],covered_gyr=ws.sum(),direct_kms=float(ws[ok]@vals[ok]) if any(ok) else None,
                          catalogue_kms=target if any(ok) else None,particle_kms=float(ws@base) if any(ok) else None))
    deletes = []
    for i in range(8):
        forces = [f["delete_file_kms_gyr"][i] for f in fits]
        if valid.any() and all(forces[j] is not None for j in np.flatnonzero(valid)):
            deletes.append(float(weights[valid]@np.array([forces[j] for j in np.flatnonzero(valid)])))
        else:
            deletes.append(None)
    return dict(supported_epochs=int(complete.sum()),supported_intervals=int(adjacent.sum()),
                missing_snapshots=[r["snap"] for r,s in zip(epochs,complete,strict=True) if not s],
                primary_valid_snapshots=sum(f["primary"]["supported"] for f in fits),
                dwarf_valid_snapshots=sum(f["dwarf"]["supported"] for f in fits),
                duration_gyr=float(weights.sum()),full_coverage=bool(adjacent.all()),direct_potential_kms=measured,
                mass_sum_same_intervals_kms=baseline,catalogue_same_intervals_kms=cat,
                excess_same_intervals_kms=None if cat is None else measured-cat,
                half_original_mismatch_full_grid=(bool(abs(measured-cat)<=.5*abs(baseline-cat)) if adjacent.all() else None),
                per_band=bands,delete_file_integrals_kms=deletes)


def canonical_score(epochs,kinematics,key,target):
    # d(a*v_pec)/dt = a*g_pec, independent of the choice of spatial origin.
    t = np.array([r["t"] for r in epochs])
    a = np.array([r["scale_factor"] for r in kinematics["epochs"]])
    velocity = np.array([r["host_peculiar_kms" if target=="primary" else "dwarf_peculiar_kms"]
                         for r in kinematics["epochs"]])
    acceleration = [r["fits"][key][target]["projected"] for r in epochs]
    good = np.array([f is not None for f in acceleration])
    w = np.zeros(len(t))
    adjacent = good[:-1]&good[1:]
    for i in np.flatnonzero(adjacent):
        w[i:i+2] += .5*(t[i+1]-t[i])
    used = w>0
    impulse = float((a[used]*w[used])@np.array([acceleration[i] for i in np.flatnonzero(used)])) if any(used) else None
    measured = float(-np.diff(a*velocity)[adjacent].sum()) if any(used) else None
    return dict(epochs_with_support=int(good.sum()),covered_gyr=float(w.sum()),available_intervals=int(adjacent.sum()),
                full_grid=bool(adjacent.all()),weighted_potential_kms=impulse,observed_delta_a_v_kms=measured,
                difference_kms=None if impulse is None else impulse-measured)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    args = parser.parse_args()
    folder = OUT/"ThelmaLouise"
    manifest = json.loads((folder/"potential_sampling.json").read_text())
    geo = json.loads((folder/"fire_geometry.json").read_text())
    kin = json.loads((OUT/"thelma_closure_bands.json").read_text())
    epochs = []
    for ep in geo["snapshots"]:
        epochs.append(evaluate_epoch(args.cache,ep,geo,manifest))
        print(ep["snap"],epochs[-1]["nearby_rows"],flush=True)
    scores = {k:score(epochs,kin,k) for k in epochs[0]["fits"]}
    canonical = {k:{target:canonical_score(epochs,kin,k,target) for target in ("primary","dwarf")} for k in scores}
    results = dict(canonical_checks=canonical,protocol_commits=["9881e32","2a57ee7"],synthetic_max_error=synthetic(),
                   physical_potential="raw potential divided by scale factor per GizmoAnalysis 1.1 gizmo_io.py",
                   original_rows=sum(r["original_rows"] for r in epochs),full_rows_scanned=sum(r["full_rows_scanned"] for r in epochs),
                   nearby_full_rows=sum(r["nearby_rows"] for r in epochs),epochs=epochs,scores=scores)
    (OUT/"thelma_potential.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    for k,s in scores.items():
        print(k,s["supported_epochs"],s["duration_gyr"],s["direct_potential_kms"],s["catalogue_same_intervals_kms"])


if __name__ == "__main__":
    main()
