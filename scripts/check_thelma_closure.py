"""Localize the force-balance discrepancy in time and independently match stellar centres."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_tucana_particles import OUT, wrap


def band_weights(times,left,right):
    """Weights on epoch values for the integral of their piecewise-linear interpolant."""
    weights = np.zeros(len(times))
    for i,(t0,t1) in enumerate(zip(times[:-1],times[1:],strict=True)):
        a,b = max(t0,left), min(t1,right)
        if a >= b:
            continue
        w1 = (b-a)*((a+b)/2.-t0)/(t1-t0)
        weights[i] += b-a-w1
        weights[i+1] += w1
    return weights


def change(times, speed, left, right):
    return float(np.interp(left,times,speed)-np.interp(right,times,speed))


def run(cache):
    import h5py
    folder = OUT/"ThelmaLouise"
    geo = json.loads((folder/"fire_geometry.json").read_text())
    forces = json.loads((folder/"particle_forces_half_gyr.json").read_text())
    track = next(r for r in geo["tracks"] if r["i"]==84)
    axis = np.array(track["axis"])
    records = []
    fixed = None
    with np.load(cache/"host_stellar_centres.npz") as stars:
        for e,field in zip(geo["snapshots"],forces["epochs"],strict=True):
            i = e["snap"]
            assert i == field["snap"] and stars["indices"][i]==i
            o = next(k for k in e["objects"] if k["i"]==84)
            f = next(k for k in field["objects"] if k["i"]==84)
            assert f["r_kpc"]>1000
            h = [next(k for k in e["halos"] if k["id"]==hid) for hid in e["anchors"]]
            pos = np.array([v["p"] for v in h])
            stellar = stars["position"][i].astype(float)*e["a"]
            delta = wrap(stellar[None,:,:]-pos[:,None,:],e["box_kpc"])
            separations = np.linalg.norm(delta,axis=2)
            costs = [separations[0,0]+separations[1,1],separations[0,1]+separations[1,0]]
            association = int(costs[1]<costs[0]) ^ track["host"]
            if fixed is None:
                fixed = association
            primary = h[track["host"]]
            with h5py.File(cache/f"halo_{i:03}.hdf5") as cat:
                row = np.flatnonzero(cat["id"][:]==primary["id"]).item()
                core_v = cat["velocity"][row].astype(float)
                dwarf_row = np.flatnonzero(cat["id"][:]==o["halo_id"]).item()
                dwarf_v = cat["velocity"][dwarf_row].astype(float)
            hubble = geo["hubble"]*np.sqrt(geo["omega_m"]/e["a"]**3+1.-geo["omega_m"])
            diff = delta[track["host"],fixed]
            correction = (stars["velocity"][i,fixed]-core_v+hubble*diff)@axis
            records.append(dict(snap=i,t=e["lookback_gyr"],radius_kpc=f["r_kpc"],
                scale_factor=e["a"],host_peculiar_kms=float(core_v@axis),dwarf_peculiar_kms=float(dwarf_v@axis),
                catalogue_speed=o["B_at_snap_kms"],stellar_reference_speed=float(o["B_at_snap_kms"]-correction),
                kinetic_reference_difference_kms=float(-correction),stellar_at_present_index=fixed,
                stellar_nearest_index=association,stellar_offset_kpc=float(np.linalg.norm(diff)),
                host_radius_kpc=primary["r"],host_mass_msun=primary["m"],
                assignment_costs_kpc=costs,force=f["physical_total_kms_per_gyr"][0],
                variance=f["physical_total_variance"][0]))
    t = np.array([r["t"] for r in records])
    edges = (t[0],4.,8.,t[-1])
    w = np.array([band_weights(t,a,b) for a,b in zip(edges[:-1],edges[1:],strict=True)])
    assert np.allclose(w.sum(axis=0),band_weights(t,t[0],t[-1]))
    cov = (w*np.array([r["variance"] for r in records]))@w.T
    accel = [r["force"] for r in records]
    v = [r["catalogue_speed"] for r in records]
    stellar = [r["stellar_reference_speed"] for r in records]
    bands = []
    for j,(a,b) in enumerate(zip(edges[:-1],edges[1:],strict=True)):
        full = float(w[j]@accel)
        kin = change(t,v,a,b)
        bands.append(dict(interval_gyr=[a,b],particle_kms=full,catalogue_kms=kin,
                         excess_kms=full-kin,sampling_se_kms=float(np.sqrt(cov[j,j])),
                         stellar_reference_kms=change(t,stellar,a,b)))
    total = float(w.sum(axis=0)@accel)
    diff = total-change(t,v,t[0],t[-1])
    stellar_diff = total-change(t,stellar,t[0],t[-1])
    mass_reference = next(x["base"] for x in forces["integrals"] if x["i"]==84)
    assert np.isclose(diff,total-mass_reference["catalog_velocity_change_kms"])
    assert np.isclose(total,mass_reference["total_physical_kms"][0])
    return dict(protocol="9881e32",track=84,epochs=records,bands=bands,
                band_sampling_covariance=cov.tolist(),signed_excess_kms=diff,
                early_fraction_of_signed_excess=bands[-1]["excess_kms"]/diff,
                early_at_least_half=bands[-1]["excess_kms"]>=.5*diff,
                early_minus_half_excess_kms=bands[-1]["excess_kms"]-.5*diff,
                early_minus_half_sampling_se_kms=float(np.sqrt(np.array([-.5,-.5,.5])@cov@np.array([-.5,-.5,.5]))),
                stellar_kinematic_excess_kms=stellar_diff,
                stellar_removes_half=bool(abs(stellar_diff)<=.5*abs(diff)),
                largest_stellar_offset_over_host_radius=max(r["stellar_offset_kpc"]/r["host_radius_kpc"] for r in records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path)
    res = run(parser.parse_args().cache)
    (OUT/"thelma_closure_bands.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
    print(res["bands"],res["stellar_kinematic_excess_kms"],res["largest_stellar_offset_over_host_radius"])
