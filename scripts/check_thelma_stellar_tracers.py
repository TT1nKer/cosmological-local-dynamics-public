"""Compare halo motion with the changes in velocity of the same persistent member stars."""
import argparse
import hashlib
import json
import io
from zipfile import ZipFile
from pathlib import Path

import numpy as np
from check_tucana_particles import OUT


def analyze(epochs,nboot=4000):
    ids,back = np.unique(np.vstack([r["ids"] for r in epochs]),axis=0,return_inverse=True)
    cuts = np.cumsum([len(r["ids"]) for r in epochs[:-1]])
    labels = np.split(back,cuts)
    rng = np.random.default_rng(20261130)
    # Positive multiplier weights allow the same star to retain exactly the
    # same factor everywhere in its lifetime and avoid empty denominators.
    weights = rng.exponential(1.,size=(nboot,len(ids)))
    resampled = np.zeros(nboot)
    mass_sum = halo_sum = physical_sum = canonical_sum = canonical_halo = covered = 0.
    rows = []
    for k,(one,two) in enumerate(zip(epochs[:-1],epochs[1:],strict=True)):
        keys,i,j = np.intersect1d(labels[k],labels[k+1],return_indices=True)
        enough = len(keys)>=10
        row = dict(snapshots=[one["snap"],two["snap"]],interval_gyr=[one["t"],two["t"]],
                   members=[len(one["ids"]),len(two["ids"])],shared=len(keys),eligible=enough)
        if enough:
            delta = one["physical"][i]-two["physical"][j]
            ca = one["canonical"][i]-two["canonical"][j]
            halo = one["halo_physical"]-two["halo_physical"]
            halo_ca = one["halo_canonical"]-two["halo_canonical"]
            baseline = (two["t"]-one["t"])*(one["force"]+two["force"])/2.
            w = weights[:,keys]
            resampled += (w@delta)/w.sum(axis=1)-halo
            phys = float(delta.mean())
            physical_sum += phys
            halo_sum += halo
            canonical_sum += ca.mean()
            canonical_halo += halo_ca
            mass_sum += baseline
            covered += two["t"]-one["t"]
            row.update(star_physical_kms=phys,halo_physical_kms=halo,star_canonical_kms=ca.mean(),
                       halo_canonical_kms=halo_ca,particle_estimate_kms=baseline,
                       same_star_difference_kms=phys-halo)
        rows.append(row)
    delta = physical_sum-halo_sum
    n = sum(r["eligible"] for r in rows)
    return dict(epochs=len(epochs),intervals=rows,unique_tracked_stars=len(ids),eligible_intervals=n,
                duration_gyr=covered,full_coverage=(n==len(rows)),star_physical_change_kms=physical_sum,
                halo_physical_change_kms=halo_sum,star_canonical_change_kms=canonical_sum,
                halo_canonical_change_kms=canonical_halo,particle_sum_on_same_intervals_kms=mass_sum,
                matched_minus_halo_kms=delta,bootstrap_multiplier_draws=nboot,
                finite_star_central_95_kms=np.quantile(resampled,[.025,.975]).tolist() if n else None,
                matched_minus_halo_canonical_kms=canonical_sum-canonical_halo,
                forecast_18_of_22=(n>=18) if len(rows)==22 else None,
                forecast_difference_below_40=bool(abs(delta)<40.) if n else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache",type=Path,nargs="?",help="Use fetched files instead of the packaged public extract")
    args = parser.parse_args()
    folder = OUT/"ThelmaLouise"
    geo = json.loads((folder/"fire_geometry.json").read_text())
    manifest = json.loads((folder/"stellar_tracer_inputs.json").read_text())["sha256"]
    kin = json.loads((OUT/"thelma_closure_bands.json").read_text())
    epochs = []
    packed = {}
    if args.cache is None:
        with ZipFile(folder/"stellar_tracer_series.zip") as archive:
            packed = {name:archive.read(name) for name in manifest}
    for e,k in zip(geo["snapshots"],kin["epochs"],strict=True):
        name = f"cohort_{e['snap']:03}.npz"
        payload = (args.cache/name).read_bytes() if args.cache is not None else packed[name]
        if hashlib.sha256(payload).hexdigest()!=manifest[name]:
            raise ValueError("Stellar input checksum mismatch")
        with np.load(io.BytesIO(payload)) as f:
            a = e["a"]
            hubble = geo["hubble"]*np.sqrt(geo["omega_m"]/a**3+1-geo["omega_m"])
            peculiar = f["peculiar_velocity"]-f["host_velocity"]
            assert np.isclose(float(f["halo_velocity"]),k["dwarf_peculiar_kms"])
            epochs.append(dict(snap=e["snap"],t=e["lookback_gyr"],ids=f["ids"],
                physical=peculiar+hubble*f["projected_position"],canonical=a*peculiar,
                halo_physical=k["catalogue_speed"],halo_canonical=float(a*(f["halo_velocity"]-f["host_velocity"])),
                force=k["force"]))
    result = dict(protocol="cb7f0f6",**analyze(epochs))
    (OUT/"thelma_stellar_tracers.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print({k:v for k,v in result.items() if k!="intervals"})


if __name__=="__main__":
    main()
