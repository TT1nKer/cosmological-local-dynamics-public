"""Prospectively selected luminous Tucana analogues in an independent periodic volume."""
import argparse
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from scipy.spatial import cKDTree
from passage_forcing import G,KPC_OVER_KMS_GYR as UNIT,MEASUREMENTS
from local_group_neighbors import EQ_TO_GAL,unit

OUT=MEASUREMENTS.parent/"tucana_followup"
H=.6774
BOX=15000/H
URL="https://zenodo.org/api/records/22214967/files/FIREbox_z0_catalog.txt.gz/content"


def wrapped(x):
    return x-BOX*np.rint(x/BOX)


def between(x,lo,hi):
    return (x>=lo)&(x<=hi)


def observed_environment():
    dwarf=json.loads((MEASUREMENTS/"measurements.json").read_text())["galaxies"]["Tucana"]
    groups=json.loads((MEASUREMENTS.parent/"group_flow/neighbors.json").read_text())["variants"]
    position=dwarf["D_kpc"][0]*(EQ_TO_GAL@unit(*dwarf["center_deg"]))
    ans={}
    for name,rows in groups.items():
        ranked=[]
        for row in rows:
            centre=1000*row["distance_mpc"]*unit(row["l_deg"],row["b_deg"])
            ranked.append(dict(group=row["name"],distance_from_tucana_kpc=float(np.linalg.norm(centre-position)),mass_msun=row["mass_msun"]))
        ans[name]=sorted(ranked,key=lambda r:r["distance_from_tucana_kpc"])
    return ans


def run(path):
    if not path.exists():urlretrieve(URL,path)
    with path.open("rb") as f:digest=hashlib.file_digest(f,"md5").hexdigest()
    if digest!="71ba62a9aa9f3b786d96b138fe8dc454":raise ValueError("FIREbox checksum mismatch")
    with gzip.open(path,"rt") as f:
        fields=next(row for row in f if row.strip() and not row.startswith("#")).split()
        raw=np.loadtxt(f).T
    d=dict(zip(fields,raw,strict=True))
    m=10**d["log10_Mhalo"]/H
    main=d["hostHaloID"]==-1
    choices=np.flatnonzero(main & between(m,5e11,3e12))
    p=np.column_stack([d[x] for x in ("Xc","Yc","Zc")])/H
    v=np.column_stack([d[x] for x in ("VXc","VYc","VZc")])
    aperture=("log10_Mstar_0p1Rhalo","log10_Mstar_10kpc")
    stars=np.array([10**d[c]/H for c in aperture])
    pairs=[];tracers=[]
    spatial=cKDTree(p%BOX,boxsize=BOX)
    by_id={int(key):i for i,key in enumerate(d["haloID"])}
    for first,second in combinations(choices,2):
        sep=wrapped(p[first]-p[second]);length=np.linalg.norm(sep)
        if not between(length,500.,1100.):continue
        if m[second]>m[first]:first,second=second,first;sep=-sep
        mid=p[second]+.5*sep
        others=main & (m>min(m[first],m[second]))
        others[[first,second]]=False
        isolated=not np.any(np.linalg.norm(wrapped(p[others]-mid),axis=1)<2000)
        axis=sep/length
        radial=float((v[first]-v[second])@axis+.1*H*length)
        pair_no=len(pairs)
        pairs.append(dict(primary=int(d["haloID"][first]),observer=int(d["haloID"][second]),distance_kpc=float(length),
                          isolated=isolated,approaching=radial<0,radial_kms=radial,mass_msun=m[[first,second]].tolist()))
        for rev,(primary,obs) in enumerate(((first,second),(second,first))):
            n=(-1)**rev*axis
            rp=wrapped(p-p[primary]);ro=wrapped(p-p[obs])
            distance=np.linalg.norm(rp,axis=1)
            distance_obs=np.linalg.norm(ro,axis=1)
            good=between(distance,1073,1573)&between(distance_obs,605,1105)
            # Independently check wrapped Cartesian distances against a periodic tree.
            nearby=set(spatial.query_ball_point(p[obs]%BOX,1105.))
            if not set(np.flatnonzero(good))<=nearby:raise ArithmeticError("Periodic mismatch")
            for i in np.flatnonzero(good&np.any(between(stars,1e5,1e7),axis=0)):
                pec=float((v[i]-v[primary])@n)
                b=pec+.1*H*float(rp[i]@n)
                # Both distances exceed the companion radius in these geometries.
                def point(dv):return -G*m[obs]*dv/np.linalg.norm(dv)**3
                f=float((point(ro[i])-point(wrapped(p[primary]-p[obs])))@n/UNIT)
                parent_id=int(d["hostHaloID"][i])
                third=None
                if parent_id>=0:
                    parent=by_id[parent_id]
                    dp=wrapped(p[parent]-p[primary]);dc=wrapped(p[i]-p[parent])
                    bulk=float((v[parent]-v[primary]+.1*H*dp)@n)
                    internal=float((v[i]-v[parent]+.1*H*dc)@n)
                    # Wrapped positions can differ by a box across very long
                    # paths. Only report a decomposition that closes locally.
                    if abs(b-bulk-internal)>1e-7:raise ArithmeticError("Third-host velocity decomposition")
                    third=dict(id=parent_id,mass_msun=float(m[parent]),distance_kpc=float(np.linalg.norm(dc)),
                               radius_kpc=float(d["Rhalo"][parent]/H),bulk_B_kms=bulk,internal_B_kms=internal)
                tracers.append(dict(pair=pair_no,reverse=bool(rev),id=int(d["haloID"][i]),r_primary_kpc=distance[i],
                                    r_observer_kpc=distance_obs[i],mstar_msun=stars[:,i].tolist(),peculiar_B_kms=pec,
                                    B_kms=b,companion_kms_per_gyr=f,host_id=parent_id,assigned_host=third))
    summary=[]
    for mode in ("all","isolated","isolated_approaching"):
        pn={i for i,pair in enumerate(pairs) if mode=="all" or (pair["isolated"] and (mode=="isolated" or pair["approaching"]))}
        for rev in (False,True):
            for k,ap in enumerate(aperture):
                for minimum in (1e5,6.26e5):
                    rows=[r for r in tracers if r["pair"] in pn and r["reverse"]==rev and minimum<=r["mstar_msun"][k]<=1e7]
                    summary.append(dict(hosts=mode,pairs=len(pn),reverse=rev,aperture=ap,min_mass=minimum,n=len(rows),
                           distinct=len({r["id"] for r in rows}),fast=sum(r["B_kms"]>=134.4 for r in rows),
                           nominal_fast=sum(r["B_kms"]>=181.64665 for r in rows),
                           max_B_kms=max((r["B_kms"] for r in rows),default=None)))
    return dict(source=URL,md5=digest,halo_count=len(m),host_mass_candidates=len(choices),pairs=pairs,tracers=tracers,counts=summary,
                observed_external_group_distances=observed_environment())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog",type=Path)
    data=run(parser.parse_args().catalog)
    (OUT/"firebox.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    for row in data["counts"][::4]:print(row,flush=True)
