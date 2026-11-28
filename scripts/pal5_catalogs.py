"""Retrieve and parse the original CDS fixed-width catalogs for Palomar 5."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request
import zipfile

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/"data/pal5_observations/raw"
CACHE = ROOT/"tmp/pal5_observations"
DEST = ROOT/"results/pal5_observations"
BASE = "https://cdsarc.cds.unistra.fr/ftp/"
FILES = {"rr-readme":"J/AJ/158/223/ReadMe", "rr-table2.dat":"J/AJ/158/223/table2.dat",
         "rv-readme":"J/ApJ/842/120/ReadMe", "rv-table2.dat":"J/ApJ/842/120/table2.dat",
         "phot-readme":"J/ApJ/819/1/ReadMe", "cfht-table3.dat.gz":"J/ApJ/819/1/table3.dat.gz"}
CENTER = (229.018, -.124)
ANGLE = 35.0


def download():
    RAW.mkdir(parents=True,exist_ok=True)
    manifest = json.loads((DEST/"sources.json").read_text())
    for name, url in FILES.items():
        path = RAW/name
        if not path.is_file():
            with urllib.request.urlopen(BASE+url,timeout=120) as source:
                data = source.read()
            if hashlib.sha256(data).hexdigest() != manifest[name]["sha256"]:
                raise ValueError(f"upstream bytes changed for {name}")
            path.write_bytes(data)
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest[name]["sha256"]:
            raise ValueError(f"hash mismatch: {name}")


def bundle():
    """Package the verified tables with their native CDS names and metadata."""
    download()
    manifest = (DEST / "sources.json").read_bytes()
    files = [(remote, (RAW / local).read_bytes()) for local, remote in FILES.items()]
    files.append(("sources.json", manifest))
    target = RAW / "pal5_cds_bundle.zip"
    temporary = target.with_suffix(".partial")
    with zipfile.ZipFile(temporary, "w") as archive:
        for name, data in files:
            entry = zipfile.ZipInfo(name, (2026, 11, 20, 0, 0, 0))
            compression = zipfile.ZIP_STORED if name.endswith(".gz") else zipfile.ZIP_DEFLATED
            archive.writestr(entry, data, compress_type=compression)
    with zipfile.ZipFile(temporary) as archive:
        for name, data in files:
            if archive.read(name) != data:
                raise ValueError(f"bundle verification failed for {name}")
    temporary.replace(target)
    print(target)


def columns(lines, slices):
    rows = []
    for line in lines:
        rows.append([float(line[a-1:b].strip() or b"nan") for a,b in slices])
    return np.array(rows).T


def direction(ra,dec):
    a,d=np.radians([ra,dec])
    return np.stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)],axis=-1)


def coords(ra,dec):
    a,d=np.radians(CENTER)
    angle=np.radians(ANGLE)
    east=np.array([-np.sin(a), np.cos(a),0])
    north=np.array([-np.cos(a)*np.sin(d), -np.sin(a)*np.sin(d),np.cos(d)])
    along=np.cos(angle)*east+np.sin(angle)*north
    cross=-np.sin(angle)*east+np.cos(angle)*north
    v=direction(ra,dec)
    dot=v@direction(*CENTER)
    return (np.degrees(np.arctan2(v@along,dot)),np.degrees(np.arcsin(np.clip(v@cross,-1,1))),
            np.degrees(np.arccos(np.clip(dot,-1,1))))


def sexagesimal(h,m,s,sign,d,dm,ds):
    return 15*(h+m/60+s/3600),sign*(d+dm/60+ds/3600)


def kinematics():
    rr=(RAW/"rr-table2.dat").read_bytes().splitlines()
    ra,dec,px,py,ex,ey,dist,prob,track=columns(rr,[(50,64),(74,88),(112,118),(126,132),(120,124),(134,138),(291,299),(301,304),(306,306)])
    s,b,r=coords(ra,dec)
    sel=(prob>.5)&(track==1)
    cluster=sel&(r<=.2)  # A documented 12-arcmin aperture; one star is at 11.20 arcmin.
    rrl=dict(count=len(ra),members=int(sel.sum()),core=int(cluster.sum()),tail=int((sel&~cluster).sum()),
             core_aperture_arcmin=12, count_inside_exactly_11_arcmin=int((sel&(r<=11/60)).sum()),
             mean_core_distance=float(dist[cluster].mean()), members_data=[
        dict(gaia_dr2=line[20:48].decode().strip(),ra=ra[i],dec=dec[i],s=s[i],b=b[i],distance_kpc=dist[i],
             pmra=px[i],pmdec=py[i],pmra_error=ex[i],pmdec_error=ey[i],probability=prob[i],core=bool(cluster[i]))
        for i,line in enumerate(rr) if sel[i]])
    rvlines=(RAW/"rv-table2.dat").read_bytes().splitlines()
    h,m,ss,d,dm,ds,rv,erv,pr=columns(rvlines,[(1,2),(4,5),(7,12),(15,16),(18,19),(21,25),(40,46),(48,51),(53,57)])
    ra,dec=sexagesimal(h,m,ss,np.array([-1 if row[13:14]==b"-" else 1 for row in rvlines]),d,dm,ds)
    x,y,r=coords(ra,dec)
    keep=(abs(rv+58)<24)&(r>.25)
    for _ in range(4):
        trend=np.polyfit(x[keep],rv[keep],1)
        keep=(abs(rv-np.polyval(trend,x))<10)&(r>.25)
    # Fit to one median per occupied degree to limit survey-field clustering.
    centers=[]; offsets=[]
    for i in np.unique(np.floor(x[keep])):
        group=keep & (np.floor(x)==i)
        centers.append(np.median(x[group])); offsets.append(np.median(y[group]))
    # Force the curve through the independently known cluster centre.
    xc=np.array(centers)
    coeff=np.linalg.lstsq(np.c_[xc,xc**2],offsets,rcond=None)[0]
    residual=y-(coeff[0]*x+coeff[1]*x*x)
    kin=dict(count=len(rv),retained=int(keep.sum()),range=x[keep].min().item(),range_max=x[keep].max().item(),
             track_coefficients=coeff.tolist(), track_rms_deg=np.sqrt(np.mean(residual[keep]**2)),
             rv_slope_kms_per_deg=trend[0],rv_intercept_kms=trend[1],
             median_rv_error=float(np.median(erv[keep])),
             track_stars=[dict(ra=ra[i],dec=dec[i],s=x[i],b=y[i],rv_kms=rv[i],error_kms=erv[i],
                               catalog_giant_probability=pr[i]) for i in np.flatnonzero(keep)])
    return rrl,kin


def photometry():
    CACHE.mkdir(exist_ok=True,parents=True)
    digest=hashlib.sha256((RAW/"cfht-table3.dat.gz").read_bytes()).hexdigest()
    path=CACHE/f"cfht-{digest}-v1.npz"
    if not path.exists():
        with gzip.open(RAW/"cfht-table3.dat.gz","rb") as f:
            rows=f.read().splitlines()
        h,m,ss,d,dm,ds,g,ge,gcls,red,re,rcls,field,ccd=columns(rows,[
            (1,3),(5,6),(8,13),(16,17),(19,20),(22,26),(48,53),(55,60),(62,63),
            (81,86),(88,93),(95,96),(99,100),(28,29)])
        ra,dec=sexagesimal(h,m,ss,np.array([-1 if r[14:15]==b"-" else 1 for r in rows]),d,dm,ds)
        ok=(np.isin(gcls,[-1,-2]) & np.isin(rcls,[-1,-2]) & (ge<.10) & (re<.10)
            & (g>19.5) & (g<23.15))
        ids=np.flatnonzero(ok)
        # Only merge repeated detections in different exposures/CCDs; preserve close pairs in one CCD.
        pairs=cKDTree(direction(ra[ids],dec[ids])).query_pairs(np.radians(.65/3600),output_type="ndarray")
        a,b=ids[pairs].T
        distinct=(field[a]!=field[b])|(ccd[a]!=ccd[b])
        a,b=a[distinct],b[distinct]
        poor=np.where(ge[a]**2+re[a]**2 <= ge[b]**2+re[b]**2,b,a)
        ok[poor]=False
        x,y,rad=coords(ra[ok],dec[ok])
        np.savez_compressed(path,s=x,b=y,r=rad,g=g[ok],color=g[ok]-red[ok],raw=len(rows),filtered=len(ids),merged=len(np.unique(poor)))
    with np.load(path) as data:
        return dict(data)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download",action="store_true")
    parser.add_argument("--bundle",action="store_true",help="download, verify and package the three CDS catalogs")
    options=parser.parse_args()
    if options.bundle:
        bundle()
    elif options.download:
        download()
    print({k:v for k,v in kinematics()[1].items() if k!="track_stars"})
    d=photometry()
    print({k:int(d[k]) for k in ("raw","filtered","merged")},np.percentile(d["s"],[0,10,50,90,100]))
