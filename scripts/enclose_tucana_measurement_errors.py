"""A simultaneous error-propagated impulse floor for the declared Gaussian errors."""
import json
from flint import arb as A
import numpy as np
from enclose_tucana_impulse import OUT,MEASUREMENTS,geometry,preliminary,run,lo,hi


def box(a,b):
    # Form a ball containing both endpoints, including input rounding.
    return a.union(b)


def boxes():
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    d=data["galaxies"]["Tucana"];host=data["M31"]
    toA=lambda x:A(str(x))
    ra,dec=[toA(v)*A.pi()/180 for v in d["center_deg"]]
    hr,hd=[toA(v)*A.pi()/180 for v in host["center_deg"]]
    c=dec.cos()*hd.cos()*(ra-hr).cos()+dec.sin()*hd.sin()
    e=hd.cos()*(hr-ra).sin();n=hd.sin()*dec.cos()-hd.cos()*dec.sin()*(ra-hr).cos()
    z=toA(2.58);zv=toA(2.18);root=toA(2).sqrt()
    coverage=1-2*(z/root).erfc()-(zv/root).erfc()
    assert coverage>toA(.95)
    low,high=[toA(d["D_kpc"][0])+s*z*toA(d["D_kpc"][1]) for s in (-1,1)]
    hc=toA(host["D_kpc"][0]);herr=z*22
    halo=box(hc-herr,hc+herr)
    get=lambda k,i:toA(d[k][i])
    K=toA("4.7404704635")
    m=e*get("pm_east_masyr",0)+n*get("pm_north_masyr",0)
    var=(e*get("pm_east_masyr",1))**2+(n*get("pm_north_masyr",1))**2
    l=c*get("vlos_kms",0)-toA(host["vlos_kms"][0]);lv=(c*get("vlos_kms",1))**2+toA(host["vlos_kms"][1])**2
    answer=[]
    for j in range(8):
        dl=low+(high-low)*j/8;dh=low+(high-low)*(j+1)/8
        dist=box(dl,dh)
        # The lower endpoint in B is concave in distance, the upper convex.
        intervals=[]
        for dd in (dl,dh):
            mean=l+K*dd*m;err=zv*(lv+(K*dd)**2*var).sqrt()
            intervals.append(box(mean-err,mean+err))
        geom=(halo-dist*c,dist*(1-c*c).sqrt(),intervals[0].union(intervals[1]))
        answer.append((geom,[float(lo(dl)),float(hi(dh))]))
    return coverage,answer


def main():
    coverage,regions=boxes()
    # One deliberately conservative budget, tested across every distance cell.
    budget=60.;floor=30.
    levels=[(220,5,320),(900,4,8),(2400,4,4)]
    results=[]
    for geom,dist in regions:
        premise=preliminary(floor,geom,budget)
        result=run(budget,levels,floor,geom)
        results.append(dict(distance_kpc=dist,geometry_X_Y_B=[[lo(x),hi(x)] for x in geom],premise=premise,**result))
    out=dict(coverage_lower=lo(coverage),budget_kms=budget,all_excluded=all(r["excluded"] for r in results),
             method="Independent Gaussian velocities/proper motions, conditional on distance. Quoted distance scales 36 and 22 kpc. Union bound for two distance intervals and the combined conditional velocity interval.",cells=results)
    (OUT/"measurement_enclosure.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out["all_excluded"])


if __name__=="__main__":
    main()
