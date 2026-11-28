"""Measure the Pal 5 trailing-arm excess using two adjacent background strips."""
import json
import numpy as np
from scipy.ndimage import gaussian_filter1d

from pal5_catalogs import DEST, kinematics, photometry


def color_locus(d):
    centers=np.arange(20.55,23.01,.25)
    color_edges=np.arange(-.2,.851,.02)
    modes=[]
    for g in centers:
        select=(d["r"]<.12)&(abs(d["g"]-g)<.18)
        h=np.histogram(d["color"][select],bins=color_edges)[0]
        modes.append(color_edges[gaussian_filter1d(h.astype(float),1.3).argmax()]+.01)
    return centers,np.array(modes)


def profile(d,kin,locus,color_width=.065,half_width=.22,side_shift=.48,monitor_lo=.9,bin_width=.5):
    s=d["s"]
    y=d["b"]-np.polynomial.polynomial.polyval(s,[0,*kin["track_coefficients"]])
    on=abs(y)<half_width
    minus=(y<=-side_shift)&(y>-(side_shift+2*half_width))
    plus=(y>=side_shift)&(y<(side_shift+2*half_width))
    mag=(d["g"]>=20.45)&(d["g"]<23.)
    signal=mag&(abs(d["color"]-np.interp(d["g"],*locus))<color_width)
    monitor=mag&(d["color"]>monitor_lo)&(d["color"]<1.55)
    # Both local sides are kept separate so a linear transverse foreground
    # gradient cancels in the mean if the two sides sample comparable areas.
    edges=np.arange(1,12.5001,bin_width)
    counts=np.array([[np.histogram(s[strip & pop],edges)[0] for pop in (signal,monitor)]
                     for strip in (on,minus,plus)])
    stars,control=counts[:,0,:],counts[:,1,:]
    nonzero=np.maximum(control,1)
    rate=stars/nonzero
    variance=(stars+.5)/nonzero**2 + (stars+.5)**2/nonzero**3
    excess=rate[0]-.5*(rate[1]+rate[2])
    error=np.sqrt(variance[0]+.25*(variance[1]+variance[2]))
    # The mask depends only on disjoint red reference stars, never the putative signal.
    keep=np.all(control>=40,axis=0)
    return dict(edges=edges.tolist(),position=((edges[:-1]+edges[1:])/2).tolist(),
                counts=counts.tolist(),keep=keep.tolist(),excess=excess.tolist(),error=error.tolist(),
                off_difference=(rate[1]-rate[2]).tolist(),off_error=np.sqrt(variance[1]+variance[2]).tolist(),
                color_width=color_width,half_width=half_width,side_shift=side_shift,monitor_lo=monitor_lo)


def main():
    rr,kin=kinematics()
    d=photometry()
    locus=color_locus(d)
    profiles={}
    variants=dict(primary={},narrow_color=dict(color_width=.045),wide_color=dict(color_width=.09),
                  near_background=dict(side_shift=.35),wide_aperture=dict(half_width=.30,side_shift=.58),
                  alternative_field_color=dict(monitor_lo=1.05),one_degree=dict(bin_width=1.),
                  near_one_degree=dict(bin_width=1.,side_shift=.35))
    for name,opts in variants.items():
        profiles[name]=profile(d,kin,locus,**opts)
    data=dict(rrlyrae=rr,kinematics=kin,photometry={k:int(d[k]) for k in ("raw","filtered","merged")},
              locus=dict(g=locus[0].tolist(),color=locus[1].tolist()),profiles=profiles)
    (DEST/"measurements.json").write_text(json.dumps(data,indent=2)+"\n")
    for name,p in profiles.items():
        m=np.array(p['keep']);val=np.array(p['excess'])[m];err=np.array(p['error'])[m]
        print(name,m.sum(),np.round(np.sqrt(1/np.sum(err**-2))*sum(val/err**2),2))
    p=profiles["primary"]
    print("on/left/right control",np.array(p["counts"])[:,1,:].tolist())
    print("bins",np.array(p["position"])[p["keep"]],np.round(np.array(p["excess"])[p["keep"]],2))


if __name__=="__main__":
    main()
