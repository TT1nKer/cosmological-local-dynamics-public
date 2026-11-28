"""A circular-orbit escape-to-sky sensitivity check for the Pal 5 timing screen."""
import json

import numpy as np
from scipy.special import ndtr

from pal5_catalogs import DEST
from test_pal5_clock import FitBank, templates

PERIOD=2*np.pi/np.sqrt(.4**-3-4)


def compare(profile,theta_arcmin,steps_per_period=60):
    keep=np.asarray(profile["keep"])
    s=np.array(profile["position"])[keep]
    edges=np.array(profile["edges"]); lo,hi=edges[:-1][keep],edges[1:][keep]
    y=np.array(profile["excess"])[keep]; se=np.array(profile["error"])[keep]
    age=(np.arange(60*steps_per_period)+.5)/steps_per_period
    u=PERIOD*age
    along=np.sqrt(2)*theta_arcmin/60*(u-np.sin(u))
    hist=templates(); shapes={k:[] for k in ("steady",*hist)}; parameters={k:[] for k in shapes}
    for scatter in (.15,.3,.6):
        kernel=ndtr((hi[:,None]-along)/scatter)-ndtr((lo[:,None]-along)/scatter)
        total=kernel.sum(axis=1)
        norm=total.mean()
        steady=total/norm
        for epoch in np.arange(15,42.01,.25):
            idx=np.floor(epoch-age+.5).astype(int)-1  # window centers at integer epochs
            valid=(idx>=0)&(idx<28)
            edge_exposure=kernel[:,~valid].sum(axis=1)/total
            if edge_exposure.max()>.10:
                continue
            shapes["steady"].append(steady)
            parameters["steady"].append([scatter,epoch,0,float(edge_exposure.max())])
            for name,h in hist.items():
                mod=np.ones_like(age)
                mod[valid]=h[idx[valid]]/h.mean()
                rate=(kernel@mod)/norm
                for f in (0,.25,.5,.75,1.):
                    shapes[name].append((1-f)*steady+f*rate)
                    parameters[name].append([scatter,epoch,f,float(edge_exposure.max())])
    if not shapes["steady"]:
        return dict(status="segment does not cover observed bins with <=10% extrapolated steady exposure")
    fits={}
    for name,candidates in shapes.items():
        b=FitBank(np.array(candidates),s,se)
        score,ix,a,bb=b.best(y[None,:])
        fits[name]=dict(chi2=float(np.sum((y/se)**2)-score[0]),
                        parameters=parameters[name][ix[0]],predicted=b.prediction(ix[0],a[0],bb[0]).tolist())
    return dict(status="fit",average_drift_deg_per_period=np.sqrt(2)*theta_arcmin/60*PERIOD,
                fits=fits,delta_chi2_original_minus_reversal=fits["original"]["chi2"]-fits["reversal"]["chi2"])


def main():
    rows=json.loads((DEST/"measurements.json").read_text())["profiles"]
    result={k:{str(t):compare(rows[k],t) for t in (9,11,13)} for k in ("primary","near_background","near_one_degree")}
    (DEST/"epicyclic_test.json").write_text(json.dumps(result,indent=2)+"\n")
    for k,d in result.items():
        print(k,[(t,v.get("delta_chi2_original_minus_reversal",v["status"])) for t,v in d.items()])


if __name__=="__main__":
    main()
