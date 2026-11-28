"""Conditionally map two frozen first-passage histories onto Pal 5 sky counts."""
import gzip
import json
import numpy as np
from scipy.special import ndtr
from scipy.stats import chi2

from pal5_catalogs import DEST, ROOT

SEED=20261120
DRAWS=1200
ANCHOR=(.8,26.,1.5)


def templates():
    with gzip.open(ROOT/"results/escape_response_dynamics/forecast_work.json.gz") as file:
        original=json.load(file)["epochs"]
    with gzip.open(ROOT/"results/escape_reversal/forecast_work.json.gz") as file:
        reversal=json.load(file)["0.025"]["epochs"]
    return {name:np.array([e["escapes"]/384 for e in rows])
            for name,rows in (("original",original),("reversal",reversal))}


def map_history(history,s,bin_size):
    # Earlier escapes drift farther out. Uniform launches supply the only
    # time-dependent component, and every released tracer gets equal weight.
    times=np.arange(.5,28.501,.02)
    edges=np.arange(29)+.5
    normalized=history/history.mean()
    profiles=[]; params=[]
    x=(s[:,None]+bin_size*np.array([-.4,-.2,0,.2,.4])).ravel()
    for width in (.75,1.5,3.):
        kernel=np.diff(ndtr((edges[None,:]-times[:,None])/width),axis=1)
        smoothed=(kernel@normalized)/kernel.sum(axis=1)
        for drift in np.round(np.arange(.5,2.001,.1),2):
            for epoch in np.arange(1,42.5,.5):
                # Keep the entire analysis footprint inside the simulated history.
                if epoch-12.5/drift-2.5*width<.5 or epoch-1/drift+2.5*width>28.5:
                    continue
                y=np.interp(epoch-x/drift,times,smoothed).reshape(len(s),-1).mean(axis=1)
                for f in (.25,.5,.75,1.):
                    profiles.append((1-f)+f*y)
                    params.append((drift,epoch,width,f))
    return np.array(profiles),np.array(params)


class FitBank:
    """Weighted least squares in two nonnegative endpoint intensities per shape."""
    def __init__(self, shapes,s,error):
        t=(s-1)/11.5
        self.left=shapes*(1-t)/error
        self.right=shapes*t/error
        self.ll=np.einsum("ij,ij->i",self.left,self.left)
        self.rr=np.einsum("ij,ij->i",self.right,self.right)
        self.lr=np.einsum("ij,ij->i",self.left,self.right)
        self.det=np.maximum(self.ll*self.rr-self.lr**2,1e-30)
        self.error=error

    def best(self,data):
        y=data/self.error
        u=self.left@y.T; v=self.right@y.T
        a=(self.rr[:,None]*u-self.lr[:,None]*v)/self.det[:,None]
        b=(self.ll[:,None]*v-self.lr[:,None]*u)/self.det[:,None]
        ok=(a>=0)&(b>=0)
        a0=np.maximum(u,0)/self.ll[:,None]; b0=np.maximum(v,0)/self.rr[:,None]
        axis_a=u*a0>=v*b0
        a=np.where(ok,a,np.where(axis_a,a0,0))
        b=np.where(ok,b,np.where(axis_a,0,b0))
        score=a*u+b*v
        i=score.argmax(axis=0); j=np.arange(len(data))
        return score[i,j],i,a[i,j],b[i,j]

    def prediction(self,index,a,b):
        return (self.left[index]*a+self.right[index]*b)*self.error


def simulations(truth,counts,rng):
    # Model three independent sky strips. Keep the original coverage mask and
    # weights fixed when refitting the mocks. Preserve transverse gradients.
    stars,red=counts[:,0],counts[:,1]
    flank_rate=(stars[1:]+.5)/(red[1:]+1)
    means=red*np.vstack((truth+np.mean(flank_rate,axis=0),flank_rate))
    simstar=rng.poisson(means,(DRAWS,*means.shape))
    simred=rng.poisson(red,(DRAWS,*red.shape))
    rates=simstar/np.maximum(simred,1)
    return rates[:,0]-.5*(rates[:,1]+rates[:,2])


def analyze(row,calibrate=False):
    keep=np.array(row["keep"])
    if keep.sum()<6:
        return dict(used=int(keep.sum()),status="too few independent longitudinal bins for this comparison")
    counts=np.array(row["counts"])[:,:,keep]
    s=np.array(row["position"])[keep]; y=np.array(row["excess"])[keep]; se=np.array(row["error"])[keep]
    off=np.array(row["off_difference"])[keep]/np.array(row["off_error"])[keep]
    n=len(s); names=["smooth","original","reversal"]
    banks={"smooth":FitBank(np.ones((1,n)),s,se)}; parameters={}
    anchor_banks={}; anchor_shape={}
    for name,h in templates().items():
        shape,par=map_history(h,s,np.diff(row["edges"])[0])
        parameters[name]=par
        banks[name]=FitBank(np.vstack((np.ones((1,n)),shape)),s,se)
        mask=np.isclose(par[:,:3],ANCHOR).all(axis=1)
        anchor_banks[name]=FitBank(np.vstack((np.ones((1,n)),shape[mask])),s,se)
        anchor_shape[name]=shape[mask & (par[:,3]==1)][0]
    # A competing angular feature has no release clock or cluster physics.
    bumps=np.array([1+height*np.exp(-.5*((s-center)/width)**2)
                    for center in np.arange(1,12.6,.5) for width in (.5,1.,2.,3.5)
                    for height in (.25,.5,1.,2.,4.)])
    spatial=FitBank(np.vstack((np.ones((1,n)),bumps)),s,se)
    fits={}; predictions={}
    yy=np.sum((y/se)**2)
    for name in names:
        score,ix,a,b=banks[name].best(y[None,:])
        idx=int(ix[0]); pred=banks[name].prediction(idx,a[0],b[0])
        par=parameters[name][idx-1].tolist() if name!="smooth" and idx else None
        fits[name]=dict(chi2=float(yy-score[0]),endpoints=[a[0],b[0]],mapping=par,predicted=pred.tolist())
        predictions[name]=pred
    smooth=fits["smooth"]["chi2"]
    delta=fits["original"]["chi2"]-fits["reversal"]["chi2"]
    out=dict(used=n,position=s.tolist(),observed=y.tolist(),error=se.tolist(),fits=fits,
             delta_chi2_original_minus_reversal=delta,off_asymmetry_chi2=float(off@off),
             smooth_reference_chi2_tail=float(chi2.sf(smooth,n-2)))
    out["free_spatial_bump_chi2"]=float(yy-spatial.best(y[None,:])[0][0])
    if n>=12:
        # Blocked extrapolation/interpolation tests the fitted clock on unseen sky.
        loss={name:0. for name in names+["spatial_bump"]}
        for held in np.array_split(np.arange(n),3):
            train=np.ones(n,dtype=bool);train[held]=False
            for name,full in (banks | {"spatial_bump":spatial}).items():
                shape=(full.left+full.right)*se
                training=FitBank(shape[:,train],s[train],se[train])
                _,idx,a,b=training.best(y[None,train])
                pred=full.prediction(idx[0],a[0],b[0])
                loss[name]+=float(np.sum(((y[held]-pred[held])/se[held])**2))
        out["three_block_prediction_chi2"]=loss
    if not calibrate:
        return out
    def classify(draws,group):
        chunks=[]
        for block in np.array_split(draws, int(np.ceil(len(draws)/64))):
            scores=[group[name].best(block)[0] for name in names]
            chunks.append(np.stack(scores,axis=1))
        return np.vstack(chunks)
    rng=np.random.default_rng(SEED)
    scores=classify(simulations(predictions["smooth"],counts,rng),banks)
    gain=np.max(scores[:,1:],axis=1)-scores[:,0]
    actual=smooth-min(fits[k]["chi2"] for k in names[1:])
    out["look_elsewhere_p"]=(1+np.sum(gain>=actual-1e-9))/(DRAWS+1)
    out["null_gain95"]=float(np.quantile(gain,.95))
    out["fitted_template_calibration"]={}
    for name in names[1:]:
        scores=classify(simulations(predictions[name],counts,rng),banks)
        simulated_delta=scores[:,2]-scores[:,1]
        out["fitted_template_calibration"][name]=dict(
            chance_at_least_as_original_favoring=float((1+np.sum(simulated_delta<=delta))/(DRAWS+1)),
            central90=np.quantile(simulated_delta,[.05,.95]).tolist())
    out["injections"]={}
    for name in names[1:]:
        # An explicitly optimistic experiment: all of the excess is modulated.
        base=predictions["smooth"]; model=base*anchor_shape[name]
        if model.sum()<=0: raise ValueError("no positive stream intensity")
        model*=np.sum(base*counts[0,1])/np.sum(model*counts[0,1])
        draws=simulations(model,counts,rng)
        rates={}
        for label,group in (("free_clock",banks),("known_clock",dict(anchor_banks,smooth=banks["smooth"]))):
            scores=classify(draws,group)
            d=scores[:,2]-scores[:,1]
            margin=d if name=="reversal" else -d
            rates[label]=dict(correct=float(np.mean(margin>1e-8)),
                              tie=float(np.mean(abs(margin)<=1e-8)),wrong=float(np.mean(margin< -1e-8)))
        out["injections"][name]=rates
    return out


def main():
    data=json.loads((DEST/"measurements.json").read_text())
    results={}
    for key,p in data["profiles"].items():
        results[key]=analyze(p,calibrate=key in ("primary","near_background","near_one_degree"))
    # Separate the effect of a different flank definition from its larger sky coverage.
    matched=dict(data["profiles"]["near_background"])
    matched["keep"]=(np.array(matched["keep"])&np.array(data["profiles"]["primary"]["keep"])).tolist()
    results["near_on_common_sky"]=analyze(matched)
    out=dict(seed=SEED,draws=DRAWS,injection_anchor=ANCHOR,profiles=results,
             mapping_parameter_order=["degrees per reference period","present epoch relative to kick",
                                      "Gaussian width in periods","fraction of modeled release modulated"])
    (DEST/"clock_test.json").write_text(json.dumps(out,indent=2)+"\n")
    for key,v in results.items():
        print(key,v["used"],v.get("delta_chi2_original_minus_reversal"),v.get("look_elsewhere_p"))
    print(results["primary"].get("injections"))


if __name__=="__main__":
    main()
