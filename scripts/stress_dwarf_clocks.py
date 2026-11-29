"""Replicate the Tucana tail with new astrometric draws; independently check entry times."""
import json
from itertools import combinations
import numpy as np
from scipy.integrate import solve_ivp
from check_dwarf_clocks import OUT,MEASUREMENTS,SKY,UNIT,G,ages,integrate_entries
from tucana_moving_hosts import phases,potential,quasi_normals


def adaptive(x,v,mass,core,ac):
    count=len(mass)
    def parameters(t):
        a,h,k=SKY.at(t)
        f=np.exp(-2*ac*(1/a-1));radius=(f*(SKY.h0/h)**2)**(1/3)
        return f,k,radius
    def rhs(t,z):
        xx,ww=z.reshape(2,count,3)
        f,k,r=parameters(t)
        d=xx[None,:,:]-xx[:,None,:]
        den=np.einsum("ijk,ijk->ij",d,d)+(core[:,None]**2+core[None,:]**2)*(r if ac else 1.)**2
        np.fill_diagonal(den,np.inf)
        a=k*xx+np.sum((G*f*mass[None,:]/den**1.5)[:,:,None]*d,axis=1)
        return np.r_[ww.ravel(),a.ravel()]
    def event(n,use_virial):
        def crossing(t,z):
            xx=z[:3*count].reshape(count,3)
            return np.linalg.norm(xx[-1]-xx[n])-((G*mass[n]/(100*SKY.h0**2))**(1/3)*parameters(t)[2] if use_virial else 300.)
        crossing.direction=1
        return crossing
    events=[event(n,b) for b in (False,True) for n in (0,1)]
    sol=solve_ivp(rhs,(0.,11./UNIT),np.r_[x.ravel(),-v.ravel()],rtol=4e-11,atol=1e-9,method="DOP853",
                  max_step=.045,events=events)
    if not sol.success:raise ArithmeticError(sol.message)
    times=[]
    for i,e in enumerate(events):
        hits=sol.t_events[i]
        times.append(11. if e(sol.t[-1],sol.y[:,-1])<=0 else (hits[-1]*UNIT if len(hits) else 0.))
    return np.array(times).reshape(2,2)


def main():
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    z=quasi_normals(12,11,501791)
    ans=dict(seed=501791,n=len(z),models=[],adaptive=[])
    for mw,m31,case,ac in ((1.,2.,"HST",0.),(2.,4.,"HST",0.),(2.,4.,"HST",.35),
                           (2.,4.,"both_updates",0.),(2.,4.,"both_updates",.35)):
        mass,cores=potential(mw,m31,True)
        x,v=phases(data,z,case,"Santos2023",True)
        # Batch size changes neither the Sobol design nor the equations.
        pieces=[integrate_entries(x[:,ix],v[:,ix],mass,cores,ac,1760) for ix in np.array_split(np.arange(len(z)),8)]
        t=np.concatenate([u[0] for u in pieces],axis=2)
        inside=np.concatenate([u[1] for u in pieces],axis=2)
        old=t.max(axis=1)>=ages("Tucana")[1]
        row=dict(mass_1e12=[mw,m31],astrometry=case,ac=ac,t90_eligible_count=old.sum(axis=1).tolist(),
                 n_censored_either_host=np.any(inside,axis=1).sum(axis=1).tolist(),apertures=["fixed300","R200c"])
        ans["models"].append(row)
        if case=="HST" and mw==2. and ac==0.:
            eligible=np.flatnonzero(old[0])
            if len(eligible):
                row["eligible_pm_sigma_p10_p50_p90"]=np.quantile(z[eligible,1:3],[.1,.5,.9],axis=0).tolist()
            # An eligible orbit and a clear miss are checked independently.
            finite=np.flatnonzero(old[0]&~inside[0].any(axis=0))
            for i in np.unique(np.r_[0,eligible[:2],finite[:2]]):
                ref=adaptive(x[:,i],v[:,i],mass,cores,ac)
                ans["adaptive"].append(dict(galaxy="Tucana",index=int(i),max_difference_gyr=float(np.max(abs(t[:,:,i]-ref)))))
    x,v=phases(data,z[:48],"HST","Santos2023",True,galaxy="Cetus")
    for ac in (0.,.35):
        mass,cores=potential(1.,2.,True);t,_,_=integrate_entries(x,v,mass,cores,ac,3520)
        ids=np.argsort(abs(t[0].max(axis=0)-ages("Cetus")[1]))[:3]
        for i in ids:
            ref=adaptive(x[:,i],v[:,i],mass,cores,ac)
            ans["adaptive"].append(dict(galaxy="Cetus",ac=ac,index=int(i),max_difference_gyr=float(np.max(abs(t[:,:,i]-ref)))))
    (OUT/"clock_stress.json").write_text(json.dumps(ans,indent=2,allow_nan=False)+"\n")
    print([(r["astrometry"],r["mass_1e12"],r["t90_eligible_count"]) for r in ans["models"]],flush=True)


if __name__=="__main__":
    main()
