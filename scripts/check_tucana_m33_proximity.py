"""Use two measured M31/M33 proper-motion pairs to test an ancient compact triple."""
import json
from itertools import combinations,product
import numpy as np
from scipy.integrate import solve_ivp

from check_dwarf_clocks import OUT,MEASUREMENTS,SKY,UNIT,G
from tucana_moving_hosts import phases,potential,quasi_normals,sky_phase

RADII = [53.,63.,74.,166.]
PAIRS = [(4,1),(2,1),(2,4)]  # Tucana to M31, then M33 to each possible receiver.


def line_metrics(r,d,radius):
    """Exact minimum and interval strictly inside a sphere along each chord."""
    dd = np.einsum("ij,ij->i",d,d)
    dot = np.einsum("ij,ij->i",r,d)
    den = np.maximum(dd,1e-30)
    z = -dot/den
    nearest = r+np.clip(z,0.,1.)[:,None]*d
    nr = np.einsum("ij,ij->i",nearest,nearest)
    closest = r+z[:,None]*d
    sq = radius**2-np.einsum("ij,ij->i",closest,closest)
    half = np.sqrt(np.maximum(sq,0.)/den)
    left,right = np.maximum(0.,z-half),np.minimum(1.,z+half)
    fixed = dd<1e-30
    return nr,np.where(fixed|(sq<=0),np.where(fixed&(nr<radius**2),0.,1.),left),np.where(fixed|(sq<=0),np.where(fixed&(nr<radius**2),1.,0.),right)


def integrate(pos,vel,mass,core,ac,steps):
    x,v = pos.copy(),-vel.copy()
    t = np.linspace(0.,11.,steps+1)
    dt = 11./steps/UNIT
    a,h,tide=SKY.at(t/UNIT)
    fac=np.exp(-2*ac*(1/a-1))
    cf=(fac*(SKY.h0/h)**2)**(2/3) if ac else np.ones(len(t))
    powers=[(i,j,G*mass[i],G*mass[j],core[i]**2+core[j]**2) for i,j in combinations(range(len(mass)),2)]
    def field(i):
        acc=tide[i]*x
        for j,k,mj,mk,eps in powers:
            d=x[k]-x[j]
            kvec=fac[i]*d/(np.einsum("ij,ij->i",d,d)+eps*cf[i])[:,None]**1.5
            if mk:acc[j]+=mk*kvec
            acc[k]-=mj*kvec
        return acc
    nearest=np.full((3,x.shape[1]),np.inf)
    joint=np.zeros(x.shape[1],dtype=bool)
    first=round(8*steps/11)
    assert abs(t[first]-8.)<1e-12
    acc=field(0)
    for j in range(steps):
        if j>=first:
            prev=[x[m]-x[n] for m,n in PAIRS]
        v+=.5*dt*acc
        x+=dt*v
        acc=field(j+1)
        v+=.5*dt*acc
        if j<first:
            continue
        bounds=[]
        for k,((m,n),r) in enumerate(zip(PAIRS,prev,strict=True)):
            rs,l,h=line_metrics(r,x[m]-x[n]-r,300. if k==0 else 63.)
            nearest[k]=np.minimum(nearest[k],rs)
            bounds.append((l,h))
        l,h=bounds[0]
        for other_l,other_h in bounds[1:]:
            joint |= np.maximum(l,other_l)<np.minimum(h,other_h)
    return np.sqrt(nearest),joint


def absolute_solution(pos,vel,mass,core,ac):
    n=len(mass)
    def rhs(t,z):
        x,v=z.reshape(2,n,3)
        a,h,k=SKY.at(t)
        f=np.exp(-2*ac*(1/a-1))
        soften=(f*(SKY.h0/h)**2)**(2/3) if ac else 1.
        dis=x[None,:,:]-x[:,None,:]
        radii=np.einsum("ijk,ijk->ij",dis,dis)+soften*(core[:,None]**2+core[None,:]**2)
        np.fill_diagonal(radii,np.inf)
        acc=k*x+np.sum(dis*(G*f*mass[None,:]/radii**1.5)[:,:,None],axis=1)
        return np.r_[v.ravel(),acc.ravel()]
    sol=solve_ivp(rhs,[0.,11./UNIT],np.r_[pos.ravel(),-vel.ravel()],method="DOP853",
                  rtol=2e-11,atol=2e-9,max_step=.04,dense_output=True)
    if not sol.success:raise ArithmeticError(sol.message)
    return sol


def adaptive(pos,vel,mass,core,ac,details=False):
    n=len(mass)
    sol=absolute_solution(pos,vel,mass,core,ac)
    xx=sol.sol(np.linspace(8.,11.,3201)/UNIT)[:3*n].reshape(n,3,-1)
    dist=np.array([np.linalg.norm(xx[i]-xx[j],axis=0) for i,j in PAIRS])
    joint=(dist[0]<300)&(np.min(dist[1:],axis=0)<63)
    if not details:
        return dist.min(axis=1),bool(np.any(joint))
    from scipy.optimize import brentq
    def separation(t):
        x=sol.sol(t)[:3*n].reshape(n,3)
        return np.linalg.norm(x[4]-x[1])-300.
    grid=np.linspace(0.,11./UNIT,11001)
    points=sol.sol(grid)[:3*n].reshape(n,3,-1)
    sep=np.linalg.norm(points[4]-points[1],axis=0)-300.
    entry=np.flatnonzero((sep[1:]<=0)&(sep[:-1]>0))
    if not len(entry):
        raise ArithmeticError("Independent solver does not confirm the halo entry")
    ix=entry[0]
    first=brentq(separation,grid[ix],grid[ix+1])*UNIT
    def budget(a0,b0,num):
        s=np.linspace(a0/UNIT,b0/UNIT,num)
        loc=sol.sol(s)[:3*n].reshape(n,3,-1)
        a,h,_=SKY.at(s)
        f=np.exp(-2*ac*(1/a-1))
        cf=(f*(SKY.h0/h)**2)**(2/3) if ac else np.ones_like(s)
        forces=[]
        for body in (0,2,3):
            def at(target):
                d=loc[body]-loc[target]
                den=np.sum(d*d,axis=0)+(core[body]**2+core[target]**2)*cf
                return G*mass[body]*f*d/den**1.5
            forces.append(at(4)-at(1))
        arr=np.stack([*forces,np.sum(forces,axis=0)])
        return np.trapezoid(np.linalg.norm(arr,axis=1),s,axis=1)
    budgets=[]
    for left,right in ((0.,min(8.,first)),(8.,first)):
        if right<=left:continue
        val=budget(left,right,2049);fine=budget(left,right,4097)
        budgets.append(dict(interval_gyr=[left,right],total_by_source_kms=fine.tolist(),
                            quadrature_max_change_kms=float(max(abs(val-fine)))))
    times=np.linspace(8.,11.,len(joint))
    return dict(first_m31_300_lookback_gyr=first,joint_first_last_sample_gyr=times[joint][[0,-1]].tolist() if any(joint) else None,
                old_minimum_kpc=dist.min(axis=1).tolist(),source_order=["MW","M33","LMC","vector_sum"],
                budgets_before_first_hit=budgets)


def m33_phases(obs,z,pm):
    pos,vel=phases(obs,z,"HST",pm,True)
    c=(.024,.007,.003,.008) if pm=="Santos2023" else (.0453,.0097,.0263,.0073)
    distance=840.+11.*z[:,11]
    pos[2],vel[2]=sky_phase([23.462,30.660],distance,-180.+z[:,8],c[0]+c[1]*z[:,9],c[2]+c[3]*z[:,10])
    return pos,vel,distance


def main():
    obs=json.loads((MEASUREMENTS/"measurements.json").read_text())
    z=np.vstack((np.zeros(12),quasi_normals(10,12,193003)))
    rows=[]
    for pm,(mw,m31),ac in product(("Santos2023","supergiants2025"),((.8,1.),(1.,2.),(2.,4.)),(0.,.35)):
        pos,vel,_=m33_phases(obs,z,pm)
        mass,core=potential(mw,m31,True)
        mass[2]=3e11
        approx,joint=integrate(pos,vel,mass,core,ac,1760)
        distances=[abs(approx[0]-300.),*[abs(approx[j]-r) for j in (1,2) for r in RADII]]
        margin=np.min(distances,axis=0)
        idx=np.unique(np.r_[np.arange(15),np.argsort(margin)[:24],np.flatnonzero(margin<2.),np.flatnonzero(joint)])
        fine,joint_fine=integrate(pos[:,idx],vel[:,idx],mass,core,ac,3520)
        max_diff=float(abs(fine-approx[:,idx]).max())
        any_changes=int(np.count_nonzero(joint[idx]!=joint_fine))
        near_changes=int(np.sum((fine[0]<300)!=(approx[0,idx]<300)))+sum(int(np.sum((fine[1:]<s)!=(approx[1:,idx]<s))) for s in RADII)
        approx[:,idx]=fine;joint[idx]=joint_fine
        # Independently integrate the nominal track and the most borderline tested draw.
        errors=[]
        for i in (0,int(np.argmin(margin[1:]))+1):
            truth,check=adaptive(pos[:,i],vel[:,i],mass,core,ac)
            errors.append(dict(index=i,max_distance_error_kpc=float(np.max(abs(truth-approx[:,i]))),joint_agrees=bool(check==joint[i])))
        if any(e["max_distance_error_kpc"]>1. or not e["joint_agrees"] for e in errors):
            raise ArithmeticError(("Independent trajectory disagreement",pm,mw,m31,ac,errors))
        rare=[]
        for i in np.flatnonzero(joint[1:])+1:
            rare.append(dict(index=int(i),standardized_input=z[i].tolist(),
                             **adaptive(pos[:,i],vel[:,i],mass,core,ac,details=True)))
        d=approx[:,1:]
        near=d[1:].min(axis=0)
        row=dict(pm_pair=pm,mw_m31_trillion=[mw,m31],growth_ac=ac,
                 nominal_minimum_kpc=approx[:,0].tolist(),nominal_joint=bool(joint[0]),
                 tucana_m31_under300=int((d[0]<300).sum()),simultaneous_triple63=int(joint[1:].sum()),
                 at_separate_or_same_epochs=int(((d[0]<300)&(near<63)).sum()),
                 proximity={str(int(s)):dict(m33_to_m31=int((d[1]<s).sum()),m33_to_tucana=int((d[2]<s).sum()),
                              either=int((near<s).sum())) for s in RADII},
                 closest_kpc=d.min(axis=1).tolist(),median_kpc=np.median(d,axis=1).tolist(),
                 refined_draws=len(idx),max_refined_distance_change_kpc=max_diff,
                 refined_distance_classifications_changed=near_changes,refined_joint_changes=any_changes,adaptive_checks=errors,joint_draws=rare)
        rows.append(row)
        print(pm,mw,m31,ac,row["tucana_m31_under300"],row["proximity"]["63"],row["simultaneous_triple63"],flush=True)
    out=dict(protocol="80ba74f",draws_per_scenario=1024,seed=193003,lookback_gyr=[8.,11.],m33_today_msun=3e11,
             m33_distance_kpc=[840,11],distance_source="https://arxiv.org/abs/2304.00037",
             new_pm_source="https://doi.org/10.1051/0004-6361/202555477",legacy_source="https://arxiv.org/html/2207.02229",
             distance_order=["Tucana-M31","M33-M31","M33-Tucana"],models=rows)
    (OUT/"m33_proximity.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
