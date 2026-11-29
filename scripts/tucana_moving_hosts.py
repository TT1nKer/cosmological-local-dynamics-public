"""Backward physical-coordinate tests with moving LG masses and measured astrometry."""
from functools import lru_cache
from itertools import combinations,product
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from audit_expansion_history import Background, OUT as HISTORY
from local_group_neighbors import EQ_TO_GAL
from tucana_passage import G,K,KPC_OVER_KMS_GYR,OUT,basis,quasi_normals

SUN_X=np.array([-8.122,0.,.0208])
SUN_V=np.array([12.9,245.6,7.78])
H0=.070  # km/s/kpc
YEARS=6.  # Gyr of lookback
M31_PM={'Santos2023':(.049,.011,-.038,.011),'supergiants2025':(.0459,.0081,-.0205,.0066)}

def sky_phase(center,d,u,me,mn):
    axes=basis(center)@EQ_TO_GAL.T
    return SUN_X+d[:,None]*axes[0],SUN_V+np.stack([u,K*d*me,K*d*mn],axis=1)@axes


def phases(data,z,scenario,pm_name,satellites,galaxy='Tucana'):
    # Row zero is the central orbit and the remaining rows have common draws
    # across all masses, host descriptions and expansion histories.
    tuc=data['galaxies'][galaxy]
    if scenario=='both_updates':
        tuc={**tuc,**data['alternative_tucana']}
    d,me,mn,u=(tuc[k][0]+tuc[k][1]*z[:,i] for i,k in enumerate(('D_kpc','pm_east_masyr','pm_north_masyr','vlos_kms')))
    tracer=sky_phase(tuc['center_deg'],d,u,me,mn)
    m31=data['M31']
    da=m31['D_kpc'][0]+22*z[:,4]
    vh=m31['vlos_kms'][0]+m31['vlos_kms'][1]*z[:,5]
    ra,sra,de,sde=M31_PM[pm_name]
    primary=sky_phase(m31['center_deg'],da,vh,ra+sra*z[:,6],de+sde*z[:,7])
    shape=tracer[0].shape
    bodies=[(np.zeros(shape),np.zeros(shape)),primary]
    if satellites:
        # M33 uses the VLBI proper motion listed in Santos-Santos Table 1 and
        # the nominal 859 kpc distance used by Bennet. LMC is Galactocentric.
        m33=sky_phase([23.462,30.660],np.full(len(z),859.),-180.+z[:,8],
                      .024+.007*z[:,9],.003+.008*z[:,10])
        lmc=(np.broadcast_to([-1.1,-41.1,-27.9],shape),np.broadcast_to([-57.,-226.,221.],shape))
        bodies.extend([m33,lmc])
    bodies.append(tracer)
    return np.stack([p[0] for p in bodies]),np.stack([p[1] for p in bodies])


def potential(mw,m31,satellites):
    big=np.array([mw,m31])*1e12
    cores=.23*(G*big/(100*H0**2))**(1/3)
    if satellites:
        return np.r_[big,.25e12,.18e12,0.],np.r_[cores,20.,15.,0.]
    return np.r_[big,0.],np.r_[cores,0.]


@lru_cache
def tide_history(delta):
    bg=Background(rolling=.02)
    grid=np.linspace(.45,1.,2001)
    times=(bg.clock(grid)-bg.clock(1.))/H0  # kpc/(km/s), today is zero
    _,h,hd,_,_=bg.quantities(grid,delta)
    return CubicSpline(times,H0**2*(h*h+hd),extrapolate=False)


def integrate(pos,vel,masses,cores,steps,delta=None):
    x,v=pos.copy(),vel.copy()
    dt=-YEARS/(steps*KPC_OVER_KMS_GYR)
    tidal=np.zeros(steps+1) if delta is None else tide_history(delta)(dt*np.arange(steps+1))
    pairs=[(i,j,G*masses[i],G*masses[j],cores[i]**2+cores[j]**2) for i,j in combinations(range(len(x)),2)]
    def acceleration(y,kappa):
        acc=kappa*y
        for i,j,mi,mj,eps2 in pairs:
            d=y[j]-y[i]
            kernel=d/(np.einsum('ij,ij->i',d,d)+eps2)[:,None]**1.5
            if mj:
                acc[i]+=mj*kernel
            acc[j]-=mi*kernel
        return acc
    current=x[-1][None,:,:]-x[:2]
    nearest2=np.einsum('ijk,ijk->ij',current,current)
    when=np.zeros_like(nearest2)
    a=acceleration(x,tidal[0])
    for it in range(steps):
        v+=.5*dt*a
        x+=dt*v
        a=acceleration(x,tidal[it+1])
        v+=.5*dt*a
        nxt=x[-1][None,:,:]-x[:2]
        step=nxt-current
        sq=np.einsum('ijk,ijk->ij',step,step)
        f=np.clip(-np.einsum('ijk,ijk->ij',current,step)/np.maximum(sq,1e-30),0,1)
        near=current+f[:,:,None]*step
        r2=np.einsum('ijk,ijk->ij',near,near)
        better=r2<nearest2
        when[better]=((it+f[better])*YEARS/steps)
        nearest2=np.minimum(nearest2,r2)
        current=nxt
    return np.sqrt(nearest2),when,np.linalg.norm(current,axis=2),x,v


def dop_reference(pos,vel,masses,cores,delta):
    # Separate single-state, adaptive implementation. Each acceleration sums
    # all sources directly, independently of the pair-force and leapfrog code.
    n=len(masses)
    def rhs(t,y):
        x,v=y.reshape(2,n,3)
        displacements=x[None,:,:]-x[:,None,:]
        dist2=np.sum(displacements**2,axis=2)+cores[:,None]**2+cores[None,:]**2
        np.fill_diagonal(dist2,np.inf)
        a=np.sum(displacements*(G*masses[None,:]/dist2**1.5)[:,:,None],axis=1)
        if delta is not None:a+=tide_history(delta)(t)*x
        return np.r_[v.ravel(),a.ravel()]
    t=-YEARS/KPC_OVER_KMS_GYR
    sol=solve_ivp(rhs,[0,t],np.r_[pos.ravel(),vel.ravel()],method='DOP853',rtol=2e-12,atol=1e-10,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    track=sol.sol(np.linspace(0,t,4001)).reshape(2,n,3,-1)[0]
    dist=np.linalg.norm(track[-1]-track[:2],axis=1)
    return dist.min(axis=1),dist[:,-1]


def stats(r):
    return dict(zip(('minimum','p05','median','p95','maximum'),np.quantile(r,[0,.05,.5,.95,1]),strict=True))


def run_one(pos,vel,masses,cores,delta=None):
    near,tmin,end,_,_=integrate(pos,vel,masses,cores,600,delta)
    ids=np.unique(np.r_[0:65,np.flatnonzero(np.any(np.abs(near-300.)<8.,axis=0)),np.argmin(near,axis=1)])
    nr,_,er,_,_=integrate(pos[:,ids],vel[:,ids],masses,cores,1200,delta)
    changes=np.count_nonzero((near[:,ids]<300.)!=(nr<300.))
    if changes:raise ArithmeticError(f"300 kpc crossing changed on refinement: {changes}")
    summary={}
    for i,name in enumerate(('MW','M31')):
        hits=np.flatnonzero(near[i,1:]<300.)+1
        summary[name]=dict(direct_min_kpc=near[i,0],direct_time_of_min_gyr=tmin[i,0],direct_at_six_gyr_kpc=end[i,0],
            sampled_min_kpc=stats(near[i,1:]),sampled_at_six_gyr_kpc=stats(end[i,1:]),
            under_300_count=len(hits),under_300_draw_index=hits.tolist(),
            refinement_max_min_change_kpc=np.max(abs(near[i,ids]-nr[i])),
            refinement_max_final_separation_change_kpc=np.max(abs(end[i,ids]-er[i])))
    return dict(summary=summary,refined_n=len(ids),refined_threshold_changes=int(changes)),near,end


def main():
    info=json.loads((OUT/'measurements.json').read_text())
    z=np.vstack([np.zeros(11),quasi_normals(10,11,160331)])
    amp=json.loads((HISTORY/'background.json').read_text())['control_amplitude']
    ans=dict(n_draws=len(z)-1,H0_kms_per_kpc=H0,interval_gyr=YEARS,sun_x_kpc=SUN_X.tolist(),sun_v_kms=SUN_V.tolist(),
        M31_PM_masyr=M31_PM,sources=dict(M31_legacy_and_M33_VLBI='https://arxiv.org/html/2207.02229',
        M31_new='https://doi.org/10.1051/0004-6361/202555477',LMC='https://doi.org/10.1093/mnras/stw2616',
        extended_components_and_M33_distance='https://arxiv.org/html/2509.11299v1',
        solar_frame='https://docs.astropy.org/en/stable/api/astropy.coordinates.galactocentric_frame_defaults.html'),runs=[],cosmology=[],adaptive_checks=[])
    for case,sats,pm in product(('HST','both_updates'),(False,True),M31_PM):
        pos,vel=phases(info,z,case,pm,sats)
        for mw,m31 in product((.75,1.,2.),(1.,2.,4.)):
            masses,cores=potential(mw,m31,sats)
            record=dict(tucana=case,satellites=sats,M31_PM=pm,MW_mass_1e12=mw,M31_mass_1e12=m31)
            res,near,end=run_one(pos,vel,masses,cores)
            ans['runs'].append({**record,**res})
            if case=='HST' and sats and pm=='Santos2023' and (mw,m31) in ((1.,2.),(2.,4.)):
                pairs=[]
                for delta in (-amp,amp):
                    value,nr,er=run_one(pos,vel,masses,cores,delta)
                    pairs.append((nr,er))
                    ans['cosmology'].append({**record,'delta':delta,**value})
                diff=[a-b for a,b in zip(pairs[1],pairs[0],strict=True)]
                ids=np.unique(np.r_[0:65,np.argmin(diff[1],axis=1),np.argmax(diff[1],axis=1)])
                fine=[integrate(pos[:,ids],vel[:,ids],masses,cores,1200,d) for d in (-amp,amp)]
                err_min=np.max(np.abs(fine[1][0]-fine[0][0]-diff[0][:,ids]))
                err_end=np.max(np.abs(fine[1][2]-fine[0][2]-diff[1][:,ids]))
                if max(err_min,err_end)>.01:
                    raise ArithmeticError('Paired cosmic-history difference did not converge')
                ans['cosmology'].append({**record,'paired':True,
                    'final_plus_minus_kpc':{k:stats(diff[1][i,1:]) for i,k in enumerate(('MW','M31'))},
                    'minimum_plus_minus_kpc':{k:stats(diff[0][i,1:]) for i,k in enumerate(('MW','M31'))},
                    'any_300kpc_label_changes':int(np.count_nonzero((pairs[1][0]<300.)!=(pairs[0][0]<300.))),
                    'paired_refinement_max_difference_kpc':dict(minimum=err_min,at_six_gyr=err_end)})
                for delta in (None,amp):
                    ids=np.array([0,np.argmin(near[1]),np.argmin(near[0])])
                    nf,_,ef,_,_=integrate(pos[:,ids],vel[:,ids],masses,cores,2400,delta)
                    for col,idx in enumerate(ids):
                        direct_min,direct_end=dop_reference(pos[:,idx],vel[:,idx],masses,cores,delta)
                        dif1=np.max(np.abs(direct_min-nf[:,col]));dif2=np.max(np.abs(direct_end-ef[:,col]))
                        if max(dif1,dif2)>1.0:
                            raise ArithmeticError(f"DOP853 separation check {dif1=} {dif2=}")
                        ans['adaptive_checks'].append({**record,'delta':delta,'index':int(idx),
                            'max_min_diff_kpc':dif1,'max_end_diff_kpc':dif2})
        print(case,sats,pm,'done',flush=True)
    for name in ('MW','M31'):
        runs=[r['summary'][name] for r in ans['runs']]
        print(name,'smallest',min(r['sampled_min_kpc']['minimum'] for r in runs),'crossings',sum(r['under_300_count'] for r in runs))
    (OUT/'moving_hosts.json').write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
