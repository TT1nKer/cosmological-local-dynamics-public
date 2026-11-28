"""Localize the required external impulse to large dwarf–host separations."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri,roots_hermitenorm,roots_legendre

from check_passage_forcing import cartesian_segment,independent_tide
from passage_forcing import (G,K,KPC_OVER_KMS_GYR,MEASUREMENTS,OUT,Halo,basis,boundary_speed,
                             boundary_table,expansion,observation,obs_values,quasi_normals)


def outer_uncertainty(target,host,curve,b):
    """Integrate the geometric atom at zero separately from eligible sightlines."""
    mean,err=obs_values(target,host)
    c,e,n=basis(target["center_deg"]) @ basis(host["center_deg"])[0]
    mx=mean[4]-c*mean[0]
    sx=np.hypot(err[4],c*err[0])
    cov=-c*err[0]**2
    atom=ndtr((b-mx)/sx)
    if atom>=.05:
        return float(atom),0.
    nodes,weights=roots_legendre(160)
    u=atom+(1-atom)*(1+nodes)/2
    x=mx+sx*ndtri(u)
    xi,wi=roots_hermitenorm(24)
    d=mean[0]+cov/sx**2*(x[:,None]-mx)+np.sqrt(err[0]**2-(cov/sx)**2)*xi[None,:]
    w=c*mean[3]-mean[5]+K*d*(e*mean[1]+n*mean[2])
    sd=np.sqrt((c*err[3])**2+err[5]**2+(K*d)**2*((e*err[1])**2+(n*err[2])**2))
    passing=curve(x)[:,None]
    def cdf(J):
        return atom+(1-atom)/2*weights@ndtr((J+passing-w)/sd)@wi/np.sqrt(2*np.pi)
    return float(atom),0. if cdf(0.)>=.05 else float(brentq(lambda J:cdf(J)-.05,0.,1000.))


def physical_edge(X,b,duration,name):
    tide=independent_tide(name,duration)
    scale=(G*3e12/(100*.070**2))**(1/3)/7.8
    norm=np.log1p(7.8)-7.8/8.8
    def gravity(r):
        v=r/scale
        return G*3e12*(np.log1p(v)-v/(1+v))/(r*r*norm)
    def trial(w):
        s=cartesian_segment([X,0.,0.,w,0.,0.],0.,duration,gravity,tide,b)
        return np.linalg.norm(s.y[:3,-1])-b if s.t[-1]>=duration else -100*(duration-s.t[-1])
    return float(brentq(trial,-400.,400.,xtol=5e-8))


def central_mass_sensitivity(X,B,b,duration,name,halo):
    """Exterior monopole required in the scalar model if all extra force is interior."""
    tide=independent_tide(name,duration)
    def required(shape):
        def gap(factor):
            orbit=cartesian_segment([X,0.,0.,B,0.,0.],0.,duration,lambda r:factor*shape(r),tide,b)
            if orbit.t[-1]<duration:
                return -100*(duration-orbit.t[-1])
            return np.linalg.norm(orbit.y[:3,-1])-b
        return float(brentq(gap,.1,40.,xtol=2e-8))
    return dict(exterior_plane_kpc=b,
                necessary_global_enclosed_mass_cap_solar=1e12*required(lambda r:G*1e12/r**2),
                necessary_NFW_force_normalization_at_fixed_scale=required(halo.gravity))


def main():
    info=json.loads((MEASUREMENTS/"measurements.json").read_text())
    target,host=info["galaxies"]["Tucana"],info["M31"]
    mean,err=obs_values(target,host)
    X,B=observation(target,host,mean)
    sample=mean+err*quasi_normals(18,6,923155)
    xx,vv=observation(target,host,sample.T)
    T=11/KPC_OVER_KMS_GYR
    halo=Halo("nfw")
    results=[]
    for name in ("static","rolling_minus","rolling_plus","lcdm70","lcdm674"):
        sky=expansion(name)
        costs=[]
        for b in (300.,600.,800.,900.,1000.,1025.,1040.):
            curve=boundary_table(0.,T,b,halo,sky,launches=6001)
            crit=boundary_speed(X,0.,T,b,halo,sky)
            atom,p05=outer_uncertainty(target,host,curve,b)
            mc=np.where(xx>b,np.maximum(0.,vv-curve(np.maximum(xx,b))),0.)
            sampled=float(np.quantile(mc,.05))
            if abs(sampled-p05)>.4 or abs(curve(X)-crit)>.001:
                raise ArithmeticError((sampled,p05,curve(X),crit))
            rec=dict(outer_radius_kpc=b,central_floor_kms=B-crit,independent_p05_kms=p05,
                     geometric_zero_probability=atom,sobol_check_p05_kms=sampled)
            if b==1000.:
                direct=physical_edge(X,b,T,name)
                rec["physical_coordinate_floor_kms"]=B-direct
                if abs(direct-crit)>2e-5:
                    raise ArithmeticError("Physical-coordinate outer threshold mismatch")
                print(name,rec,flush=True)
            costs.append(rec)
        if np.any(np.diff([q["central_floor_kms"] for q in costs])>1e-5):
            raise ArithmeticError("Nested exterior floors must decrease")
        case=dict(background=name,exterior_costs=costs)
        if name in ("lcdm70","lcdm674"):
            case["no_external_force_mass_sensitivity"]=central_mass_sensitivity(X,B,1000.,T,name,halo)
        results.append(case)
    out=dict(deadline_gyr=11.,M200_solar=3e12,concentration=7.8,observed_X_kpc=X,observed_B_kms=B,
             registration="32e533d",cases=results)
    (OUT/"outer_radius_costs.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
