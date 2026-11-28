"""Measure the projected force requirements, including nuisance correlations and delay."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, roots_hermitenorm

from passage_forcing import (CASES, K, KPC_OVER_KMS_GYR, MEASUREMENTS, OUT, Halo, basis,
                             boundary_speed, boundary_table, budget, confidence_box, expansion,
                             obs_values, observation, quasi_normals, scalar_path)


def measurement_quantiles(row,host,curve,b,rho):
    mean,err = obs_values(row,host)
    c,e,n = basis(row["center_deg"]) @ basis(host["center_deg"])[0]
    nodes,weights = roots_hermitenorm(32)
    d = mean[0]+err[0]*nodes[:,None]
    h = mean[4]+err[4]*nodes[None,:]
    x = h-c*d
    w = c*mean[3]-mean[5]+K*d*(e*mean[1]+n*mean[2])
    var_pm = (e*err[1])**2+(n*err[2])**2+2*rho*e*n*err[1]*err[2]
    std = np.sqrt((c*err[3])**2+err[5]**2+(K*d)**2*var_pm)
    if np.any(x>curve.x[-1]):
        raise ValueError("Increase velocity coverage")
    critical = curve(np.maximum(x,b))
    def cdf(j):
        return weights @ np.where(x>b,ndtr((j+critical-w)/std),1.) @ weights/(2*np.pi)
    return {key:0. if cdf(0.)>=p else brentq(lambda j:cdf(j)-p,0.,2000.)
            for key,p in (("p05",.05),("median",.5),("p95",.95))}


def peak_threshold(x,w,deadline,b,halo,sky):
    """Constant inward differential acceleration saturates a pointwise force cap."""
    def gap(acceleration):
        pos,_,end=scalar_path(x,w,0.,deadline,b,halo,sky,acceleration)
        return pos-b if end>=deadline else -100*(deadline-end)
    if gap(0.)<=0:
        return 0.
    high=10.
    while gap(high)>0:
        high*=2
    return brentq(gap,0.,high,xtol=5e-9)/KPC_OVER_KMS_GYR  # km/s per Gyr


def main():
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    h,t = data["M31"],data["galaxies"]["Tucana"]
    alt=data["alternative_tucana"]
    scenarios={"HST":t,"spectroscopy":dict(t,vlos_kms=alt["vlos_kms"]),
               "distance":dict(t,D_kpc=alt["D_kpc"]),"both":dict(t,**alt)}
    out=dict(phase_assumptions="Any radial phase, transverse host motion free",aperture_kpc=300.,
             cosmology_age_gyr=expansion("rolling_plus").age*KPC_OVER_KMS_GYR,
             cases=[],other_sightlines=[],numerics=[])
    b=out["aperture_kpc"]
    x,w=observation(t,h,obs_values(t,h)[0])
    noise=quasi_normals(16,6,702883)
    for name in CASES:
        sky=expansion(name)
        for potential in ("point4","nfw","nfw_strong"):
            halo=Halo(potential)
            for years in (6.,11.,13.,13.8):
                duration=years/KPC_OVER_KMS_GYR
                if duration>=sky.age:
                    continue
                curve=boundary_table(0.,duration,b,halo,sky,steps=640,launches=8001)
                true=boundary_speed(x,0.,duration,b,halo,sky)
                error=abs(curve(x)-true)
                if error>.004:
                    raise ArithmeticError(f"Boundary interpolation error {error} km/s")
                case=dict(background=name,halo=potential,deadline_gyr=years,
                          critical_backward_speed_kms=true,central_budget_kms=max(0.,w-true),
                          interpolation_error_kms=error,scenarios={})
                if potential=="nfw" and years in (6.,11.):
                    case["minimum_peak_accel_kms_per_gyr"]=peak_threshold(x,w,duration,b,halo,sky)
                    case["quiet_recent_interval_kms"]={str(d):budget(x,w,d/KPC_OVER_KMS_GYR,duration,b,halo,sky)
                                                       for d in (0.,2.,4.)}
                for key,row in scenarios.items():
                    xx,ww=observation(row,h,obs_values(row,h)[0])
                    case["scenarios"][key]=dict(central_kms=max(0.,ww-float(curve(xx))),
                        error_box_lower_kms=confidence_box(row,h,curve,b),
                        pm_covariance={str(rho):measurement_quantiles(row,h,curve,b,rho) for rho in (-1.,0.,1.)})
                if potential=="nfw" and years in (6.,11.):
                    for key,row in data["galaxies"].items():
                        xx,ww=observation(row,h,obs_values(row,h)[0])
                        rec=dict(target=key,slab_distance_kpc=xx,projected_backward_speed_kms=ww,
                                 background=name,deadline_gyr=years)
                        rec["central_budget_kms"]=max(0.,ww-float(curve(xx))) if xx>b else 0.
                        rec["independent_p05_kms"]=measurement_quantiles(row,h,curve,b,0.)["p05"]
                        rec["error_box_lower_kms"]=confidence_box(row,h,curve,b)
                        out["other_sightlines"].append(rec)
                        if key in ("Tucana","Leo T"):
                            mean,err=obs_values(row,h)
                            xx,ww=observation(row,h,(mean+err*noise).T)
                            pct=np.quantile(np.where(xx>b,np.maximum(0.,ww-curve(np.maximum(xx,b))),0.),.05)
                            out["numerics"].append(dict(target=key,background=name,deadline_gyr=years,
                                sobol_minus_quadrature_p05_kms=pct-rec["independent_p05_kms"]))
                            if abs(pct-rec["independent_p05_kms"])>.3:
                                raise ArithmeticError("Check probability integration")
                out["cases"].append(case)
            print(name,potential,"done",flush=True)
    (OUT/"thresholds.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
