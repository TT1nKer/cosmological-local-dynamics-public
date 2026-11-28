"""One-sided joint confidence limits allowing any dependence of the six quoted errors."""
import json

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import ndtri

from passage_forcing import (K, KPC_OVER_KMS_GYR, MEASUREMENTS, OUT, Halo, basis,
                             boundary_table, expansion, obs_values)


def pair_loss(first,second,alpha):
    """Union upper bound for a sum of two centered Gaussian-marginal errors."""
    def quantile(u):
        return first*ndtri(1-u)+second*ndtri(1-(alpha-u))
    # Every split is valid. Minimization only depends on the fixed published
    # standard errors, sky direction, and the preassigned pair error probability.
    fit=minimize_scalar(quantile,bounds=(1e-8,alpha-1e-8),method="bounded")
    return quantile(fit.x)


def directional_box(row,host,curve,b):
    mean,err=obs_values(row,host)
    c,e,n=basis(row["center_deg"]) @ basis(host["center_deg"])[0]
    d,h=mean[0],mean[4]
    edges=np.linspace(d-ndtri(.998)*err[0],d+ndtri(.998)*err[0],513)
    hmin=h-ndtri(.996)*err[4]
    pm=e*mean[1]+n*mean[2]-pair_loss(abs(e)*err[1],abs(n)*err[2],.037)
    los=c*mean[3]-mean[5]-pair_loss(abs(c)*err[3],err[5],.005)
    xmin=hmin-np.maximum(c*edges[1:],c*edges[:-1])
    if min(xmin)<=b:
        return 0.
    wmin=los+K*np.minimum(pm*edges[1:],pm*edges[:-1])
    left=np.searchsorted(curve.x,xmin,side="right")-1
    if min(left)<0 or max(xmin)>curve.x[-1]:
        raise ValueError("Velocity grid does not enclose the confidence limits")
    # Left grid knot overestimates the critical speed. Subtract a further
    # numerical margin, checked by doubling time and launch resolution below.
    return max(0.,float(min(wmin-curve(curve.x[left])))-.05)


def main():
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    h,t=data["M31"],data["galaxies"]["Tucana"]
    alt=data["alternative_tucana"]
    scenarios={"HST":t,"distance":dict(t,D_kpc=alt["D_kpc"]),
               "spectroscopy":dict(t,vlos_kms=alt["vlos_kms"]),"both":dict(t,**alt),
               "Leo T":data["galaxies"]["Leo T"]}
    result=dict(error_probabilities=dict(target_distance_two_sided=.004,
                host_distance_lower=.004,proper_motions=.037,line_of_sight_speeds=.005),
                scope="Supplementary sensitivity analysis. Gaussian marginal errors with the quoted scales; arbitrary dependence. Coverage applies to a fixed risk allocation and input scenario.",
                cases=[])
    for background in ("static","rolling_minus","rolling_plus"):
        for years in (6.,11.):
            args=(0.,years/KPC_OVER_KMS_GYR,300.,Halo("nfw"),expansion(background))
            coarse=boundary_table(*args,steps=480,launches=5001)
            fine=boundary_table(*args,steps=960,launches=10001)
            a={k:directional_box(row,h,coarse,300.) for k,row in scenarios.items()}
            z={k:directional_box(row,h,fine,300.) for k,row in scenarios.items()}
            result["cases"].append(dict(background=background,deadline_gyr=years,
                    lower_kms={k:min(a[k],z[k]) for k in a},max_grid_change_kms=max(abs(a[k]-z[k]) for k in a)))
    (OUT/"directional_errors.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["cases"][-2:])


if __name__=="__main__":
    main()
