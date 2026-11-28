"""Apply the passage test to the two extended NFW halos used for the old forecast."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtri

from tucana_passage import G, K, KPC_OVER_KMS_GYR, M_CAP, OUT, geometry, obs_values, quantify, rectangle, travel_floor
from tucana_return_bound import B, cap_on_return, finite_box


class NFW:
    def __init__(self, m200, hubble, c=7.8):
        self.scale = (G*m200/(100*hubble**2))**(1/3)/c
        self.mnorm = m200/(np.log1p(c)-c/(1+c))

    def enclosed(self,r):
        x = r/self.scale
        return self.mnorm*(np.log1p(x)-x/(1+x))

    def potential(self,r):
        return -G*self.mnorm*np.log1p(r/self.scale)/r

    def outward_cap(self,r):
        work = self.potential(r)-self.potential(B)
        return np.sqrt(2*work/((r/B)**2-1))

    def max_apocenter(self,age):
        # All mass inside the outer turn placed at the center gives a lower time.
        # A^3/M(A) grows for NFW, as does the dimensionless free-fall factor.
        def elapsed(a):
            return travel_floor(a,B,self.enclosed(a))-age
        return brentq(elapsed,B,1e5)+1e-6


def timed_outbound_box(row, host, potential, distance_bins=(64,32)):
    """Lower flight time for all outward solutions in the simultaneous error box.

    The bound assumes circular speed decreases for r>=B, true for both profiles tested.
    """
    mean,err = obs_values(row,host)
    z = ndtri(1-.05/12)
    d = np.linspace(mean[0]-z*err[0],mean[0]+z*err[0],distance_bins[0]+1)
    h = np.linspace(mean[4]-z*err[4],mean[4]+z*err[4],distance_bins[1]+1)
    dl,hl = np.meshgrid(d[:-1],h[:-1])
    dh,hh = np.meshgrid(d[1:],h[1:])
    sky = row["center_deg"],host["center_deg"]
    c,rlo,_,_ = geometry(*sky,dl,hl)
    _,rhi,_,_ = geometry(*sky,dh,hh)
    _,_,eta,s = geometry(*sky,dh,hl)  # smallest |eta|, largest s
    mu = c[1:] @ mean[1:3]-z*(abs(c[1:]) @ err[1:3])
    bmin = c[0]*mean[3]-mean[5]-z*(abs(c[0])*err[3]+err[5])+K*np.minimum(mu*dl,mu*dh)
    cmin = (rlo/B)**2-1
    a2 = cmin*(eta/s)**2-1
    a1 = 2*cmin*bmin*abs(eta)/s**2
    a0 = cmin*(bmin/s)**2-2*(potential(rhi)-potential(B))
    assert np.all(a2>0) and np.all(a1>0)
    possible = a0<=0
    if not np.any(possible):
        return dict(eligible_cells=0,minimum_gyr=None)
    # A feasible speed u>=0 must satisfy a2*u^2+a1*u+a0<=0 in its cell.
    u = -2*a0[possible]/(a1[possible]+np.sqrt(a1[possible]**2-4*a2[possible]*a0[possible]))
    r = rlo[possible]
    vt = (bmin/s)[possible]
    # For x=r'/R, Phi(R)-Phi(xR) is the integral of V_c^2(Ry) d(log y)
    # from x to 1. It decreases with R on this radial range. Combining the
    # maximum work and minimum centrifugal term on each interval bounds v_r.
    x = np.linspace(B/r,1.,2049)
    speed2 = u**2+2*(potential(r)-potential(x[:-1]*r))-vt**2*(x[1:]**-2-1)
    paths = np.all(speed2>0,axis=0)
    if not np.any(paths):
        return dict(eligible_cells=0,minimum_gyr=None)
    times = np.sum(np.diff(x[:,paths],axis=0)/np.sqrt(speed2[:,paths]),axis=0)
    return dict(eligible_cells=int(np.count_nonzero(paths)),
                minimum_gyr=np.min(KPC_OVER_KMS_GYR*r[paths]*times),
                radial_intervals=len(x)-1,distance_cells=len(d[:-1])*len(h[:-1]))


def main():
    info = json.loads((OUT/"measurements.json").read_text())
    row,host = info["galaxies"]["Tucana"],info["M31"]
    alt = info["alternative_tucana"]
    scenarios = {"HST":row,"long_distance":dict(row,D_kpc=alt["D_kpc"]),
                 "new_spectroscopy":dict(row,vlos_kms=alt["vlos_kms"]),"both_updates":dict(row,**alt)}
    out = dict(source="https://arxiv.org/html/2207.02229", b_kpc=B, concentration=7.8, nominal=[], box_95={})
    # A separate, post-protocol historical reduction gives the opposite velocity shift.
    historic = [216.7, 2.9]
    stress = {"855_kpc":dict(row,vlos_kms=historic),
              "887_kpc":dict(row,vlos_kms=historic,D_kpc=alt["D_kpc"])}
    extra = {"source":"https://arxiv.org/abs/1902.07228", "vlos_kms":historic, "measurements":{}, "NFW_box_95":{}}
    for name, alt_row in stress.items():
        meas = quantify(alt_row["center_deg"],host["center_deg"],obs_values(alt_row,host)[0])
        extra["measurements"][name] = dict(B_kms=meas["B_kms"],box_B_lower_kms=rectangle(alt_row,host)["B_lower_kms"],
                                           four_trillion_13p8=finite_box(alt_row,host,13.8,M_CAP),
                                           point_mass_timed_outbound=timed_outbound_box(alt_row,host,lambda r:-G*M_CAP/r))
    out["historical_spectroscopic_stress"] = extra
    extra["NFW_timed_outbound"] = {key:timed_outbound_box(v,host,NFW(3e12,.074).potential) for key,v in stress.items()}
    for m200 in (2.8e12,3e12):
        for hubble in (.067,.070,.074):
            halo = NFW(m200,hubble)
            obs = quantify(row["center_deg"],host["center_deg"],obs_values(row,host)[0])
            r,eta,s = obs["R_kpc"],abs(obs["eta"]),obs["sin_angle"]
            for age in (11.,13.8):
                amax = halo.max_apocenter(age)
                upper_mass = halo.enclosed(amax)
                cap = cap_on_return(r,eta,s,upper_mass,age)
                out["nominal"].append(dict(m200_msun=m200,H0_kms_per_kpc=hubble,age_gyr=age,
                    mass_at_present_radius_msun=halo.enclosed(r),apocenter_ceiling_kpc=amax,
                    mass_ceiling_for_return_msun=upper_mass,outbound_B_ceiling_kms=s*halo.outward_cap(r),
                    bound_allows_return=cap["feasible"],returning_B_ceiling_kms=cap["upper_kms"]))
                # M(<r) grows with both M200 and H0 at fixed c. This single largest
                # halo provides an upper force envelope over the parameters above.
                if m200==3e12 and hubble==.074:
                    out["box_95"][str(age)] = {key:finite_box(v,host,age,upper_mass,halo.outward_cap)
                                              for key,v in scenarios.items()}
                    extra["NFW_box_95"][str(age)] = {key:finite_box(v,host,age,upper_mass,halo.outward_cap)
                                                     for key,v in stress.items()}
    (OUT/"extended_halo.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    for key,rows in out["box_95"].items():
        print(key,{k:(round(v["outbound_margin_lower_kms"],1),v["inbound_margin_lower_kms"]) for k,v in rows.items()})


if __name__=="__main__":
    main()
