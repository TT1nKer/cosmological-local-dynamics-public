"""Sharp sightline and spherical-passage bounds from heliocentric observables."""
from itertools import product
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtri
from scipy.stats import qmc

from tucana_measurements import OUT

G=4.30091e-6              # kpc (km/s)^2 / solar mass
K=4.7404704635            # km/s per (kpc mas/yr)
KPC_OVER_KMS_GYR=.97779222168
BARRIERS=(150.,200.,250.,300.,350.)
M_CAP=4e12


def basis(center_deg):
    ra,dec=np.radians(center_deg)
    n=np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)])
    east=np.array([-np.sin(ra),np.cos(ra),0.])
    return np.stack([n,east,np.cross(n,east)])


def geometry(target,host,d,h):
    # proj is the M31 sightline expressed in the dwarf's local basis (n,east,north).
    proj=basis(target)@basis(host)[0]
    c=proj[0]
    sky_sine=np.hypot(proj[1],proj[2])
    R=np.hypot(d*sky_sine,d*c-h)
    eta=(d*c-h)/R
    sine=d*sky_sine/R
    return proj,R,eta,sine


def outbound_mass(R,b,speed_t):
    return speed_t**2 * R*(R+b)/(2*G*b)


def travel_floor(R,b,mass):
    """Minimum outward crossing-to-turn time, using r_apo >= R."""
    ratio=b/R
    return (KPC_OVER_KMS_GYR*np.sqrt(R**3/(2*G*mass))
            *(np.arccos(np.sqrt(ratio))+np.sqrt(ratio*(1-ratio))))


def quantify(target,host,values,b=300.,mass=M_CAP):
    d,me,mn,u,h,uh=values
    coeff,R,eta,sine=geometry(target,host,d,h)
    B=coeff[0]*u+K*d*(coeff[1]*me+coeff[2]*mn)-uh
    if np.any(eta>=0) or np.any(b>=-R*eta):
        raise ValueError("The outbound analytic branch does not cover this geometry")
    # For B<=0 this particular one-sided transverse and mass floor is zero.
    transverse=np.maximum(B,0.)/sine
    predicted=(uh-coeff[0]*u)/(K*d*np.hypot(*coeff[1:]))
    measured=(coeff[1]*me+coeff[2]*mn)/np.hypot(*coeff[1:])
    return dict(B_kms=B,relative_speed_floor_kms=np.abs(B),R_kpc=R,eta=eta,sin_angle=sine,
                comoving_projected_pm_masyr=predicted,measured_projected_pm_masyr=measured,
                outbound_transverse_floor_kms=transverse,outbound_mass_floor_msun=outbound_mass(R,b,transverse),
                necessary_bound_point_mass_msun=R*B**2/(2*G),
                maximum_outbound_B_at_cap_kms=sine*np.sqrt(2*G*mass*b/(R*(R+b))),
                return_lookback_floor_gyr=travel_floor(R,b,mass))


def obs_values(row,host):
    pairs=[row[k] for k in ('D_kpc','pm_east_masyr','pm_north_masyr','vlos_kms')]
    return np.array([v[0] for v in pairs]+[host['D_kpc'][0],host['vlos_kms'][0]]),np.array(
        [v[1] for v in pairs]+[max(host['D_kpc'][1:]),host['vlos_kms'][1]])


def quasi_normals(n_power,dimensions,seed):
    samples=qmc.Sobol(dimensions,scramble=True,seed=seed).random_base2(n_power)
    return ndtri(samples)


def summary(values):
    v=np.quantile(values,[.05,.16,.5,.84,.95])
    return dict(zip(('p05','p16','median','p84','p95'),v,strict=True))


def rectangle(row,host):
    """95% coverage by a union bound on six two-sided marginal Gaussian errors."""
    means,err=obs_values(row,host)
    z=ndtri(1-.05/(2*len(means)))
    vertices=means+np.array(list(product((-1.,1.),repeat=6)))*z*err
    vals=quantify(row['center_deg'],host['center_deg'],vertices.T)
    # B is multiaffine, hence attains its min at a vertex. R grows in both
    # distances for cos(theta)<0. sin(alpha) grows with d and falls with h.
    # Combining separate extremal bounds yields a valid conservative floor.
    assert basis(row['center_deg'])[0]@basis(host['center_deg'])[0]<0
    Rmin=vals['R_kpc'].min()
    Bmin=vals['B_kms'].min()
    Smax=vals['sin_angle'].max()
    vt=max(0.,Bmin)/Smax
    # Enclose the same simultaneous box more tightly. A distance at the
    # near edge cannot also supply the most negative transverse velocity.
    edges=np.linspace(means[0]-z*err[0],means[0]+z*err[0],513)
    hmin=means[4]-z*err[4]
    coeff,rlo,_,_=geometry(row['center_deg'],host['center_deg'],edges[:-1],hmin)
    _,_,_,shi=geometry(row['center_deg'],host['center_deg'],edges[1:],hmin)
    astro_lo=coeff[1:]@means[1:3]-z*(np.abs(coeff[1:])@err[1:3])
    los_lo=coeff[0]*means[3]-means[5]-z*(abs(coeff[0])*err[3]+err[5])
    blo=los_lo+K*np.minimum(edges[:-1]*astro_lo,edges[1:]*astro_lo)
    enclosed=outbound_mass(rlo,300.,np.maximum(0.,blo)/shi).min()
    return dict(z=z,B_lower_kms=Bmin,R_lower_kpc=Rmin,sin_upper=Smax,outbound_transverse_lower_kms=vt,
                outbound_mass_lower_msun=enclosed,coarse_global_mass_lower_msun=outbound_mass(Rmin,300.,vt),
                return_lookback_lower_gyr=travel_floor(Rmin,300.,M_CAP),
                mass_scatter_convention='M31 distance uncertainty conservatively symmetrized to 22 kpc')


def all_six(data,noise):
    host=data['M31']
    rows={}
    for name,row in data['galaxies'].items():
        means,err=obs_values(row,host)
        coeff,_,_,_=geometry(row['center_deg'],host['center_deg'],means[0],means[4])
        def project(v):
            d,me,mn,u,h,uh=v.T
            return coeff[0]*u+K*d*(coeff[1]*me+coeff[2]*mn)-uh
        nominal=project(means)
        samples=project(means+noise*err)
        rows[name]=dict(nominal_B_kms=nominal,measurement_draws_B_kms=summary(samples),
                        unit_M31_sightline_in_dwarf_basis=coeff.tolist(),
                        relative_speed_floor_lower_onesided_95_kms=0. if np.quantile(samples,.05)*np.quantile(samples,.95)<=0
                            else min(abs(np.quantile(samples,.05)),abs(np.quantile(samples,.95))))
    return rows


def run():
    data=json.loads((OUT/'measurements.json').read_text())
    host=data['M31']
    primary=data['galaxies']['Tucana']
    noise=quasi_normals(17,6,93271)
    alt=data['alternative_tucana']
    ans=dict(six_HST=all_six(data,noise),scenarios={})
    for label,row in [('HST',primary),('new_spectroscopy',dict(primary,vlos_kms=alt['vlos_kms'])),
                      ('long_distance',dict(primary,D_kpc=alt['D_kpc'])),('both_updates',dict(primary,**alt))]:
        means,err=obs_values(row,host)
        args=row['center_deg'],host['center_deg']
        nom=quantify(*args,means)
        results=dict(nominal=nom,bonferroni_95=rectangle(row,host),uncertainty={})
        for rho in (-1.,0.,1.):
            draws=noise.copy()
            draws[:,2]=rho*noise[:,1]+np.sqrt(1-rho*rho)*noise[:,2]
            q=quantify(*args,(means+draws*err).T)
            results['uncertainty'][str(rho)]={k:summary(q[k]) for k in ('B_kms','outbound_transverse_floor_kms',
                'outbound_mass_floor_msun','return_lookback_floor_gyr','comoving_projected_pm_masyr','necessary_bound_point_mass_msun')}
        results['barriers']={str(int(b)):dict(mass_floor_msun=outbound_mass(nom['R_kpc'],b,nom['outbound_transverse_floor_kms']),
                return_min_gyr=travel_floor(nom['R_kpc'],b,M_CAP)) for b in BARRIERS}
        # Under a point/truncated halo M(<R)=M200, solve b=R200(M).
        R,vt=nom['R_kpc'],nom['outbound_transverse_floor_kms']
        def r200(m):
            return (G*m/(100*.070**2))**(1/3)
        upper=(100*.070**2/G)*(-nom['eta']*R)**3
        root=brentq(lambda m:m-outbound_mass(R,r200(m),vt),1e10,upper)
        results['self_consistent_truncated_M200']=dict(mass_msun=root,r200_kpc=r200(root))
        ans['scenarios'][label]=results
    mu=np.array([primary['pm_east_masyr'],primary['pm_north_masyr']])
    pred=np.array(data['pre_HST_tucana_forecast_masyr'])
    ans['published_point_forecast']=dict(observed_minus_predicted_masyr=(mu[:,0]-pred).tolist(),
        HST_only_component_standard_errors=((mu[:,0]-pred)/mu[:,1]).tolist(),
        HST_only_joint_squared_residual_uncorrelated=np.sum(((mu[:,0]-pred)/mu[:,1])**2))
    (OUT/'bounds.json').write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n')
    for label,row in ans['scenarios'].items():
        n=row['nominal']; box=row['bonferroni_95']
        print(label,[round(n[k],3) for k in ('B_kms','R_kpc','outbound_transverse_floor_kms','return_lookback_floor_gyr')],
              n['outbound_mass_floor_msun']/1e12,'robust',box['B_lower_kms'],box['outbound_mass_lower_msun']/1e12,box['return_lookback_lower_gyr'])
    print('six',{k:round(r['nominal_B_kms'],1) for k,r in ans['six_HST'].items()})


if __name__=='__main__':
    run()
