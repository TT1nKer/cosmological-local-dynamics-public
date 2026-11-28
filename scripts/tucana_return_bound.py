"""Enclose the largest observable projected velocity after one spherical turnaround."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtri

from tucana_passage import G,K,KPC_OVER_KMS_GYR,M_CAP,OUT,basis,geometry,obs_values,quantify

B=300.


def half_arc(r,p,a):
    """Kepler flight from r to apocenter a in units R=GM=1, with pericenter p."""
    ecc=(a-p)/(a+p)
    anomaly=np.arccos(np.clip((a+p-2*r)/(a-p),-1.,1.))
    return ((a+p)/2)**1.5*(np.pi-anomaly+ecc*np.sin(anomaly))


def return_time(x,p,beta):
    return half_arc(beta,p,x)+half_arc(1.,p,x)


def cap_on_return(radius,eta_abs,sine,mass,age_gyr,bracket=.08):
    """Bracket the sharp single-turnaround cap in km/s; B is the crossing radius."""
    beta=B/radius
    vunit=np.sqrt(G*mass/radius)
    period_unit=KPC_OVER_KMS_GYR*radius/vunit
    t=age_gyr/period_unit
    if return_time(1.,0.,beta)>t:
        return dict(feasible=False,lower_kms=0.,upper_kms=0.)
    pmax=beta
    if return_time(1.,beta,beta)>t:
        pmax=brentq(lambda p:return_time(1.,p,beta)-t,0,beta,xtol=1e-14)
    # t rises with both p (slower radial motion) and x (longer half-arc).
    # For each p interval the A reached at its lower edge upper-bounds all A.
    # Radial speed rises with A and falls with p; L rises with A and p.
    for bins in (32,128,512,2048,8192):
        p=np.linspace(0,pmax,bins+1)
        lo=np.ones_like(p)
        hi=np.full_like(p,2.)
        while np.any(return_time(hi,p,beta)<t):hi*=2
        for _ in range(48):
            mid=(lo+hi)/2
            fast=return_time(mid,p,beta)<=t
            lo,hi=np.where(fast,mid,lo),np.where(fast,hi,mid)
        def radial(x,p):
            return np.sqrt(np.maximum(0.,2*(x-1)*(1-p)/(x+p)))
        def transverse(x,p):
            return np.sqrt(2*x*p/(x+p))
        vals=vunit*(eta_abs*radial(lo,p)+sine*transverse(lo,p))
        ub=vunit*(eta_abs*radial(hi[:-1],p[:-1])+sine*transverse(hi[:-1],p[1:]))
        lower,upper=vals.max(),max(ub.max(),vals.max())
        if upper-lower<bracket:
            i=int(np.argmax(vals))
            return dict(feasible=True,lower_kms=lower,upper_kms=upper,grid_intervals=bins,
                        feasible_comparison_apocenter_kpc=lo[i]*radius,feasible_comparison_pericenter_kpc=p[i]*radius)
    raise ArithmeticError('Return envelope did not meet its error budget')


def finite_box(row,host,age,mass,outbound_speed_cap=None):
    """Enclose observed-minus-allowed B over the same simultaneous marginal error box."""
    mean,err=obs_values(row,host)
    z=ndtri(1-.05/12)
    coeff=basis(row['center_deg'])@basis(host['center_deg'])[0]
    los=coeff[0]*mean[3]-mean[5]-z*(abs(coeff[0])*err[3]+err[5])
    mu=coeff[1:]@mean[1:3]-z*(np.abs(coeff[1:])@err[1:3])
    # Dividing the two distance intervals removes much of the slack of using
    # the worst geometry and observed velocity from unrelated ends of a box.
    D=np.linspace(mean[0]-z*err[0],mean[0]+z*err[0],13)
    H=np.linspace(mean[4]-z*err[4],mean[4]+z*err[4],7)
    worst_out=np.inf
    worst_in=np.inf
    any_in=False
    for dl,dh in zip(D,D[1:]):
        for hl,hh in zip(H,H[1:]):
            _,rmin,_,_=geometry(row['center_deg'],host['center_deg'],dl,hl)
            _,_,eta,_=geometry(row['center_deg'],host['center_deg'],dl,hh)
            _,_,_,s=geometry(row['center_deg'],host['center_deg'],dh,hl)
            bmin=los+K*min(mu*dl,mu*dh)
            vt_cap=(np.sqrt(2*G*mass*B/(rmin*(rmin+B))) if outbound_speed_cap is None
                    else outbound_speed_cap(rmin))
            worst_out=min(worst_out,bmin-s*vt_cap)
            cap=cap_on_return(rmin,abs(eta),s,mass,age,bracket=.35)
            if cap['feasible']:
                any_in=True
                worst_in=min(worst_in,bmin-cap['upper_kms'])
    return dict(outbound_margin_lower_kms=worst_out,inbound_possible_over_elapsed_time_alone=any_in,
                inbound_margin_lower_kms=worst_in if any_in else None,
                two_phase_exclusion=bool(worst_out>0 and (not any_in or worst_in>0)))


def main():
    data=json.loads((OUT/'measurements.json').read_text())
    t=data['galaxies']['Tucana']; alt=data['alternative_tucana']; host=data['M31']
    result={'aperture_kpc':B,'mass_cap_msun':M_CAP,'scenarios':{}}
    for name,row in [('HST',t),('new_spectroscopy',dict(t,vlos_kms=alt['vlos_kms'])),
                     ('long_distance',dict(t,D_kpc=alt['D_kpc'])),('both_updates',dict(t,**alt))]:
        vals=quantify(row['center_deg'],host['center_deg'],obs_values(row,host)[0])
        R,eta,s=vals['R_kpc'],abs(vals['eta']),vals['sin_angle']
        cases={}
        for age in (6.,11.,13.8):
            cap=cap_on_return(R,eta,s,M_CAP,age)
            box=finite_box(row,host,age,M_CAP)
            def feasible_mass(mass):
                out=s*np.sqrt(2*G*mass*B/(R*(R+B)))
                reverse=cap_on_return(R,eta,s,mass,age,bracket=.15)
                return max(out,reverse['lower_kms'])-vals['B_kms']
            mass=brentq(feasible_mass,M_CAP,1e14,rtol=1e-7)
            # A lower bound on the necessary mass uses the *upper* B enclosure.
            def upper_mass_curve(mass):
                out=s*np.sqrt(2*G*mass*B/(R*(R+B)))
                return max(out,cap_on_return(R,eta,s,mass,age,bracket=.15)['upper_kms'])-vals['B_kms']
            lower_mass=brentq(upper_mass_curve,M_CAP,1e14,rtol=1e-7)*(1-1e-6)
            if upper_mass_curve(lower_mass)>=0:
                raise ArithmeticError('Lower mass endpoint does not exclude the measured component')
            # At the upper endpoint a *returning* point-mass trajectory must
            # exist inside the time window. The outbound ceiling by itself
            # would only be necessary and could not establish this endpoint.
            mass*=1.000001
            witness=cap_on_return(R,eta,s,mass,age,bracket=.15)
            a=witness['feasible_comparison_apocenter_kpc']
            p=witness['feasible_comparison_pericenter_kpc']
            vr=np.sqrt(2*G*mass*(a-R)*(R-p)/((a+p)*R**2))
            vt=np.sqrt(2*G*mass*a*p/(a+p))/R
            allowed=[eta*vr-s*vt,eta*vr+s*vt]
            if not allowed[0]<=vals['B_kms']<=allowed[1]:
                raise ArithmeticError('No timed returning witness for upper mass endpoint')
            witness['orientation_interval_kms']=allowed
            cases[str(age)]=dict(return_cap=cap,box_95=box,necessary_mass_interval_msun=[lower_mass,mass],
                                 returning_witness_at_upper_mass=witness)
        result['scenarios'][name]=cases
        print(name,[(age,v['return_cap']['upper_kms'],v['box_95'],[round(m/1e12,3) for m in v['necessary_mass_interval_msun']]) for age,v in cases.items()],flush=True)
    (OUT/'return_envelope.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
