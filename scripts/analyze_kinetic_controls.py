"""Reproduce scaling audit and an analytic counterexample to universal dominance."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.integrate import solve_ivp
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.spherical_vlasov import kurth_radial_sample
from cosmolocal.coherent_profiles import normalized_amplitude


def scaling_audit():
    out=ROOT/'results/kinetic_pilots';result={};lam=.4
    for label,folder in [('upstream',out),('origin_fixed',out/'origin_fix')]:
        a=np.genfromtxt(folder/'classical/moments.csv',delimiter=',',names=True)
        b=np.genfromtxt(folder/'classical_compact/moments.csv',delimiter=',',names=True)
        matching=len(a)==len(b) and np.allclose(a['time'],b['time']/lam**1.5,rtol=1e-13,atol=1e-13)
        assert matching
        difference=float(np.max(abs(a['moment_scale']-b['moment_scale']/lam)))
        result[label]=dict(max_normalized_scale_difference=difference,
                           matching_observation_times=bool(matching),observations=len(a))
    assert result['upstream']['max_normalized_scale_difference']>.01
    assert result['origin_fixed']['max_normalized_scale_difference']<1e-12
    (out/'unit_rescaling.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def static_countercontrol():
    # This is a prescribed static source, NOT a self-consistent evolved sample.
    # Initial states only provide a common nontrivial set for two exact tests.
    R=.4;C=R-R**4;alpha=1.;b=.6;s=.2
    q,v,w=kurth_radial_sample(15,R0=R,U0=0,C=C)
    r=np.linalg.norm(q,axis=1);j=(q[:,0]*v[:,1]-q[:,1]*v[:,0])**2
    D=1/np.sqrt(r*r+s*s)-1/np.sqrt(b*b+s*s)
    G=.5*np.sum(v*v,axis=1)-j/(2*b*b)-D-.5*alpha*r*r+.5*alpha*b*b
    static=G<0 # G is conserved; at the outer boundary it is .5 radial_speed^2.
    A,ell=normalized_amplitude(q,v,R,0,C)
    # sigma(a) is maximized at an endpoint since Plummer M(r)/r^3 is monotone.
    # a=ell is the largest allowed a and hence the most favorable choice.
    aa=np.maximum(ell,1e-15)
    sigma=R*R/np.sqrt(C)*np.maximum(abs(1/((aa*R)**2+s*s)**1.5-1/R**3),
                                    abs(1/(R*R+s*s)**1.5-1/R**3))
    rows=[]
    for t in [0.,.25,.5,1.,2.,4.,8.,16.]:
        coherent=(ell>0)&(np.log(A)+.5*t*sigma<0)
        rows.append(dict(time=t,static_energy_candidate_mass=float(w[static].sum()),
                         coherent_candidate_mass=float(w[coherent].sum())))
    assert rows[-1]['coherent_candidate_mass']==0
    assert rows[-1]['static_energy_candidate_mass']>.1
    result=dict(R=R,C=C,alpha=alpha,plummer_scale=s,outer_radius=b,particles=len(q),
                rows=rows,scope='Analytical static-potential control on common initial states; not an evolved self-consistent galaxy. Positive energy-barrier margins imply all-future radial confinement; absence of a coherent candidate is inconclusive.')
    out=ROOT/'results/kinetic_diagnostics/static_countercontrol.json'
    out.write_text(json.dumps(result,indent=2)+'\n')
    return result


def exact_uniform_control():
    """No sampled source: integrate changes in analytic depths at scale extrema."""
    R0=.4;U0=np.sqrt(719/15000);C=.3744;b=.6
    turning=lambda t,z:z[1]
    sol=solve_ivp(lambda t,z:[z[1],C/z[0]**3-1/z[0]**2+z[0]],(0,4),[R0,U0],
                  events=turning,dense_output=True,method='DOP853',rtol=2e-13,atol=2e-15,max_step=.01)
    q,v,w=kurth_radial_sample(15,R0=R0,U0=U0,C=C)
    r=np.linalg.norm(q,axis=1);j=(q[:,0]*v[:,1]-q[:,1]*v[:,0])**2
    aa=np.r_[0,np.linspace(.005,.395,79)]
    def depth(R,r):
        # b exceeds every attained R. The r=0 branch is finite.
        return np.where(r<R,1.5/R-.5*r*r/R**3,1/np.maximum(r,1e-300))-1/b
    G=.5*np.sum(v*v,axis=1)-j/(2*b*b)-depth(R0,r)-.5*r*r+.5*b*b
    rows=[]
    for T in [0.,.5,1.,2.,4.]:
        knots=np.unique(np.r_[0,sol.t_events[0][sol.t_events[0]<T],T])
        W=np.zeros_like(aa);minimum=R0
        for t0,t1 in zip(knots[:-1],knots[1:]):
            ra=sol.sol(t0)[0];rb=sol.sol(t1)[0];minimum=min(minimum,ra,rb)
            if sol.sol((t0+t1)/2)[1]>0:W+=depth(ra,aa)-depth(rb,aa)
        Dmax=depth(minimum,aa);old=np.zeros(len(r),bool)
        for a,cost,D in zip(aa,W,Dmax):
            boundary=np.minimum(0,-D+.5*(b*b-a*a)+.5*j*(1/(a*a)-1/b**2)) if a>0 else 0.
            old|=(r>a)&(r<b)&(G+cost<boundary)
        rows.append(dict(time=T,erosion_from_origin=float(W[0]),
                         variation_candidate_mass=float(w[old].sum()),coherent_candidate_mass=1.))
    result=dict(rows=rows,turning_times=sol.t_events[0].tolist(),
                scope='Exact uniform-ball source formulas, evaluated with high-accuracy numerical scale extrema. No particle-deposited field or time-sampled variation; old-condition coverage uses the same 80 inner barriers as the kinetic diagnostic. Exact coherent amplitudes remain below one for all sampled states.')
    (ROOT/'results/kinetic_diagnostics/exact_uniform_control.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    # Exact moment identity for the perturbation, independent of particle noise.
    moment=Fraction(1,3)-Fraction(10,7)*Fraction(3,7)+Fraction(25,49)*Fraction(3,5)
    assert moment==Fraction(4,147)
    delta=Fraction(1,2)*Fraction(234,625)/Fraction(2,5)**2*Fraction(1,20)**2*moment
    kick_energy=dict(radial_kick_moment=str(moment),exact_delta_kinetic=str(delta),
                     delta_kinetic=float(delta),fraction_initial_gravity=float(delta/Fraction(3,2)))
    (ROOT/'results/kinetic_diagnostics/canonical_kick_energy.json').write_text(json.dumps(kick_energy,indent=2)+'\n')
    print(json.dumps(dict(scaling=scaling_audit(),static=static_countercontrol(),
                         exact_uniform=exact_uniform_control(),kick_energy=kick_energy),indent=2))
