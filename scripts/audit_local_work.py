"""Independent integral, polynomial-optimization and numerical challenges."""
from pathlib import Path
import csv
import hashlib
import json
import mpmath as mp
import numpy as np
from scipy.integrate import quad, IntegrationWarning
from numpy.polynomial.legendre import leggauss

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/local_work'


def main():
    import argparse
    import warnings
    warnings.simplefilter('error',IntegrationWarning)
    parser=argparse.ArgumentParser()
    parser.add_argument('--proof-only',action='store_true')
    args=parser.parse_args()
    count=0; slacks=[]; maxima=[]
    def check(ok,label):
        nonlocal count
        if not ok: raise AssertionError(label)
        count+=1
    for receipt in (['execution_receipt'] if args.proof_only else ['execution_receipt','numerical_receipt']):
        q=json.loads((OUT/(receipt+'.json')).read_text())
        for group,base in [('source_sha256',ROOT),('input_sha256',OUT),('output_sha256',OUT)]:
            for p,d in q.get(group,{}).items():
                check(hashlib.sha256((base/p).read_bytes()).hexdigest()==d,receipt+' '+p)
    mp.mp.dps=80
    q=json.loads((OUT/'main_4.2_source.json').read_text())
    bands=q['bands']; Ee=mp.mpf(q['centered_energy_upper']); Q=mp.mpf(q['centered_norm_upper'])
    def multiplier(display):
        # Arb renders non-dyadic inputs as balls. Recover the unique exact
        # decimal input from the separately saved input list, not its midpoint.
        center=mp.mpf(display.lstrip('[').split(' +/-')[0])
        value=min(map(mp.mpf,q['gammas']),key=lambda g:abs(g-center))
        check(abs(value-center)<mp.mpf('1e-28')*abs(value),'unambiguous exact multiplier input')
        return value
    def Cfun(s,B):
        r=mp.mpf('.35')+mp.mpf('.1')*s
        return (mp.mpf('.5')+mp.mpf('.5')*s)/r-(B+r)**2-mp.mpf('.0005')/r**2
    def integrate(f):
        return sum(mp.mpf('.5')*mp.quad(lambda s:f(s,mp.mpf(b['outer'])),
                   [mp.mpf(b['label_lower']),mp.mpf(b['label_upper'])]) for b in bands)
    D2=integrate(lambda s,B:mp.mpf('.0005')**2/(3*(mp.mpf('.35')+mp.mpf('.1')*s)**4*Cfun(s,B)))
    A1=mp.sqrt(integrate(lambda s,B:1/((mp.mpf('.35')+mp.mpf('.1')*s)**8*Cfun(s,B))))
    A3=mp.sqrt(integrate(lambda s,B:1/((mp.mpf('.35')+mp.mpf('.1')*s)**2*Cfun(s,B))))
    Amin=min(mp.mpf(b['inner']) for b in bands)
    def kfun(s):
        r=mp.mpf('.35')+mp.mpf('.1')*s
        return (3+2*r/Amin+(r/Amin)**2)/r**4
    S=integrate(lambda s,B:kfun(s)*mp.mpf('.0005')**2/(3*(mp.mpf('.35')+mp.mpf('.1')*s)**4*Cfun(s,B)**2))
    I40=mp.mpf('.5')/(3*mp.mpf('.1'))*(mp.mpf('.35')**-3-mp.mpf('.45')**-3)
    for field,value in [('angular_shift_norm_squared_upper',D2),('global_linear_coefficient_upper',A1),('global_inverse_radius_norm_upper',A3),('global_shift_moment_upper',S),('inverse_fourth_initial_upper',I40)]:
        check(value<=mp.mpf(q[field]),'80-digit coefficient '+field)
    A2u=mp.mpf(q['global_quadratic_coefficient_upper']);Su=mp.mpf(q['global_shift_moment_upper'])
    linear=4*mp.mpf(q['global_linear_coefficient_upper'])+2*mp.sqrt(A2u*Su)
    constant=mp.mpf(q['inverse_fourth_initial_upper'])+Su
    polynomial=[-A2u,-linear,2*Ee*A2u-constant,2*Ee*linear,2*Ee*constant]
    scaled=[v*Q**(4-i) for i,v in enumerate(polynomial)]
    roots=mp.polyroots([4*scaled[0],3*scaled[1],2*scaled[2],scaled[3]],maxsteps=200)
    candidates=[mp.mpf(0),mp.mpf(1)]+[mp.re(v) for v in roots if abs(mp.im(v))<mp.mpf('1e-60') and 0<mp.re(v)<1]
    global_max=mp.sqrt(max(mp.polyval(scaled,v) for v in candidates))
    check(global_max<=mp.mpf(q['global_rate_upper']),'independent global quartic current maximum')
    check((mp.mpf(q['horizon'])*mp.mpf(q['global_rate_upper'])+mp.mpf(q['global_inverse_radius_norm_upper'])*Q)/2<=mp.mpf(q['work_upper']),'global work endpoint rounding')
    def phi(r):
        a=mp.mpf('.35');c=mp.mpf('.45')
        if r<a:return -mp.mpf('.5')/r-5*mp.log(c/a)
        if r>c:return -1/r
        return -1/c-5*mp.log(c/r)+mp.mpf('1.25')*(1/r-1/c)
    for b,bb in zip(bands,q['band_bounds']):
        A,B=mp.mpf(b['inner']),mp.mpf(b['outer'])
        for i in range(2*q['cells_per_band']+1):
            s=mp.mpf(b['label_lower'])+(mp.mpf(b['label_upper'])-mp.mpf(b['label_lower']))*i/(2*q['cells_per_band'])
            r=mp.mpf('.35')+mp.mpf('.1')*s;m=mp.mpf('.5')+mp.mpf('.5')*s;j=m*r-r**4
            check(kfun(s)/Cfun(s,B)<=A2u,'global quadratic coefficient over labels')
            v=abs(mp.mpf('.015')*mp.sin(2*mp.pi*s))+mp.mpf('.005')
            for bound,J,key in [(A,j-mp.mpf('.0005'),'inward_initial_gap_lower'),(B,j+mp.mpf('.0005'),'outward_initial_gap_lower')]:
                gap=-(v*v/2+J/2*(r**-2-bound**-2)+phi(r)-phi(bound)+(bound*bound-r*r)/2)
                check(gap>=mp.mpf(bb[key]),'initial barrier '+key)
    # Exact maxima of the lower envelope in u=q^2, using pairwise line
    # intersections and stationary points of each active quadratic.
    for cut,local in q['cut_bounds'].items():
        d=mp.mpf(cut); norm=mp.mpf(0)
        for b in bands:
            lo=max(mp.mpf(b['label_lower']),(d-mp.mpf('.35'))/mp.mpf('.1'))
            hi=mp.mpf(b['label_upper']);B=mp.mpf(b['outer'])
            if lo<hi:
                norm+=mp.mpf('.5')*mp.quad(lambda s:1/((mp.mpf('.35')+mp.mpf('.1')*s)**2*Cfun(s,B)),[lo,hi])
        check(Q*mp.sqrt(norm)<=mp.mpf(local['moment_minus_upper']),'independent inward clipped moment')
        lines=[(multiplier(d['gamma']),mp.mpf(d['intercept_upper'])) for d in local['dual_intercepts']]
        points={mp.mpf(0),Q*Q}
        for i,(g,f) in enumerate(lines):
            for h,k in lines[:i]:
                if g==h:continue
                u=(k-f)/(g-h)
                if 0<u<Q*Q:points.add(u)
        pts=sorted(points); candidates=list(pts)
        for a,b in zip(pts[:-1],pts[1:]):
            mid=(a+b)/2;g,f=min(lines,key=lambda gf:gf[0]*mid+gf[1])
            vertex=(2*Ee*g-f)/(2*g)
            if a<vertex<b:candidates.append(vertex)
        exact=max(mp.sqrt(max(mp.mpf(0),(2*Ee-u)*min(g*u+f for g,f in lines))) for u in candidates)
        check(exact<=mp.mpf(local['rate_upper']),'independent current-envelope maximum')
        maxima.append(dict(cut=cut,independent_maximum=mp.nstr(exact,30),enclosed=local['rate_upper']))
        for cell in local['norm_cells']:
            v=Q*(mp.mpf(cell['cell'])+mp.mpf('.5'))/q['q_cells']
            check(Ee-v*v/2<=mp.mpf(cell['kinetic_upper']),'kinetic whole-cell challenge')
            check(min(g*v*v+f for g,f in lines)<=mp.mpf(cell['moment_upper']),'moment whole-cell challenge')
    for b,bb in zip(bands,q['band_bounds']):
        local=q['cut_bounds'][b['inner']]
        for sign,key in [('minus','inward'),('plus','outward')]:
            W=(mp.mpf(q['horizon'])*mp.mpf(local['rate_upper'])+mp.mpf(local['moment_'+sign+'_upper']))/2
            check(W<=mp.mpf(local['work_'+sign+'_upper']),'localized work endpoint rounding')
            check(mp.mpf(bb[key+'_margin_lower'])<=mp.mpf(bb[key+'_initial_gap_lower'])-mp.mpf(local['work_'+sign+'_upper']),'localized margin rounding')
    # Independent adaptive quadrature of the analytic clipped-moment dual.
    def coeff(s,B):
        r=.35+.1*s;C=(.5+.5*s)/r-(B+r)**2-.0005/r**2
        return r,C,.0005/(r*r*C)
    for cut,local in q['cut_bounds'].items():
        d=float(cut)
        for cand in local['moment_candidates']:
            lam=float(cand['multiplier'])
            def integrand(s,B):
                r,C,delta=coeff(s,B);xmin=1-r/d;aa=1/(4*lam*C*r*r)-xmin/r;w=delta/r
                if aa>=w:
                    return .5*(1/(4*lam*C*r*r)-max(xmin,0)/r)
                hinge=0 if aa<=-w else (aa+w)**2/(4*w)
                return .5*(min(xmin,0)/r+hinge)
            total=lam*float(Q)**2
            error=0.
            for b in bands:
                lo,hi,B=map(float,[b['label_lower'],b['label_upper'],b['outer']])
                points=[(d-.35)/.1] if lo<(d-.35)/.1<hi else None
                value,err=quad(lambda s:integrand(s,B),lo,hi,points=points,epsabs=1e-10,epsrel=2e-10,limit=100)
                total+=value;error+=err
            slack=cand['upper']-total
            check(slack>10*error,'independent clipped-moment integral and error separation')
            slacks.append(dict(cut=cut,multiplier=lam,slack=slack,quadrature_error_estimate=error))
    # Challenge the quadratic majorant with direct quartic critical points,
    # preserving arbitrary radius/angular-shift correlations in each label.
    gx,gw=leggauss(12); rng=np.random.default_rng(20261114)
    for _ in range(3000):
        b=bands[int(rng.integers(len(bands)))];s=rng.uniform(float(b['label_lower']),float(b['label_upper']))
        cut=float(rng.choice(list(q['cut_bounds'])));r,C,delta=coeff(s,float(b['outer']))
        gamma=float(multiplier(rng.choice(q['cut_bounds'][str(cut)]['dual_intercepts'])['gamma'])) if str(cut) in q['cut_bounds'] else 65536.
        p=r**-4;xmin=1-r/cut;k=(6-4*xmin+xmin*xmin)*p;h=gamma*C-k
        if h<=0:continue
        if r>=cut:H=p+4*p*p/h+gamma*C*k*delta*delta/(3*h)
        elif xmin>delta:
            xx=max(xmin,(gamma*C*delta-2*p)/h)
            H=max(0,p-4*p*xx+k*xx*xx-gamma*C*(xx-delta)**2)
        else:H=cut**-4
        direct=0.
        for z,w in zip(gx,gw/2):
            shift=delta*z
            roots=np.roots([4.,0.,-2*gamma*C*r*r,2*gamma*C*r*(1-shift)])
            ys=[0.,1/cut]+[v.real for v in roots if abs(v.imag)<1e-10 and 0<v.real<1/cut]
            val=max([0.]+[y**4-gamma*C*(1-r*y-shift)**2 for y in ys])
            direct+=w*val
        check(direct<=H+2e-8*max(1,abs(H)),'direct quartic vs quadratic dual')
    for source in json.loads((OUT/'sources.json').read_text()):
        check(source['certified_source']==(source['inward_margin_lower']>0 and source['outward_margin_lower']>0),'all decision flags')
        check(('work_upper' in source)==source['certified_source'],'failed certificates excluded')
    if args.proof_only:
        result=dict(passed_checks=count,precision_digits=80,current_envelope_maxima=maxima,
            clipped_moment_integral_slacks=slacks,scope='Proof arithmetic audit; numerical controls not included.')
        (OUT/'proof_audit.json').write_text(json.dumps(result,indent=2)+'\n')
        print('passed',count,'proof checks')
        return
    # Dynamics and tracer membership are independent of all source bounds.
    with (OUT/'main_4.2_r2048_states.csv').open() as f:states=list(csv.DictReader(f))
    mask=np.array([r['certified']=='True' for r in states]);numerical=[]
    for run in json.loads((OUT/'numerical_runs.json').read_text()):
        name=run['solver']+'_'+run['name']
        with (OUT/(name+'_tracers.csv')).open() as f:rows=list(csv.DictReader(f))
        maximum=np.array([float(r['max_radius']) for r in rows])
        crossings=int(np.sum(mask & (maximum>=.9)))
        check(crossings==0,'adverse tracer crossing '+name)
        check(run['source_min_radius']>q['support_lower'] and run['source_max_radius']<q['support_upper'],'numerical global source support')
        if run['solver']=='affine':
            check(run['min_numerical_band_margin']>0,'numerical band containment')
            with (OUT/(name+'_timeseries.csv')).open() as f:
                for row in csv.DictReader(f):
                    check(float(row['kinetic'])+float(row['Q'])**2/2<float(Ee)+1e-7,'numerical centered energy')
        numerical.append(dict(name=name,certified_count=int(mask.sum()),certified_crossings=crossings,max_certified_radius=float(maximum[mask].max())))
    repeat=json.loads((OUT/'reproduction_receipt.json').read_text())
    for r in repeat['comparisons']:
        check(r['byte_identical'] and hashlib.sha256((OUT/r['file']).read_bytes()).hexdigest()==r['sha256'],'byte-identical independent rerun')
    result=dict(passed_checks=count,precision_digits=80,current_envelope_maxima=maxima,
        clipped_moment_integral_slacks=slacks,numerical_classical_checks=numerical,
        scope='Independent computations within this project; not external peer review or proof-assistant verification.')
    (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print('passed',count,'checks; independent envelope maxima and numerical challenges')


if __name__=='__main__':main()
