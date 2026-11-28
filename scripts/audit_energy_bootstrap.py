"""Independent high-precision, symbolic and saved-data challenges of the proof."""
from pathlib import Path
import csv
import hashlib
import json
import mpmath as mp
import numpy as np
from scipy.integrate import quad
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/energy_bootstrap'


def main():
    checks = 0
    def check(ok, label):
        nonlocal checks
        if not ok: raise AssertionError(label)
        checks += 1
    for name in ('execution_receipt', 'particle_receipt', 'affine_receipt'):
        receipt = json.loads((OUT/(name+'.json')).read_text())
        for group, base in [('source_sha256', ROOT), ('input_sha256', OUT), ('output_sha256', OUT)]:
            for path, digest in receipt.get(group, {}).items():
                check(hashlib.sha256((base/path).read_bytes()).hexdigest() == digest, name+' '+path)
    R, r, m, alpha, zz, x = sp.symbols('R r m alpha zeta x', positive=True)
    j = m*r-alpha*r**4
    U = lambda y: j/(2*y*y)-m/y-alpha*y*y/2
    exact = (m/r-alpha*(R+r)**2+zz/r**2)*(1-r/R)**2/2-zz*(1-r/R)/r**2
    check(sp.simplify(U(R)-U(r)+zz*(R**-2-r**-2)/2-exact) == 0, 'inverse-radius energy factorization')
    check(sp.expand((1-x)**4-(1-4*x+(6-4*x+x*x)*x*x)) == 0, 'fourth-moment polynomial')
    mp.mp.dps = 80
    exact_float = lambda x: mp.mpf(float(x))
    summaries = json.loads((OUT/'sources.json').read_text())
    maxima = []
    for summary in summaries:
        q = json.loads((OUT/(summary['name']+'_source.json')).read_text())
        if q['reason'] == 'positive_energy_coefficient_not_verified':
            check(not q['certified_source'] and 'work_upper' not in q, 'early failure not a certificate')
            continue
        mc, ms, a, b, al, kick = [mp.mpf(q['model'][k]) for k in ('core_mass','shell_mass','inner','width','alpha','kick')]
        A, B, dv, dj, T = map(mp.mpf, (q['inner_boundary'],q['outer_boundary'],q['radial_width'],q['angular_width'],q['horizon']))
        c = a+b; L = ms/b
        rb = lambda s: a+b*s
        mm = lambda s: mc+ms*s
        C = lambda s: mm(s)/rb(s)-al*(B+rb(s))**2-dj/rb(s)**2
        E = ms*(kick*kick/4+dv*dv/6)
        D = mp.sqrt(ms*dj*dj/3*mp.quad(lambda s: 1/(rb(s)**4*C(s)), [0,.5,1]))
        A1 = mp.sqrt(ms*mp.quad(lambda s: 1/(rb(s)**8*C(s)), [0,.5,1]))
        A3 = mp.sqrt(ms*mp.quad(lambda s: 1/(rb(s)**2*C(s)), [0,.5,1]))
        I4 = ms/(3*b)*(a**-3-c**-3)
        for key, value in [('excitation_upper',E), ('angular_linear_norm_upper',D),
                ('moment_linear_coefficient_upper',A1), ('inverse_radius_functional_norm_upper',A3),
                ('inverse_fourth_initial_upper',I4)]:
            check(value <= exact_float(q[key]), 'independent integral '+q['name']+' '+key)
        def phi(y):
            if y < a: return -mc/y-L*mp.log(c/a)
            if y > c: return -(mc+ms)/y
            return -(mc+ms)/c-L*mp.log(c/y)-(mc-L*a)*(1/y-1/c)
        for cell in q['label_cell_bounds']:
            for fraction in (mp.mpf(0),mp.mpf('.5'),mp.mpf(1)):
                s = (cell['cell']+fraction)/q['s_cells']; rr=rb(s); mass=mm(s)
                jj=mass*rr-al*rr**4
                v=abs(kick*mp.sin(2*mp.pi*s))+dv
                gi=-(v*v/2+(jj-dj)/2*(rr**-2-A**-2)+phi(rr)-phi(A)+al*(A*A-rr*rr)/2)
                go=-(v*v/2+(jj+dj)/2*(rr**-2-B**-2)+phi(rr)-phi(B)+al*(B*B-rr*rr)/2)
                check(C(s) >= exact_float(cell['coefficient_lower']), 'coercivity cell')
                check(gi >= exact_float(cell['inward_initial_gap_lower']), 'inward cell gap')
                check(go >= exact_float(cell['outward_initial_gap_lower']), 'outward cell gap')
                a2=(3+2*rr/A+(rr/A)**2)/(rr**4*C(s))
                check(a2 <= exact_float(cell['A2_upper']), 'inverse fourth quadratic coefficient')
        # Optimize the conservative polynomial built from the saved upper
        # constants, independently of the production q-cell partition.
        Eu, Du, A1u, A2u, I4u, Q = [exact_float(q[k]) for k in
            ('excitation_upper','angular_linear_norm_upper','moment_linear_coefficient_upper',
             'moment_quadratic_coefficient_upper','inverse_fourth_initial_upper','weighted_displacement_norm_upper')]
        coeff=[-A2u, 2*Du*A2u-4*A1u, 2*Eu*A2u+8*Du*A1u-I4u, 8*Eu*A1u+2*Du*I4u, 2*Eu*I4u]
        scaled=[coeff[i]*Q**(4-i) for i in range(5)]
        roots=mp.polyroots([4*scaled[0],3*scaled[1],2*scaled[2],scaled[3]],maxsteps=200)
        candidates=[mp.mpf(0),mp.mpf(1)]+[mp.re(y) for y in roots if abs(mp.im(y))<mp.mpf('1e-60') and 0<mp.re(y)<1]
        maximum=mp.sqrt(max(mp.polyval(scaled,y) for y in candidates))
        check(maximum <= exact_float(q['absolute_current_rate_upper']), 'global quartic maximum')
        for cell in q['norm_cell_bounds']:
            qq=Q*(mp.mpf(cell['cell'])+mp.mpf('.5'))/q['q_cells']
            K=Eu+Du*qq-qq*qq/2
            moment4=I4u+4*A1u*qq+A2u*qq*qq
            check(K <= exact_float(cell['kinetic_upper']), 'kinetic norm cell')
            check(moment4 <= exact_float(cell['inverse_fourth_moment_upper']), 'moment norm cell')
        work=(T*exact_float(q['absolute_current_rate_upper'])+exact_float(q['inverse_radius_change_upper']))/2
        check(work <= exact_float(q['candidate_work_upper']), 'work endpoint rounding')
        decision = q['inward_margin_lower'] > 0 and q['outward_margin_lower'] > 0
        check(q['certified_source'] == decision, 'strict first-exit decision')
        check(('work_upper' in q) == decision, 'no failed source handed downstream')
        maxima.append(dict(name=q['name'], independent_polynomial_maximum=mp.nstr(maximum,30),
            enclosed_rate=q['absolute_current_rate_upper']))
    # Challenge every tracer energy and positive flight bound independently.
    def phi0(x):
        if x < .2: return -.5*(3*.2**2-x*x)/(2*.2**3)-5*np.log(.45/.35)
        if x < .35: return -.5/x-5*np.log(.45/.35)
        if x < .45: return -1/.45-5*np.log(.45/x)+1.25*(1/x-1/.45)
        return -1/x
    flights=[]
    for summary in json.loads((OUT/'classification_science.json').read_text()):
        source=next(s for s in summaries if s['name']==summary['source_name'])
        with (OUT/summary['states_file']).open() as f: rows=list(csv.DictReader(f))
        check(sum(r['certified']=='True' for r in rows)==summary['classical_count'], 'tracer count')
        for row in rows:
            r,u,v=map(float,(row['initial_radius'],row['radial_velocity'],row['tangent_velocity']))
            J=r*r*v*v; E=(u*u+v*v)/2+phi0(r)-r*r/2+source['work_upper']
            check(float(row['energy_cap_upper']) >= E-2e-15, 'independent tracer initial energy')
            if row['method']=='flight_time':
                speed=lambda x: 2*E-J/(x*x)+2/x+x*x
                val,err=quad(lambda x: 1/np.sqrt(speed(x)),r,.9,epsabs=1e-11,epsrel=1e-11,limit=200)
                check(float(row['flight_time_lower']) <= val+max(20*err,1e-10), 'independent flight integral')
                check(float(row['flight_time_lower']) > float(source['horizon']), 'strict flight time')
                flights.append(dict(file=summary['states_file'],index=int(row['index']),independent_time=val))
    source=next(q for q in summaries if q['name']=='extended_2.6')
    for q in json.loads((OUT/'particle_science.json').read_text()):
        check(q['classical_certified_crossings']==0, 'particle adverse crossing check')
        check(q['source_min_radius']>.25 and q['source_max_radius']<.75, 'particle support')
        check(q['gross_work_reference'] < source['work_upper'], 'particle gross work')
    for q in json.loads((OUT/'affine_runs.json').read_text()):
        check(q['certified_crossings']==0, 'continuous-mass crossing check')
        ts=np.genfromtxt(OUT/f"affine_{q['name']}_timeseries.csv",delimiter=',',names=True)
        D,E,A1,A2,I4,Qmax,A3=[source[k] for k in ('angular_linear_norm_upper','excitation_upper',
            'moment_linear_coefficient_upper','moment_quadratic_coefficient_upper','inverse_fourth_initial_upper',
            'weighted_displacement_norm_upper','inverse_radius_functional_norm_upper')]
        for row in ts:
            Q=row['Q']
            check(Q <= Qmax, 'numerical weighted norm')
            check(row['kinetic'] <= E+D*Q-Q*Q/2+2e-8, 'numerical joint energy constraint')
            check(row['inverse_fourth'] <= I4+4*A1*Q+A2*Q*Q+1e-10, 'numerical fourth moment')
            check(abs(ts['inverse_radius'][0]-row['inverse_radius']) <= A3*Q+1e-10, 'numerical endpoint moment')
        check(q['gross_plus_sampled_quadrature'] < source['work_upper'], 'affine gross work')
    repeat=json.loads((OUT/'reproduction_receipt.json').read_text())
    for q in repeat['checks']:
        check(q['byte_identical'] and hashlib.sha256((OUT/q['file']).read_bytes()).hexdigest()==q['sha256'], 'reproduction')
    result=dict(passed=True,checks=checks,precision_decimal_digits=80,quartic_maxima=maxima,
        independently_integrated_certified_flights=flights,
        scope='Independent formulas and numerical challenges inside the project; not external peer review.')
    (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print('passed',checks,'checks;',len(flights),'independent flight integrals')


if __name__ == '__main__':
    main()
