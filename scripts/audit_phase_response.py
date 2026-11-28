"""Independent identities and saved-data challenges for the phase/edge study.

These checks do not validate the numerical continuum evolution. Only the
explicit linear-reference and conditional force statements use Arb bounds.
"""
from pathlib import Path
import hashlib
import json
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as sp
from cosmolocal.affine_source import sheet_mass

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/phase_response'


def main():
    checks = 0
    def check(ok, label):
        nonlocal checks
        if not ok:
            raise AssertionError(label)
        checks += 1
    for name in ('execution_receipt', 'rank_reference_receipt', 'rank_refinement_receipt', 'analysis_receipt'):
        receipt = json.loads((OUT/(name+'.json')).read_text())
        for group, base in [('source_sha256', ROOT), ('input_sha256', OUT), ('output_sha256', OUT), ('figure_sha256', ROOT)]:
            for file, digest in receipt.get(group, {}).items():
                check(hashlib.sha256((base/file).read_bytes()).hexdigest() == digest, name+' '+file)
    mp.mp.dps = 80
    a, b, Mc, Ms = map(mp.mpf, ('.35', '.1', '.5', '.5'))
    for filename in ('linear_reference_bounds.json', 'linear_reference_bounds_p192.json'):
        q = json.loads((OUT/filename).read_text())
        check(q['certified_linear_reference'] and not q['certified_source'], 'reference scope')
        for row in q['cell_bounds']:
            for part in (mp.mpf(0), mp.mpf('.5'), mp.mpf(1)):
                s = (row['cell']+part)/q['cells']
                r = a+b*s
                wc = mp.sqrt((Mc+Ms*s)/r**3-4)
                ws = mp.sqrt(wc**2+(Ms/b)/r**2)
                amp = abs(mp.mpf('.015')*mp.sin(2*mp.pi*s))/wc+mp.mpf('.005')/ws+mp.mpf('.001')/(r**3*ws**2)
                check(mp.mpf(row['coherent_frequency_lower']) <= wc <= mp.mpf(row['coherent_frequency_upper']), 'coherent interval')
                check(mp.mpf(row['relative_frequency_lower']) <= ws <= mp.mpf(row['relative_frequency_upper']), 'relative interval')
                check(amp <= mp.mpf(row['radius_displacement_upper']), 'reference amplitude')
    energy_bound = json.loads((OUT/'rank_reference_energy_bounds.json').read_text())
    check(energy_bound['certified_reference_energy_bound'] and not energy_bound['certified_source'], 'rank energy scope')
    E = Ms/2*mp.quad(lambda s: (a+b*s)**2*((mp.mpf('.015')*mp.sin(2*mp.pi*s))**2+mp.mpf('.005')**2/3), [0, .5, 1])
    C = Ms*mp.mpf('.0005')**2/6*mp.quad(lambda s: 1/((a+b*s)**4*((Mc+Ms*s)/(a+b*s)**3-4)), [0, 1])
    check(E <= mp.mpf(energy_bound['initial_energy_upper']), 'independent initial energy integral')
    check(C <= mp.mpf(energy_bound['forcing_square_shift_upper']), 'independent square-completion integral')
    for i in range(257):
        s = mp.mpf(i)/256; r = a+b*s
        check(mp.mpf(energy_bound['quadratic_coefficient_lower']) <= r*r*((Mc+Ms*s)/r**3-4), 'energy coercivity sample')
    # Symbolic expansion of the exact same-configuration physical force.
    x, r0, m, alpha = sp.symbols('x r0 m alpha', positive=True)
    j = m*r0-alpha*r0**4
    f = j/x**3-m/x**2+alpha*x
    wc2 = m/r0**3-4*alpha
    check(sp.simplify(f.subs(x, r0)) == 0, 'stationary circular force')
    check(sp.simplify(sp.diff(f, x).subs(x, r0)+wc2) == 0, 'linear restoring coefficient')
    check(sp.simplify(sp.diff(f, x, 2)-(12*j/x**5-6*m/x**4)) == 0, 'second derivative')
    zeta, delta_m, d = sp.symbols('zeta delta_m d')
    physical = (j+zeta)/(r0+d)**3-(m+delta_m)/(r0+d)**2+alpha*(r0+d)
    frozen = -wc2*d+zeta/r0**3-delta_m/r0**2
    remainder = f.subs(x, r0+d)+wc2*d+zeta*((r0+d)**-3-r0**-3)-delta_m*((r0+d)**-2-r0**-2)
    check(sp.simplify(physical-frozen-remainder) == 0, 'force defect identity')
    # Exact rational pair potential and gradient: no production energy function.
    w = list(map(sp.Rational, ['1/20', '1/10', '3/20', '1/5']))
    mass = sum(w)
    labels = [(sum(w[:i])+w[i]/2)/mass for i in range(4)]
    import itertools
    for perm in itertools.permutations([sp.Rational(i, 10) for i in (3, 4, 5, 6)]):
        cross = sum(w[i]*w[k]*max(perm[i]-perm[k], 0) for i in range(4) for k in range(i+1, 4))
        pair = sum(w[i]*w[k]*abs(perm[i]-perm[k]) for i in range(4) for k in range(4))/4
        linear = sum(w[i]*mass*(labels[i]-sp.Rational(1, 2))*perm[i] for i in range(4))
        check(cross == pair-linear and cross >= 0, 'exact rank potential identity')
        for i in range(4):
            grad = w[i]*(sum(w[k] for k in range(i+1, 4) if perm[i] > perm[k])-sum(w[k] for k in range(i) if perm[k] > perm[i]))
            rank = sum(w[k] for k in range(4) if perm[k] < perm[i])+w[i]/2
            check(grad == w[i]*(rank-mass*labels[i]), 'exact rank potential gradient')
    edge = json.loads((OUT/'exact_edge_counterexample.json').read_text())
    for row in edge['rows']:
        e = sp.Rational(row['shift'])
        # Integral at the inner edge: L/(2e) integral_0^e (e-y) dy.
        y = sp.symbols('y')
        integral = 5/(2*e)*sp.integrate(e-y, (y, 0, e))
        check(integral == sp.Rational(row['exact_edge_mass_residual']), 'independent edge integral')
        check(integral/e == sp.Rational(5, 4), 'first order edge error')
    # Conditional bounds challenged at exact high-precision force values.
    for q in json.loads((OUT/'conditional_force_bounds.json').read_text()):
        check(not q['certified_source'], 'conditional scope')
        D, dj = mp.mpf(q['displacement']), mp.mpf(q['angular_width'])
        for row in q['cell_bounds'][::8]:
            s = (mp.mpf(row['cell'])+mp.mpf('.5'))/q['cells']
            r = a+b*s; mm = Mc+Ms*s; jj = mm*r-r**4; omega2 = mm/r**3-4
            for dd in (-D, -D/2, D/2, D):
                for zz, dm in itertools.product((-dj, dj), (-10*D, 10*D)):
                    R = r+dd
                    actual = (jj+zz)/R**3-(mm+dm)/R**2+R
                    approx = -omega2*dd+zz/r**3-dm/r**2
                    check(abs(actual-approx) <= mp.mpf(row['total_remainder_upper']), 'conditional force sample')
    runs = json.loads((OUT/'scientific_summary.json').read_text())
    rng = np.random.default_rng(971)
    final_energy_checks = []
    gx, gw = leggauss(8); nodes, weights = (gx+1)/2, gw/2
    for q in runs:
        name = q['name']; z = np.load(OUT/(name+'_final.npz'))
        r, v, dm, s = z['radii'], z['velocities'], z['segment_masses'], z['s'][:, None]
        ts = np.genfromtxt(OUT/(name+'_timeseries.csv'), delimiter=',', names=True)
        check(not q['certificate'] and q['horizon'] == 2.4, 'numerical scope')
        check(np.isfinite(r).all() and np.isfinite(v).all(), 'finite final states')
        check(abs(dm.sum()-.5) < 1e-14, 'total mass')
        check(abs(float(ts['radius_error'].max())-q['max_radius_error']) < 1e-15, 'saved global maximum')
        check(abs(float(ts['interior_radius_error'].max())-q['max_interior_radius_error']) < 1e-15, 'saved bulk maximum')
        lo, hi = np.minimum(r[:-1], r[1:]), np.maximum(r[:-1], r[1:])
        query = rng.uniform(r.min()-.001, r.max()+.001, 53)
        direct = np.array([np.sum(dm*np.clip((x-lo)/(hi-lo), 0, 1)) for x in query])
        sweep, prof = sheet_mass(r, dm, query, return_profile=True)
        check(abs(direct-sweep).max() < 2e-11, 'independent folded segment CDF '+name)
        # Different energy identity: self energy = -M²/(2Rmax)-1/2 int F²/r² dr.
        xx, A, F = prof['radii'], prof['radial_density'], prof['cumulative_mass'][:-1]
        h = np.diff(xx)
        energy = -.5*.5**2/xx[-1]
        for x, wgt in zip(nodes, weights):
            xq = xx[:-1]+x*h
            energy -= .5*np.sum(wgt*h*(F+A*x*h)**2/xq**2)
            rq, vq, sq = r[:-1]*(1-x)+r[1:]*x, v[:-1]*(1-x)+v[1:]*x, s[:-1]*(1-x)+s[1:]*x
            rbase = .35+.1*sq
            jj = (.5+.5*sq)*rbase-rbase**4+z['zeta'][None, :]
            energy += np.sum(wgt*dm*(vq*vq/2+jj/(2*rq*rq)-.5/rq-rq*rq/2))
        difference = abs(energy-ts['energy'][-1])
        check(difference < 2e-11, 'independent energy identity '+name)
        final_energy_checks.append(dict(name=name, absolute_difference=float(difference)))
    reference = json.loads((OUT/'rank_reference_runs.json').read_text())+[json.loads((OUT/'rank_refinement.json').read_text())]
    for q in reference:
        name = q['name']
        z, r = (np.load(OUT/(prefix+name+'_final.npz')) for prefix in ('', 'reference_'))
        check(abs(float(abs(z['radii']-r['radii']).max())-q['final_radius_error']) < 1e-16, 'paired reference error '+name)
        ts = np.genfromtxt(OUT/('reference_'+name+'_timeseries.csv'), delimiter=',', names=True)
        check(float(ts['crossing_energy'].min()) > -2e-16, 'nonnegative crossing potential up to rounding '+name)
        check(abs(float(abs(ts['energy_drift']).max())-q['max_reference_energy_drift']) < 1e-18, 'reference energy drift '+name)
    repeat = json.loads((OUT/'reproduction_receipt.json').read_text())
    for q in repeat['checks']:
        check(q['csv_byte_identical'] and q['arrays_bit_identical'], 'repeat status')
        check(hashlib.sha256((OUT/(q['name']+'_timeseries.csv')).read_bytes()).hexdigest() == q['csv_sha256'], 'repeat target hash')
    result = dict(passed=True, checks=checks, high_precision_decimal_digits=80,
        independent_final_energy_checks=final_energy_checks,
        continuum_evolution_certified=False,
        scope='Artifact integrity, exact identities and independent numerical challenges; not external review or a continuum source proof.')
    (OUT/'audit.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
