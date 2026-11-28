"""Independent high-precision quadrature and stored-result audit."""
from pathlib import Path
import hashlib
import json
import time
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'results/periodic_escape'


def main():
    start = time.perf_counter()
    mp.mp.dps = 55
    checks = []
    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        checks.append(name)
    point = json.loads((OUT/'point_128.json').read_text())['values']
    def enclosed(name, value, table=point):
        check(name, mp.mpf(table[name]['lower']) <= value <= mp.mpf(table[name]['upper']))
    C = mp.mpf(234)/625
    e = -mp.mpf(41581)/30000
    b = mp.mpf(12)/25
    P = lambda r: r**4+2*e*r*r+2*r-C
    a = mp.findroot(P, (mp.mpf('.34'), mp.mpf('.36')))
    c = mp.findroot(P, (mp.mpf('1.14'), mp.mpf('1.15')))
    d = mp.findroot(P, (mp.mpf('-1.98'), mp.mpf('-1.96')))
    R = lambda phi: a+(b-a)*mp.sin(phi)**2
    U = lambda phi: (b-a)*mp.sin(phi)*mp.cos(phi)*mp.sqrt((c-R(phi))*(R(phi)-d))/R(phi)
    t = lambda phi: mp.quad(lambda z: 2*R(z)/mp.sqrt((c-R(z))*(R(z)-d)), [0, phi])
    theta = lambda phi: mp.quad(lambda z: 2*mp.sqrt(C)/(R(z)*mp.sqrt((c-R(z))*(R(z)-d))), [0, phi])
    r0 = mp.mpf(3)/5; v0 = -mp.mpf(1)/10; J = mp.mpf(1)/10
    V = lambda r: J/(2*r*r)-1/r-r*r/2
    E = v0*v0/2+V(r0)
    exterior_time = lambda r: mp.quad(lambda z: 1/mp.sqrt(2*(E-V(z))), [r, r0])
    pi = mp.findroot(lambda phi: t(phi)-exterior_time(R(phi)), (.7, .75))
    ri, ui = R(pi), U(pi)
    vi = -mp.sqrt(2*(E-V(ri)))
    p = ri*(vi-ui)/mp.sqrt(C)
    angle = mp.atan2(-2*p, p*p+J/C-1)
    po = mp.findroot(lambda phi: theta(phi)-theta(pi)-angle, (1.4, 1.5))
    ro, uo = R(po), U(po)
    vo = uo-mp.sqrt(C)*p/ro
    Eout = vo*vo/2+V(ro)
    saddle = mp.findroot(lambda r: r**4-r+J, (.95, 1))
    barrier = V(saddle)
    computed = dict(source_min=a, source_max=b, source_period=2*t(mp.pi/2),
        initial_energy=E, outer_barrier=barrier, initial_gap=barrier-E,
        entry_phi=pi, entry_time=t(pi), entry_radius=ri, entry_source_speed=ui,
        entry_tracer_speed=vi, normalized_entry_radial=p, interior_angle=angle,
        exit_phi=po, exit_time=t(po), exit_radius=ro, exit_source_speed=uo,
        exit_tracer_speed=vo, exit_energy=Eout, escape_gap=Eout-barrier,
        energy_gain=Eout-E)
    for name, value in computed.items():
        enclosed(name, value)
    theta_in = theta(pi)
    def work_integrand(phi):
        angle = theta(phi)-theta_in
        x2 = mp.cos(angle)**2+2*p*mp.cos(angle)*mp.sin(angle)+(p*p+J/C)*mp.sin(angle)**2
        dR = 2*(b-a)*mp.sin(phi)*mp.cos(phi)
        return 3/(2*R(phi)**2)*(1-x2)*dR
    direct_work = mp.quad(work_integrand, [pi, (pi+po)/2, po])
    check('direct interior work equals energy gain', abs(direct_work-(Eout-E)) < mp.mpf('1e-45'))

    small = json.loads((OUT/'small_amplitude_128.json').read_text())['values']
    Rstar = mp.mpf(2)/5
    w = mp.sqrt(Rstar**-3-1); O = mp.sqrt(Rstar**-3-4)
    F = barrier+3/(2*Rstar); D = mp.sqrt(F*F-w*w*J)
    tau = mp.acos((F-w*w*Rstar*Rstar)/D)/(2*w)
    radius2 = lambda z: (F-D*mp.cos(2*w*z))/(w*w)
    A = mp.quad(lambda z: 3/(2*Rstar**2)*(1-radius2(z)/Rstar**2)*O*mp.cos(O*z), [-tau, 0, tau])
    enclosed('coefficient', A, small)
    check('positive integrand phase span', 0 < O*tau < mp.pi/2)
    check('analytic frequency ordering', 0 < O < w)

    controls = json.loads((OUT/'numerical_controls.json').read_text())
    for case in controls['controls']:
        x = case['first_exit']
        check(case['name']+' exit time', abs(x['time']-float(t(po))) < 3e-9)
        check(case['name']+' exit energy', abs(x['energy']-float(Eout)) < 3e-9)
    box = json.loads((OUT/'box_4096.json').read_text())
    check('whole box certified', box['certified'])
    for i, case in enumerate(controls['box_samples']):
        check(f'box sample {i} escapes', case['escape_time'] is not None)
        for field, key in [('time', 'exit_time'), ('radius', 'exit_radius'),
                           ('energy', 'exit_energy'), ('tracer_speed', 'exit_tracer_speed')]:
            value = case['first_exit'][field]
            check(f'box sample {i} {key}', box['values'][key]['lower'] < value < box['values'][key]['upper'])
    for i, case in enumerate(controls['frozen_controls']):
        check(f'frozen control {i}', case['escape_time'] is None and case['max_radius'] < float(saddle))
    for i, case in enumerate(controls['small_amplitude']):
        check(f'small case {i} work sign', case['phase_sign']*case['first_pass_gain'] > 0)
        check(f'small case {i} finite second-order residual', abs(case['residual_over_epsilon_squared']) < 21)
        check(f'small case {i} exit gap sign', case['phase_sign']*case['first_exit_gap'] > 0)
    for name in ('coarse_box', 'wide_box'):
        check(name+' fails closed', not json.loads((OUT/(name+'.json')).read_text())['certified'])
    for name in ('proof_receipt', 'numerical_receipt'):
        receipt = json.loads((OUT/(name+'.json')).read_text())
        for section in ('input_sha256', 'output_sha256'):
            for path, digest in receipt[section].items():
                check(path+' hash', hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest)
    result = dict(passed=True, check_count=len(checks), checks=checks,
        direct_work=str(direct_work), first_order_coefficient=str(A),
        elapsed_seconds=time.perf_counter()-start,
        audit_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'audit.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'checks'}, indent=2))


if __name__ == '__main__':
    main()
