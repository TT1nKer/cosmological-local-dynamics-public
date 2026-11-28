"""Validated one-pass scattering by a bounded, exact Kurth source.

No time-stepping trajectory is used by the certificate. Source phase and
exterior flight times are quadratures; interior motion is an exact rotation.
See docs/periodic_escape.md for the first-contact and no-recapture arguments.
"""
from fractions import Fraction
import math


def interval_data(x):
    """Outward rounded binary64 display bounds, plus the Arb display ball."""
    return dict(lower=math.nextafter(float(x.lower()), -math.inf),
                upper=math.nextafter(float(x.upper()), math.inf), ball=str(x))


def sign_root(fun, lo, hi, steps=100):
    """Sign bracket, for a separately established unique real root."""
    from flint import arb
    lo, hi = Fraction(lo), Fraction(hi)
    exact = lambda x: arb(x.numerator)/x.denominator
    left = fun(exact(lo))
    right = fun(exact(hi))
    if not ((left < 0 and right > 0) or (left > 0 and right < 0)):
        raise ValueError('root endpoints do not have definite opposite signs')
    positive = left > 0
    for _ in range(steps):
        mid = (lo+hi)/2
        value = fun(exact(mid))
        if not (value > 0 or value < 0):
            raise ArithmeticError('root sign unresolved; increase precision')
        if (value > 0) == positive:
            lo = mid
        else:
            hi = mid
    return exact(lo).union(exact(hi))


class KurthPhase:
    """Fixed M=alpha=1, C=234/625, scale energy -41581/30000."""
    def __init__(self):
        from flint import arb
        self.C = arb(234)/625
        self.energy = -arb(41581)/30000
        self.b = arb(12)/25
        p = lambda r: r**4+2*self.energy*r*r+2*r-self.C
        # Four disjoint real-root brackets exhaust the quartic degree.
        self.a = sign_root(p, '.3457', '.3458')
        self.c = sign_root(p, '1.144', '1.146')
        self.d = sign_root(p, '-1.971', '-1.970')
        assert p(self.b).contains(0)
        self.max_speed = (arb(719)/15000).sqrt()

    def radius(self, phi):
        return self.a+(self.b-self.a)*phi.sin()**2

    def speed(self, phi):
        r = self.radius(phi)
        return ((self.b-self.a)*phi.sin()*phi.cos()
                *((self.c-r)*(r-self.d)).sqrt()/r)

    @staticmethod
    def integral(fun, lo, hi):
        from flint import acb, arb
        z = acb.integral(fun, lo, hi, abs_tol=arb('1e-25'),
                         rel_tol=arb('1e-25'))
        if not (z.real.is_finite() and z.imag.contains(0)):
            raise ArithmeticError('validated quadrature failed')
        return z.real

    def time(self, phi):
        def f(x, analytic):
            r = self.radius(x)
            return 2*r/((self.c-r)*(r-self.d)).sqrt(analytic=analytic)
        return self.integral(f, 0, phi)

    def angle(self, phi):
        def f(x, analytic):
            r = self.radius(x)
            return 2*self.C.sqrt()/(r*((self.c-r)*(r-self.d)).sqrt(analytic=analytic))
        return self.integral(f, 0, phi)

    def monotone_range(self, fun, phi):
        # time and harmonic angle strictly increase. Evaluate at the actual
        # Arb endpoints; no midpoint substitution for uncertain arguments.
        return fun(phi.lower()).union(fun(phi.upper()))


def riemann_unit(fun, cells):
    """Whole-cell real interval quadrature, including parameter uncertainty."""
    from flint import arb
    total = arb(0)
    for i in range(cells):
        u = (arb(i)/cells).union(arb(i+1)/cells)
        total += fun(u)/cells
    if not total.is_finite():
        raise ArithmeticError('nonfinite interval integrand')
    return total


def monotone_zero_bracket(fun, lo, hi, steps=14):
    """Bracket every root of a strictly increasing parameterized function.

    Independently find an endpoint where every function is negative and an
    endpoint where every function is positive. Indeterminate signs are never
    interpreted as signs or discarded parameters.
    """
    from flint import arb
    lo, hi = arb(lo), arb(hi)
    if not (fun(lo) < 0 and fun(hi) > 0):
        raise ArithmeticError('uniform root bracket unavailable')
    left, trial = lo, hi
    for _ in range(steps):
        mid = (left+trial)/2
        if fun(mid) < 0:
            left = mid
        else:
            trial = mid
    trial, right = lo, hi
    for _ in range(steps):
        mid = (trial+right)/2
        if fun(mid) > 0:
            right = mid
        else:
            trial = mid
    assert fun(left) < 0 and fun(right) > 0
    return left.union(right)


def certify_scattering(r_interval=('.6', '.6'), v_interval=('-.1', '-.1'),
                       j_interval=('.1', '.1'), cells=4096, precision=128,
                       point_quadrature=False):
    """Certify ALL initial states in an input box, or return a failed bound.

    The source starts at its lower turning point. A passing certificate
    includes frozen-potential confinement and escape in the evolving source.
    Parameter boxes use independent real interval quadrature. The optional
    point path uses Arb analytic quadrature only for singleton inputs.
    """
    from flint import arb, ctx
    if precision < 128 or not isinstance(cells, int) or cells < 1:
        raise ValueError('precision >=128 and positive integer cells required')
    previous = ctx.prec
    ctx.prec = precision
    try:
        bounds = (r_interval, v_interval, j_interval)
        if any(len(b) != 2 or Fraction(b[0]) > Fraction(b[1]) for b in bounds):
            raise ValueError('ordered decimal/rational endpoints required')
        if point_quadrature and any(Fraction(b[0]) != Fraction(b[1]) for b in bounds):
            raise ValueError('analytic point mode requires singleton inputs')
        r0, v0, J = [arb(b[0]).union(arb(b[1])) for b in bounds]
        if not (r0 > arb('.48') and r0 < arb('.8') and v0 < 0
                and J > 0 and J < arb('.2')):
            raise ValueError('outside-source inward launch in the supported range required')
        source = KurthPhase()
        V = lambda r: J/(2*r*r)-1/r-r*r/2
        E = v0*v0/2+V(r0)
        saddles = [sign_root(lambda r: r**4-r+arb(j), '.9', '1')
                   for j in j_interval]
        # d V_J(r_s(J))/dJ = 1/(2 r_s(J)^2)>0.
        barrier_endpoints = [arb(j)/(2*r*r)-1/r-r*r/2
                             for j, r in zip(j_interval, saddles)]
        barrier = barrier_endpoints[0].union(barrier_endpoints[1])
        if not r0 < min(r.lower() for r in saddles):
            raise ValueError('initial state must lie inside the outer saddle')

        def flight(phi):
            r = source.radius(phi)
            # Factor E - V(x) to preserve cancellation at x=r0 even when
            # initial parameters are intervals.
            def integrand(u, analytic=False):
                x = r0-(r0-r)*u
                W = 1/(r0*x)-J*(r0+x)/(2*r0*r0*x*x)-(r0+x)/2
                return (r0-r)/(v0*v0+2*(r0-r)*u*W).sqrt(analytic=analytic)
            if point_quadrature:
                return source.integral(integrand, 0, 1)
            # arb.sqrt has no analytic keyword, unlike acb.sqrt.
            def real_integrand(u):
                x = r0-(r0-r)*u
                W = 1/(r0*x)-J*(r0+x)/(2*r0*r0*x*x)-(r0+x)/2
                return (r0-r)/(v0*v0+2*(r0-r)*u*W).sqrt()
            return riemann_unit(real_integrand, cells)

        # Check V'>0 throughout the pre-entry exterior segment. This
        # guarantees the inward velocity cannot turn before first contact.
        for i in range(128):
            r = (arb('.34')+(arb('.8')-arb('.34'))*i/128).union(
                arb('.34')+(arb('.8')-arb('.34'))*(i+1)/128)
            if not -J/r**3+1/r**2-r > 0:
                raise ArithmeticError('pre-entry monotonic potential not verified')
        steps = 55 if point_quadrature else 12
        entry_fun = lambda phi: source.time(phi)-flight(phi)
        phi_in = monotone_zero_bracket(entry_fun, '.5', '1.1', steps)
        assert phi_in > 0 and phi_in < arb.pi()/2
        ri, ui = source.radius(phi_in), source.speed(phi_in)
        vi = -(2*(E-V(ri))).sqrt()
        p = ri*(vi-ui)/source.C.sqrt()
        h = p*p+J/source.C
        if not p < 0:
            raise ArithmeticError('inward normalized crossing not verified')
        delta_angle = arb.atan2(-2*p, h-1)
        target = source.monotone_range(source.angle, phi_in)+delta_angle
        phi_out = monotone_zero_bracket(lambda phi: source.angle(phi)-target,
                                        '1.1', '1.8', steps)
        ro, uo = source.radius(phi_out), source.speed(phi_out)
        vo = uo-source.C.sqrt()*p/ro
        Eout = vo*vo/2+V(ro)

        # V is increasing up to b (already checked). Before reaching b,
        # the outgoing tracer speed stays above this lower bound. If it
        # exceeds EVERY source speed, a first recapture is impossible.
        speed_at_b = (2*(Eout-V(source.b))).sqrt()
        quantities = dict(source_min=source.a, source_max=source.b,
            source_period=2*source.time(arb.pi()/2), source_max_speed=source.max_speed,
            initial_energy=E, outer_barrier=barrier, initial_gap=barrier-E,
            entry_phi=phi_in, entry_time=source.monotone_range(source.time, phi_in),
            entry_radius=ri, entry_source_speed=ui, entry_tracer_speed=vi,
            normalized_entry_radial=p, interior_angle=delta_angle,
            exit_phi=phi_out, exit_time=source.monotone_range(source.time, phi_out),
            exit_radius=ro, exit_source_speed=uo, exit_tracer_speed=vo,
            exit_energy=Eout, energy_gain=Eout-E, escape_gap=Eout-barrier,
            no_recapture_gap=speed_at_b-source.max_speed)
        passed = all(quantities[k] > 0 for k in
                     ('initial_gap', 'escape_gap', 'no_recapture_gap', 'exit_tracer_speed'))
        return dict(certified=bool(passed), initial_box=dict(r=list(r_interval),
            v=list(v_interval), j=list(j_interval)), precision_bits=precision,
            quadrature='acb_point' if point_quadrature else 'whole_cell_real_interval',
            cells=cells, values={k: interval_data(v) for k, v in quantities.items()},
            scope='Exact periodic Kurth source, massless tracer; all-future escape and frozen-potential confinement for every initial state in this box.')
    finally:
        ctx.prec = previous


def small_amplitude_coefficient(precision=128):
    """Validated coefficient for an analytic small-amplitude escape argument.

    This computes the first derivative of the finite-pass work at the
    stationary source. It is not a finite-amplitude remainder estimate or
    a chaos/Melnikov theorem. The asymptotic existence proof is in the report.
    """
    from flint import arb, ctx
    previous = ctx.prec
    ctx.prec = precision
    try:
        R, J, r0 = arb(2)/5, arb(1)/10, arb(3)/5
        omega = (R**-3-1).sqrt()
        Omega = (R**-3-4).sqrt()
        saddle = sign_root(lambda r: r**4-r+J, '.9', '1')
        V = lambda r: J/(2*r*r)-1/r-r*r/2
        barrier = V(saddle)
        F = barrier+3/(2*R)
        D = (F*F-omega*omega*J).sqrt()
        tau = ((F-omega*omega*R*R)/D).acos()/(2*omega)
        g0 = 3/(2*R*R)*(1-F/(omega*omega*R*R))
        g1 = 3*D/(2*omega*omega*R**4)
        coefficient = (2*g0*(Omega*tau).sin()+Omega*g1*(
            ((2*omega-Omega)*tau).sin()/(2*omega-Omega)
            +((2*omega+Omega)*tau).sin()/(2*omega+Omega)))
        flight = KurthPhase.integral(
            lambda x, analytic: 1/(2*(barrier-V(x))).sqrt(analytic=analytic), R, r0)
        tp = flight+tau
        assert tau > 0 and Omega*tau < arb.pi()/2 and coefficient > 0
        values = dict(omega=omega, Omega=Omega, saddle=saddle, barrier=barrier,
            interior_half_time=tau, phase_span=Omega*tau, coefficient=coefficient,
            pericentre_time=tp, initial_source_phase=-Omega*tp,
            separatrix_initial_velocity=-(2*(barrier-V(r0))).sqrt(),
            pericentre_radius=((F-D)/(omega*omega)).sqrt())
        return dict(precision_bits=precision,
            values={k: interval_data(x) for k, x in values.items()},
            scope='First-order finite-pass work; the asymptotic existence argument has no explicit epsilon threshold.')
    finally:
        ctx.prec = previous
