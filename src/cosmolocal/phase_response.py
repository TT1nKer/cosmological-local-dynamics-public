"""Signed bulk modes and the sharp-edge obstruction to a uniform expansion."""
import numpy as np
from .cold_shells import ShellModel, _arb_helpers


def uniform_shift_cdf(radius, inner=.35, width=.1, mass=.5, shift=.001):
    """CDF of r = uniform[inner,inner+width] + uniform[-shift,shift]."""
    if not (width > 0 and shift > 0 and mass >= 0):
        raise ValueError('positive widths and nonnegative mass required')
    x = np.asarray(radius, dtype=float)-inner
    plus = lambda q: np.maximum(q, 0.)**2
    return mass/(4*width*shift)*(plus(x+shift)-plus(x-shift)
                               -plus(x-width+shift)+plus(x-width-shift))


def validate_bulk_reference(model=ShellModel(kick='.015'), radial_width='.005',
                            angular_width='.0005', cells=256, precision=128):
    """All-time amplitude bounds for the explicitly defined linear reference.

    This is not a bound for the nonlinear source, especially at its edges.
    Deliberately returns certified_source=False to prevent downstream misuse.
    """
    from flint import ctx
    arb, _, low, high = _arb_helpers()
    if not (isinstance(cells, int) and cells >= 1 and precision >= 64):
        raise ValueError('positive cells and precision >=64 required')
    old = ctx.prec
    ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in vars(model).items()}
        dv, dj = arb(radial_width), arb(angular_width)
        if not (z['inner'] > 0 and z['width'] > 0 and z['core_mass'] > 0
                and z['shell_mass'] > 0 and dv >= 0 and dj >= 0):
            raise ValueError('invalid model or widths')
        slope = z['shell_mass']/z['width']
        rows = []
        for i in range(cells):
            s = (arb(i)/cells).union(arb(i+1)/cells)
            r = z['inner']+z['width']*s
            m = z['core_mass']+z['shell_mass']*s
            wc2 = m/r**3-4*z['alpha']
            ws2 = wc2+slope/r**2
            if not (wc2 > 0 and ws2 > 0):
                raise ValueError('positive reference frequencies not verified')
            u = z['kick']*(2*arb.pi()*s).sin()
            amplitude = abs(u)/wc2.sqrt()+dv/ws2.sqrt()+2*dj/(r**3*ws2)
            speed = abs(u)+dv+dj/(r**3*ws2.sqrt())
            rows.append(dict(cell=i, coherent_frequency_lower=float(low(wc2.sqrt())),
                coherent_frequency_upper=float(high(wc2.sqrt())),
                relative_frequency_lower=float(low(ws2.sqrt())),
                relative_frequency_upper=float(high(ws2.sqrt())),
                radius_displacement_upper=float(high(amplitude)), velocity_upper=float(high(speed))))
        return dict(certified_linear_reference=True, certified_source=False,
            reason='Sharp-edge nonlinear remainder is not enclosed.', model=vars(model),
            radial_width=radial_width, angular_width=angular_width,
            cells=cells, precision_bits=precision,
            all_time_reference_displacement_upper=max(q['radius_displacement_upper'] for q in rows),
            all_time_reference_velocity_upper=max(q['velocity_upper'] for q in rows), cell_bounds=rows)
    finally:
        ctx.prec = old


def conditional_rank_force_bound(displacement='.01', angular_width='.0005',
                                 model=ShellModel(kick='.015'), cells=256, precision=128):
    """Pointwise physical minus frozen-rank force bound, conditional on a tube.

    Both forces are evaluated on the SAME configuration, not on the two
    evolved solutions. This supplies neither a trajectory error nor a tube.
    The CDF bracket permits crossings and sharp spatial edges.
    """
    from flint import ctx
    arb, _, low, high = _arb_helpers()
    if not (isinstance(cells, int) and cells > 0 and precision >= 64):
        raise ValueError('positive cells and precision >=64 required')
    old = ctx.prec
    ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in vars(model).items()}
        D, dj = arb(displacement), arb(angular_width)
        if not (D >= 0 and dj >= 0 and z['width'] > 0
                and z['shell_mass'] > 0 and z['core_mass'] > 0
                and z['inner']-D > z['core_radius']):
            raise ValueError('nonnegative widths and a tube outside the core required')
        L = z['shell_mass']/z['width']
        # 2 L D follows from F0(R-D) <= F_R(R) <= F0(R+D),
        # with |R-r0(s)| <= D and F0 globally L-Lipschitz (clipped edges).
        mass_error = 2*L*D
        rows = []
        for i in range(cells):
            s = (arb(i)/cells).union(arb(i+1)/cells)
            r0 = z['inner']+z['width']*s
            m = z['core_mass']+z['shell_mass']*s
            j = m*r0-z['alpha']*r0**4
            R = (r0-D).union(r0+D)
            second = 12*j/R**5-6*m/R**4
            geometry = abs(second)*D**2/2
            angular = 3*dj*D/R**4
            rank = 2*mass_error*D/R**3
            rows.append(dict(cell=i, radius_lower=float(low(R)),
                geometry_remainder_upper=float(high(geometry)),
                angular_remainder_upper=float(high(angular)),
                rank_remainder_upper=float(high(rank)),
                total_remainder_upper=float(high(geometry+angular+rank))))
        return dict(certified_conditional_force_bound=True, certified_source=False,
            scope='Same-configuration acceleration defect conditional on a uniform displacement tube; not a trajectory error.',
            model=vars(model), displacement=displacement, angular_width=angular_width,
            cells=cells, precision_bits=precision,
            force_defect_upper=max(q['total_remainder_upper'] for q in rows), cell_bounds=rows)
    finally:
        ctx.prec = old


def validate_rank_energy(model=ShellModel(kick='.015'), radial_width='.005',
                         angular_width='.0005', cells=256, precision=128):
    """All-time mass-normalized L2 bounds for energy-conserving rank solutions.

    The convex crossing potential is retained exactly. No L-infinity bound,
    existence theorem, discretization certificate or physical-source bound
    follows from this calculation.
    """
    from flint import ctx
    arb, _, low, high = _arb_helpers()
    if not (isinstance(cells, int) and cells > 0 and precision >= 64):
        raise ValueError('positive cells and precision >=64 required')
    old = ctx.prec
    ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in vars(model).items()}
        dv, dj = arb(radial_width), arb(angular_width)
        if not (dv >= 0 and dj >= 0 and z['inner'] > 0
                and z['width'] > 0 and z['shell_mass'] > 0):
            raise ValueError('positive radii and mass, nonnegative widths required')
        initial, shift = arb(0), arb(0)
        lower_coefficients = []
        for i in range(cells):
            s = (arb(i)/cells).union(arb(i+1)/cells)
            r = z['inner']+z['width']*s
            wc2 = (z['core_mass']+z['shell_mass']*s)/r**3-4*z['alpha']
            if not wc2 > 0:
                raise ValueError('positive quadratic energy not verified')
            u = z['kick']*(2*arb.pi()*s).sin()
            initial += z['shell_mass']*r*r*(u*u+dv*dv/3)/(2*cells)
            shift += z['shell_mass']*dj*dj/(6*r**4*wc2*cells)
            lower_coefficients.append(low(r*r*wc2))
        E, C, k = high(initial), high(shift), min(lower_coefficients)
        cap = E+C
        rms_r = ((2*cap).sqrt()+(2*C).sqrt())/(k*z['shell_mass']).sqrt()
        rms_v = (2*cap/(z['inner']**2*z['shell_mass'])).sqrt()
        return dict(certified_reference_energy_bound=True, certified_source=False,
            scope='Mass-normalized L2 bounds for sufficiently regular energy-conserving full-rank reference solutions; not L-infinity or physical-source bounds.',
            model=vars(model), radial_width=radial_width, angular_width=angular_width,
            cells=cells, precision_bits=precision, initial_energy_upper=float(E),
            forcing_square_shift_upper=float(C), quadratic_coefficient_lower=float(k),
            reference_rms_displacement_upper=float(high(rms_r)),
            reference_rms_velocity_upper=float(high(rms_v)))
    finally:
        ctx.prec = old
