"""Close a physical warm-source annulus by energy and first-exit barriers.

No cold ordering, numerical orbit or uniform reference-error input is used.
All statements are finite-time and specific to the existing spherical model.
"""
from .cold_shells import ShellModel, _arb_helpers


def validate_energy_source(model=ShellModel(kick='.015'), horizon='2.4',
        radial_width='.005', angular_width='.0005', inner_boundary='.25',
        outer_boundary='.75', s_cells=1024, q_cells=1024, precision=128):
    """Certify every outer characteristic remains between two fixed radii.

    Until a first exit, the pair-energy identity bounds a weighted inverse-
    radius displacement norm Q and kinetic energy jointly. This bounds
    both signed current budgets; strict barriers rule out that first exit.
    See docs/energy_bootstrap.md for the continuation and circularity audit.
    """
    from flint import ctx
    arb, _, low, high = _arb_helpers()
    if not (isinstance(s_cells, int) and isinstance(q_cells, int)
            and 1 <= s_cells <= 2**18 and 1 <= q_cells <= 2**18 and precision >= 64):
        raise ValueError('positive cell counts and precision >=64 required')
    previous = ctx.prec
    ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in vars(model).items()}
        T, dv, dj, A, B = map(arb, (horizon, radial_width, angular_width,
                                   inner_boundary, outer_boundary))
        mc, ms, a, b, alpha = (z[k] for k in ('core_mass', 'shell_mass', 'inner', 'width', 'alpha'))
        c = a+b
        if not (T > 0 and dv > 0 and dj > 0 and mc > 0 and ms > 0 and b > 0
                and alpha >= 0 and z['core_radius'] > 0
                and z['core_radius'] < A and A < a and c < B
                and mc*z['core_radius']-alpha*z['core_radius']**4 > 0):
            raise ValueError('positive warm widths, a valid core and strict outer annulus required')
        result = dict(model=vars(model), horizon=str(horizon), radial_width=str(radial_width),
            angular_width=str(angular_width), inner_boundary=str(inner_boundary),
            outer_boundary=str(outer_boundary), s_cells=s_cells, q_cells=q_cells,
            precision_bits=precision, certified_source=False,
            scope='Finite-time physical warm continuum; radial stream folds permitted. No numerical reference enters the certificate.')
        excitation = high(ms*(z['kick']**2/4+dv**2/6))
        I4 = high(ms/(3*b)*(a**-3-c**-3))
        L = ms/b
        phiA = -mc/A-L*(c/a).log()
        phiB = -(mc+ms)/B
        sums = {name: arb(0) for name in ('D2', 'A1sq', 'A3sq')}
        A2, minimum_C = arb(0), None
        gap_in, gap_out = None, None
        s_rows = []
        for i in range(s_cells):
            s = (arb(i)/s_cells).union(arb(i+1)/s_cells)
            r = a+b*s
            m = mc+ms*s
            j = m*r-alpha*r**4
            C = m/r-alpha*(B+r)**2-dj/r**2
            if not (C > 0 and j-dj > 0):
                return result | dict(reason='positive_energy_coefficient_not_verified', failed_label_cell=i)
            integrands = dict(D2=dj**2/(3*r**4*C), A1sq=1/(r**8*C), A3sq=1/(r**2*C))
            for key in sums:
                sums[key] += ms*integrands[key]/s_cells
            xmin = 1-r/A
            quadratic = high((6-4*xmin+xmin**2)/(r**4*C))
            A2 = max(A2, quadratic)
            cl = low(C)
            minimum_C = cl if minimum_C is None else min(minimum_C, cl)
            phi = -(mc+ms)/c-L*(c/r).log()-(mc-L*a)*(1/r-1/c)
            vmax = abs(z['kick']*(2*arb.pi()*s).sin())+dv
            initial_in = vmax**2/2+(j-dj)/2*(r**-2-A**-2)+phi-phiA+alpha*(A*A-r*r)/2
            initial_out = vmax**2/2+(j+dj)/2*(r**-2-B**-2)+phi-phiB+alpha*(B*B-r*r)/2
            gi, go = low(-initial_in), low(-initial_out)
            gap_in = gi if gap_in is None else min(gap_in, gi)
            gap_out = go if gap_out is None else min(gap_out, go)
            s_rows.append(dict(cell=i, coefficient_lower=float(cl),
                D2_integrand_upper=float(high(integrands['D2'])),
                A1sq_integrand_upper=float(high(integrands['A1sq'])),
                A3sq_integrand_upper=float(high(integrands['A3sq'])),
                A2_upper=float(quadratic), inward_initial_gap_lower=float(gi),
                outward_initial_gap_lower=float(go)))
        D = high(sums['D2'].sqrt())
        A1, A3 = high(sums['A1sq'].sqrt()), high(sums['A3sq'].sqrt())
        Qmax = high(D+(D*D+2*excitation).sqrt())
        rate, q_rows = arb(0), []
        # No floating maximizer is trusted: cover the entire feasible norm interval.
        for i in range(q_cells):
            q = (Qmax*i/q_cells).union(Qmax*(i+1)/q_cells)
            kinetic = max(arb(0), high(excitation+D*q-q*q/2))
            moment4 = high(I4+4*A1*q+A2*q*q)
            cell_rate = high((2*kinetic*moment4).sqrt())
            rate = max(rate, cell_rate)
            q_rows.append(dict(cell=i, q_lower=float(low(q)), q_upper=float(high(q)),
                kinetic_upper=float(kinetic), inverse_fourth_moment_upper=float(moment4),
                absolute_current_rate_upper=float(cell_rate)))
        moment = high(A3*Qmax)
        work = high((T*rate+moment)/2)
        margin_in, margin_out = low(gap_in-work), low(gap_out-work)
        cap = low((2*min(gap_in, gap_out)-moment)/rate)
        success = bool(margin_in > 0 and margin_out > 0)
        # Until the first exit this force bound gives full velocity continuation.
        Jmax = high((mc+ms)*c+dj)  # j=m*r0-alpha*r0^4 <= (mc+ms)*c
        acceleration = high(Jmax/A**3+(mc+ms)/A**2+alpha*B)
        velocity = high(abs(z['kick'])+dv+T*acceleration)
        result.update(certified_source=success,
            reason='strict_two_boundary_energy_bootstrap' if success else 'first_exit_margin_not_positive',
            excitation_upper=float(excitation), inverse_fourth_initial_upper=float(I4),
            coefficient_lower=float(minimum_C), angular_linear_norm_upper=float(D),
            moment_linear_coefficient_upper=float(A1), moment_quadratic_coefficient_upper=float(A2),
            inverse_radius_functional_norm_upper=float(A3), weighted_displacement_norm_upper=float(Qmax),
            absolute_current_rate_upper=float(rate), inverse_radius_change_upper=float(moment),
            candidate_work_upper=float(work), inward_initial_gap_lower=float(gap_in),
            outward_initial_gap_lower=float(gap_out), inward_margin_lower=float(margin_in),
            outward_margin_lower=float(margin_out), strict_horizon_cap_lower=float(cap),
            radial_kinetic_upper=float(high(excitation+D*D/2)),
            label_cell_bounds=s_rows, norm_cell_bounds=q_rows)
        if success:
            result.update(support_lower=float(low(A)), support_upper=float(high(B)),
                velocity_upper=float(velocity), work_lower=0., work_upper=float(work),
                work_upper_ball=work.str(35),
                work_method='Joint kinetic/inverse-radius energy bound, positive and negative gross current, first-exit closure.')
        return result
    finally:
        ctx.prec = previous
