"""Finite-time transport enclosure for velocity-broadened spherical shells.

The warm source is self-consistent and may be multistream. Bounds use the
ordered cold reference, not fixed enclosed mass on warm trajectories.
See docs/warm_shell_enclosure.md for hypotheses and the existence argument.
"""
import numpy as np
from .cold_shells import ShellModel, _arb_helpers, _shell_cell, _error, shell_fields


def _short_p(cell, model, s, t):
    """Integrate the sensitivity norm using y(0)=0; tighten short times."""
    arb, _, low, high = _arb_helpers()
    z = {k: arb(v) for k, v in vars(model).items()}
    b, ms, a = z['width'], z['shell_mass'], z['alpha']
    r0, m, j, D = (cell[k] for k in ('r0', 'm', 'j', 'displacement'))
    r = (r0-cell['energy_tube']).union(r0+cell['energy_tube'])
    jp = ms*r0+m*b-4*a*r0**3*b
    frr = 12*j/r**5-6*m/r**4
    frrr = -60*j/r**6+24*m/r**5
    hprime = b*frr-3*jp/r**4+2*ms/r**3
    hp0 = -ms/r0**3+3*m*b/r0**4
    hsecond = b*frrr+12*jp/r**5-6*ms/r**4
    H = high(D*min(high(abs(hprime)), high(abs(hp0)+abs(hsecond)*D)))
    mu = high(high(abs(frr))*D/(2*cell['wl']))
    U = high(abs(2*arb.pi()*z['kick']*(2*arb.pi()*s).cos()))
    if mu == 0:
        phi, psi = t, t*t/2
    else:
        phi = (mu*t).expm1()/mu
        psi = (phi-t)/mu
    error = high(U*phi+H*psi)
    return max(cell['p_lower'], low(b-error))


def _transport(K, C, dv, t):
    w = K.sqrt()
    return (dv*(w*t).sinh()/w+C*((w*t).cosh()-1)/K,
            dv*(w*t).cosh()+C*(w*t).sinh()/w)


def validate_warm_source(model=ShellModel(kick='.015'), horizon='.5',
                         radial_width='.001', angular_width='.0001',
                         tube='.02', s_cells=128, time_cells=128,
                         precision=128, integrate_work=True):
    """Arb check for uniform independent velocity/angular waterbags.

    Widths bound eta in v_r=u+eta and zeta in J=j+zeta; J is squared
    specific angular momentum. Both positive widths give an ordinary
    (bounded, discontinuous) phase-space density for the outer component.
    Failure returns no work certificate. Inputs are decimal strings.
    """
    from flint import ctx
    arb, _, low, high = _arb_helpers()
    if s_cells < 1 or time_cells < 1:
        raise ValueError('positive cell counts required')
    old = ctx.prec; ctx.prec = precision
    try:
        T, dv, dj, h = map(arb, (horizon, radial_width, angular_width, tube))
        z = {k: arb(v) for k, v in vars(model).items()}
        mc, ms, a = z['core_mass'], z['shell_mass'], z['alpha']
        core_C = mc*z['core_radius']-a*z['core_radius']**4
        if not (T > 0 and dv >= 0 and dj >= 0 and h > 0
                and z['width'] > 0 and mc > 0 and ms > 0 and a >= 0
                and z['core_radius'] > 0 and z['inner'] > z['core_radius']
                and core_C > 0):
            raise ValueError('invalid horizon, widths, annulus or core')
        result = dict(model=vars(model), horizon=str(horizon),
            radial_width=str(radial_width), angular_width=str(angular_width),
            transport_tube=str(tube), s_cells=s_cells, time_cells=time_cells,
            precision_bits=precision, certified_source=False,
            outer_absolutely_continuous=bool(dv > 0 and dj > 0),
            scope='Finite-time spherical waterbag; warm streams may cross. Not C-infinity or all-future.')
        if (dv == 0) != (dj == 0):
            return result | dict(reason='partly_singular_velocity_family_not_supported')
        cells = []
        for i in range(s_cells):
            sl, sh = arb(i)/s_cells, arb(i+1)/s_cells
            c = _shell_cell(model, sl, sh, T, 2)
            if not c['valid']:
                return result | dict(reason='cold_energy_or_stability_not_verified')
            c['p_lower'] = _short_p(c, model, sl.union(sh), T)
            cells.append(c)
        pmin = min(c['p_lower'] for c in cells)
        result['cold_p_lower'] = float(pmin)
        if not pmin > 0:
            return result | dict(reason='cold_order_not_verified')
        # Ordered reference edges remain fixed; global cold support is [a,a+b].
        rmin = low(z['inner']-h)
        rmax = high(z['inner']+z['width']+h)
        if not rmin > z['core_radius']:
            return result | dict(reason='core_gap_not_verified')
        if not min(low(c['j']-dj) for c in cells) > 0:
            return result | dict(reason='positive_angular_momentum_not_verified')
        K0 = arb(0); stiffness = None
        for c in cells:
            # Segment between true cold/warm positions, conditional on |dr|<h.
            rr = (c['r0']-c['displacement']-h).union(c['r0']+c['displacement']+h)
            rr = max(low(rr), rmin).union(min(high(rr), rmax))
            fr = -3*c['j']/rr**4+2*c['m']/rr**3+a
            # Preserve cancellation at r0 when the direct interval is wider.
            frr = 12*c['j']/rr**5-6*c['m']/rr**4
            dev = c['displacement']+h
            bound = min(high(abs(fr)), high(c['w2']+abs(frr)*dev))
            K0 = max(K0, bound)
            k = max(low(-fr), low(c['w2']-abs(frr)*dev))
            stiffness = k if stiffness is None else min(stiffness, k)
        Lm = high(ms/pmin)
        K = high(K0+2*Lm/rmin**2); C = high(dj/rmin**3)
        er, ev = _transport(K, C, dv, T); er, ev = high(er), high(ev)
        result.update(force_position_coefficient=float(K), force_angular_term=float(C),
            cold_mass_lipschitz=float(Lm), radius_error_upper=float(er),
            velocity_error_upper=float(ev), annulus_lower=float(rmin),
            annulus_upper=float(rmax), radial_stiffness_lower=float(stiffness))
        if not er < h:
            return result | dict(reason='warm_transport_tube_not_verified')
        result.update(certified_source=True, reason='strict_warm_transport_tube',
                      support_lower=float(low(z['inner']-er)),
                      support_upper=float(high(z['inner']+z['width']+er)))
        if not integrate_work:
            return result
        gross = arb(0)
        for c in cells:
            for k in range(time_cells):
                t0, t1 = T*k/time_cells, T*(k+1)/time_cells
                phase = c['w']*t0.union(t1)
                coeff = c['frr0']*c['u']**2/(12*c['w2']**2)
                x = c['u']/c['w']*phase.sin()+coeff*(3-4*phase.cos()+(2*phase).cos())
                v = c['u']*phase.cos()+coeff*c['w']*(4*phase.sin()-2*(2*phase).sin())
                ecv = high(_error(c, t1)); ecr = high(ecv/c['wl'])
                ewr, ewv = _transport(K, C, dv, t1)
                ewr, ewv = high(ewr), high(ewv)
                cold_r = max(low(c['r0']+x-ecr), low(c['r0']-c['displacement']), z['inner'])
                cold_v = min(high(v+ecv), c['umax'])
                lo = max(low(cold_r-ewr), rmin)
                gross += max(arb(0), high(cold_v+ewv))/lo**2
        transport_work = high(ms*T*gross/(s_cells*time_cells))
        result['gross_transport_work_upper'] = float(transport_work)
        best = transport_work
        if stiffness > 0:
            # Pair-energy crossing penalty >=0. Uniform independent widths
            # have E eta^2=dv^2/3, E zeta^2=dj^2/3 and zero means.
            excitation = ms*(z['kick']**2/4+dv**2/6)
            kinetic_cap = high(excitation+ms*dj**2/(6*stiffness*rmin**6))
            energy_work = high(T/rmin**2*(2*ms*kinetic_cap).sqrt())
            result.update(radial_kinetic_upper=float(kinetic_cap),
                          gross_energy_work_upper=float(energy_work))
            best = min(best, energy_work)
        result.update(work_lower=0., work_upper=float(best),
            work_upper_ball=best.str(35),
            work_method='minimum of proved gross-current bounds; true net work has lower bound zero',
            work_rectangles=s_cells*time_cells)
        return result
    finally:
        ctx.prec = old


def ranked_mass(radii, weights, core_mass):
    """Midpoint self-force for spherical quadrature shells; ties symmetric."""
    radii, weights = np.asarray(radii), np.asarray(weights)
    order = np.argsort(radii, kind='stable')
    sr, sw = radii[order], weights[order]
    starts = np.r_[0, np.flatnonzero(np.diff(sr) != 0)+1]
    group_mass = np.add.reduceat(sw, starts)
    values = core_mass+np.cumsum(group_mass)-group_mass/2
    ends = np.r_[starts[1:], len(sr)]
    out = np.empty_like(radii)
    out[order] = np.repeat(values, ends-starts)
    return out


def pair_energy(r, v, j, weights, model=ShellModel(kick='.015')):
    """Exact finite spherical-shell Hamiltonian, including half self-energy."""
    z = model.numbers()
    mass = ranked_mass(r, weights, z['core_mass'])
    return np.sum(weights*(v*v/2+j/(2*r*r)-mass/r-z['alpha']*r*r/2))
