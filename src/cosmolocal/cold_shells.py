"""A cold, spherical Vlasov measure before shell crossing.

A stationary finite Kurth core is surrounded by a continuum of rotating
shells. Shell labels carry enclosed mass, not interacting superparticles.
The interval checks establish a finite time of validity of that reduction.
This is not a smooth phase-space distribution or an all-future certificate.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class ShellModel:
    # Decimal strings specify the mathematical model without binary ambiguity.
    core_mass: str = "0.5"
    shell_mass: str = "0.5"
    core_radius: str = "0.2"
    inner: str = "0.35"
    width: str = "0.1"
    alpha: str = "1"
    kick: str = "0.01"

    def numbers(self):
        return {k: float(v) for k, v in vars(self).items()}


def shell_fields(s, model=ShellModel()):
    z = model.numbers()
    r = z['inner'] + z['width']*np.asarray(s)
    m = z['core_mass'] + z['shell_mass']*np.asarray(s)
    j = m*r-z['alpha']*r**4  # squared specific angular momentum
    jp = z['shell_mass']*r+m*z['width']-4*z['alpha']*r**3*z['width']
    omega2 = m/r**3-4*z['alpha']
    u = z['kick']*np.sin(2*np.pi*np.asarray(s))
    up = 2*np.pi*z['kick']*np.cos(2*np.pi*np.asarray(s))
    return r, m, j, jp, omega2, u, up


def shell_solution(s, horizon, model=ShellModel(), rtol=2e-11, atol=2e-13,
                   max_step=.01):
    """Numerical reference only; valid as a source only before crossing."""
    s = np.atleast_1d(s)
    r, m, j, jp, _, u, up = shell_fields(s, model)
    z = model.numbers()
    def rhs(t, y):
        r, v, p, w = y.reshape(4, -1)
        f = j/r**3-m/r**2+z['alpha']*r
        fr = -3*j/r**4+2*m/r**3+z['alpha']
        fs = jp/r**3-z['shell_mass']/r**2
        return np.array([v, f, w, fr*p+fs]).ravel()
    y0 = np.array([r, u, np.full_like(r, z['width']), up]).ravel()
    return solve_ivp(rhs, (0, horizon), y0, method='DOP853', rtol=rtol,
                     atol=atol, max_step=max_step, dense_output=True)


def perturbative_shell(s, t, model=ShellModel(), order=2):
    """First/second order in the initial radial kick; not an exact orbit."""
    r, m, j, _, w2, u, _ = shell_fields(s, model)
    w = np.sqrt(w2)
    phase = w*np.asarray(t)
    x = u/w*np.sin(phase)
    v = u*np.cos(phase)
    if order == 2:
        frr0 = 12*j/r**5-6*m/r**4
        c = frr0*u*u/(12*w2*w2)
        x += c*(3-4*np.cos(phase)+np.cos(2*phase))
        v += c*w*(4*np.sin(phase)-2*np.sin(2*phase))
    elif order != 1:
        raise ValueError('order must be 1 or 2')
    return r+x, v


def initial_depth(radius, boundary, model=ShellModel()):
    """Analytic integral of initial enclosed mass/r^2 (float diagnostic)."""
    z = model.numbers()
    r = np.asarray(radius, dtype=float)
    if np.any(r <= 0) or np.any(r > boundary) or boundary < z['inner']+z['width']:
        raise ValueError('require 0 < r <= b and b outside shells')
    core, a, c = z['core_radius'], z['inner'], z['inner']+z['width']
    mc, ms = z['core_mass'], z['shell_mass']
    k = ms/z['width']; d = mc-k*a
    def shell_integral(lo, hi):
        return k*np.log(hi/lo)+d*(1/lo-1/hi)
    ans = (mc+ms)*(1/np.maximum(r, c)-1/boundary)
    ans += np.where(r < c, shell_integral(np.clip(r, a, c), c), 0)
    ans += np.where(r < a, mc*(1/np.clip(r, core, a)-1/a), 0)
    ans += np.where(r < core, mc/(2*core**3)*(core**2-r**2), 0)
    return ans


def _arb_helpers():
    from flint import arb
    def exact_float(x):
        n, d = float(x).as_integer_ratio()
        return arb(n)/d
    def endpoint(x, upper):
        """An exact binary64 endpoint, checked in Arb to point outward."""
        if x == 0:
            return arb(0)
        f = float(x.upper() if upper else x.lower())
        if not math.isfinite(f):
            raise ArithmeticError('nonfinite interval endpoint')
        direction = math.inf if upper else -math.inf
        f = math.nextafter(f, direction)
        y = exact_float(f)
        while not (y > x if upper else y < x):
            f = math.nextafter(f, direction)
            y = exact_float(f)
        return y
    return arb, exact_float, lambda x: endpoint(x, False), lambda x: endpoint(x, True)


def _shell_cell(model, slo, shi, horizon, order):
    """Enclose continuum parameter cell; ctx precision set by caller."""
    arb, _, low, high = _arb_helpers()
    z = {k: arb(v) for k, v in vars(model).items()}
    s = slo.union(shi)
    b, alpha, ms = z['width'], z['alpha'], z['shell_mass']
    r0 = z['inner']+b*s; m = z['core_mass']+ms*s
    j = m*r0-alpha*r0**4
    jp = ms*r0+m*b-4*alpha*r0**3*b
    w2 = m/r0**3-4*alpha
    if not w2 > 0 or not j > 0:
        return dict(valid=False, reason='circular_orbit_not_verified_stable')
    w = w2.sqrt(); wl = low(w)
    u = z['kick']*(2*arb.pi()*s).sin()
    up = 2*arb.pi()*z['kick']*(2*arb.pi()*s).cos()
    umax, upmax = high(abs(u)), high(abs(up))
    frr0 = 12*j/r0**5-6*m/r0**4
    x0max = high(umax/wl)
    x2max = high(2*abs(frr0)*umax**2/(3*w2**2)) if order == 2 else arb(0)
    appmax = high(x0max+x2max)
    # A strict energy barrier at both ends ensures the orbit stays in this tube.
    accepted = None
    for factor in ('1.1', '1.2', '1.4', '1.7', '2', '3'):
        d = high(arb(factor)*x0max+arb('1e-12'))
        radius = (r0-d).union(r0+d)
        if not radius > z['core_radius'] or not d > appmax:
            continue
        fr = -3*j/radius**4+2*m/radius**3+alpha
        local_frr = 12*j/radius**5-6*m/radius**4
        stiffness = max(low(-fr), low(w2-high(abs(local_frr))*d))
        if stiffness > 0 and stiffness*d*d > umax*umax:
            accepted = (d, radius, stiffness)
            break
    if accepted is None:
        return dict(valid=False, reason='energy_tube_not_verified')
    d, radius, stiffness = accepted
    displacement = high(umax/stiffness.sqrt())
    frr = 12*j/radius**5-6*m/radius**4
    B = high(abs(frr))
    # Mean-value cancellation at r0, rather than subtracting two wide balls.
    mu = high(B*displacement/(2*wl))
    hprime = b*frr-3*jp/radius**4+2*ms/radius**3
    hprime0 = -ms/r0**3+3*m*b/r0**4
    frrr = -60*j/radius**6+24*m/radius**5
    hsecond = b*frrr+12*jp/radius**5-6*ms/radius**4
    hprime_max = min(high(abs(hprime)), high(abs(hprime0)+abs(hsecond)*displacement))
    H = high(hprime_max*displacement)
    def phi(t):
        return t if mu == 0 else (mu*t).expm1()/mu
    sensitivity_error = high((upmax*(mu*horizon).exp()+H*phi(horizon))/wl)
    p_lower = low(b-sensitivity_error)
    # Defect norm for the explicit approximation. The error log norm must
    # cover the line segment between the true and approximate radii.
    max_x = max(displacement, appmax)
    mu_error = high(B*max_x/(2*wl))
    if order == 1:
        defect = high(B*x0max*x0max/2)
    else:
        defect = high(abs(frr0)*(x0max*x2max+x2max*x2max/2)
                      +abs(frrr)*appmax**3/6)
    return dict(valid=True, r0=r0, m=m, j=j, w2=w2, w=w, wl=wl, u=u,
                umax=umax, displacement=displacement, p_lower=p_lower,
                mu_error=mu_error, defect=defect, frr0=frr0,
                energy_tube=d, stiffness=stiffness)


def _error(cell, t):
    mu = cell['mu_error']
    return cell['defect']*(t if mu == 0 else (mu*t).expm1()/mu)


def validate_shell_source(model=ShellModel(), horizon='4', s_cells=128,
                          time_cells=256, order=2, precision=128,
                          integrate_work=True, return_cells=False):
    """Arb-enclosed finite-time source and work, conditional on the proof.

    This encloses the explicit inequalities in docs/cold_shell_enclosure.md;
    it does not turn floating ODE samples into a continuum guarantee.
    A failed no-crossing check never returns a certified source/work budget.
    """
    from flint import ctx
    arb, _, low, high = _arb_helpers()
    if s_cells < 1 or time_cells < 1 or order not in (1, 2):
        raise ValueError('positive cell counts and approximation order 1 or 2 required')
    previous = ctx.prec; ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in vars(model).items()}
        T = arb(horizon)
        if not T > 0 or not z['width'] > 0 or not z['shell_mass'] > 0:
            raise ValueError('positive horizon, width and shell mass required')
        core_C = z['core_mass']*z['core_radius']-z['alpha']*z['core_radius']**4
        if not (z['core_radius'] > 0 and z['inner'] > z['core_radius']
                and z['core_mass'] > 0 and z['alpha'] >= 0 and core_C > 0):
            raise ValueError('invalid stationary core/annulus')
        cells = [_shell_cell(model, arb(i)/s_cells, arb(i+1)/s_cells, T, order)
                 for i in range(s_cells)]
        result = dict(model=vars(model), horizon=str(horizon), s_cells=s_cells,
                      time_cells=time_cells, approximation_order=order,
                      precision_bits=precision,
                      scope='Finite-time cold spherical Vlasov measure; no all-future or smooth-f claim.')
        bad = [i for i, c in enumerate(cells) if not c['valid']]
        if bad:
            return result | dict(certified_source=False, reason='energy_or_stability_not_verified',
                                 failed_cells=bad, cell_reasons=[cells[i]['reason'] for i in bad])
        pmin = min(c['p_lower'] for c in cells)
        err_v = max(high(_error(c, T)) for c in cells)
        err_r = max(high(_error(c, T)/c['wl']) for c in cells)
        result.update(p_lower=float(pmin), p_lower_ball=pmin.str(35),
                      radius_error_upper=float(err_r), velocity_error_upper=float(err_v),
                      certified_source=bool(pmin > 0),
                      reason='strict_positive_shell_jacobian' if pmin > 0 else 'shell_order_not_verified')
        if return_cells:
            result['cell_bounds'] = [dict(cell=i, s_lower=i/s_cells, s_upper=(i+1)/s_cells,
                p_lower=float(c['p_lower']), energy_tube=float(c['energy_tube']),
                stiffness_lower=float(c['stiffness']), defect_upper=float(c['defect']),
                mu_error_upper=float(c['mu_error']),
                radius_error_upper=float(high(_error(c, T)/c['wl'])),
                velocity_error_upper=float(high(_error(c, T)))) for i, c in enumerate(cells)]
        if not pmin > 0 or not integrate_work:
            return result
        work_lo = arb(0); work_hi = arb(0)
        for c in cells:
            for k in range(time_cells):
                t0, t1 = T*k/time_cells, T*(k+1)/time_cells
                t = t0.union(t1); phase = c['w']*t
                x = c['u']/c['w']*phase.sin()
                v = c['u']*phase.cos()
                if order == 2:
                    coeff = c['frr0']*c['u']**2/(12*c['w2']**2)
                    x += coeff*(3-4*phase.cos()+(2*phase).cos())
                    v += coeff*c['w']*(4*phase.sin()-2*(2*phase).sin())
                ev = high(_error(c, t1)); er = high(ev/c['wl'])
                rlo = max(low(c['r0']+x-er), low(c['r0']-c['displacement']))
                rhi = min(high(c['r0']+x+er), high(c['r0']+c['displacement']))
                vlo = max(low(v-ev), -c['umax'])
                vhi = min(high(v+ev), c['umax'])
                if not rlo > 0 or not rhi >= rlo or not vhi >= vlo:
                    raise ArithmeticError('invalid enclosed orbit intersection')
                work_lo += max(arb(0), vlo)/rhi**2
                work_hi += max(arb(0), vhi)/rlo**2
        factor = z['shell_mass']*T/(s_cells*time_cells)
        lower, upper = low(work_lo*factor), high(work_hi*factor)
        result.update(work_lower=float(lower), work_upper=float(upper),
                      work_lower_ball=lower.str(35), work_upper_ball=upper.str(35),
                      work_rectangles=s_cells*time_cells)
        return result
    finally:
        ctx.prec = previous


def certify_tracers(radii, radial_velocities, tangent_velocities, source,
                    boundary='0.9', precision=128):
    """Check finite-time outer confinement using the validated work upper bound.

    Input tracer states are exact binary64 values. Work upper endpoints are
    also exact binary64 values rounded outward in validate_shell_source.
    """
    from flint import ctx
    arb, exact, low, _ = _arb_helpers()
    if not source.get('certified_source') or 'work_upper' not in source:
        raise ValueError('a verified source with a work enclosure is required')
    previous = ctx.prec; ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in source['model'].items()}
        b = arb(boundary); a = z['inner']; c = a+z['width']; core = z['core_radius']
        mc, ms = z['core_mass'], z['shell_mass']; k = ms/z['width']; d = mc-k*a
        if not b > c:
            raise ValueError('boundary must lie outside all source shells')
        W = exact(source['work_upper'])
        shape = np.broadcast_arrays(radii, radial_velocities, tangent_velocities)
        mask = []; margins = []; initial = []
        for rf, uf, vf in zip(*(x.ravel() for x in shape)):
            r, u, v = exact(rf), exact(uf), exact(vf)
            if not (r > 0 and r < b):
                raise ValueError('initial tracers must lie in 0 < r < b')
            lo = max(r, c)
            D = (mc+ms)*(1/lo-1/b)
            if r < c:
                lo = max(r, a)
                D += k*(c/lo).log()+d*(1/lo-1/c)
            if r < a:
                lo = max(r, core)
                D += mc*(1/lo-1/a)
            if r < core:
                D += mc*(core**2-r*r)/(2*core**3)
            j = r*r*v*v
            G = (u*u+v*v)/2-j/(2*b*b)-D+z['alpha']*(b*b-r*r)/2
            margin = -G-W
            mask.append(bool(margin > 0)); margins.append(float(low(margin)))
            initial.append(float(G.mid()))
        return dict(certified=np.array(mask).reshape(shape[0].shape),
                    margin_lower=np.array(margins).reshape(shape[0].shape),
                    initial_relative_energy=np.array(initial).reshape(shape[0].shape))
    finally:
        ctx.prec = previous
