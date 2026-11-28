"""Classical energy barriers and a verified lower bound on first-passage time.

The source work budget is shared with the existing certificate. This module
does not supply a new source enclosure. See docs/classical_comparison.md.
"""
import math
import numpy as np
from .cold_shells import _arb_helpers


def _initial_potential(r, z):
    """Newtonian potential normalized to zero at infinity, in Arb."""
    a, c = z['inner'], z['inner'] + z['width']
    core, mc, ms = z['core_radius'], z['core_mass'], z['shell_mass']
    k = ms/z['width']
    d = mc-k*a
    depth = (mc+ms)/max(r, c)
    if r < c:
        lo = max(r, a)
        depth += k*(c/lo).log()+d*(1/lo-1/c)
    if r < a:
        depth += mc*(1/max(r, core)-1/a)
    if r < core:
        depth += mc*(core**2-r*r)/(2*core**3)
    return -depth


def _flight_bound(r, boundary, energy, angular, mass, alpha, cells):
    """Enclose the outward speed on whole radial cells; all inputs are Arb.

    A strictly forbidden sampled radius proves a barrier by continuity.
    Otherwise each full-cell speed upper bound gives a lower travel time.
    No ODE sample or ordinary floating quadrature enters the proof.
    """
    arb, _, low, high = _arb_helpers()
    speed2 = lambda x: 2*energy-angular/(x*x)+2*mass/x+alpha*x*x
    # Retain the prior fixed-boundary test exactly as an early exit.
    at_boundary = speed2(boundary)
    if at_boundary < 0:
        return dict(kind='boundary_barrier', barrier_radius=boundary,
                    barrier_margin=low(-at_boundary/2), time_lower=arb(0),
                    cells_evaluated=0)
    step = (boundary-r)/cells
    total = arb(0)
    for k in range(cells):
        left, right = r+step*k, r+step*(k+1)
        mid = (left+right)/2
        at_mid = speed2(mid)
        if at_mid < 0:
            return dict(kind='interior_barrier', barrier_radius=mid,
                        barrier_margin=low(-at_mid/2), time_lower=arb(0),
                        cells_evaluated=k+1)
        # Natural interval evaluation is conservative, even at extrema of Q.
        upper = high(speed2(left.union(right)))
        if not upper > 0:
            raise ArithmeticError('unresolved nonpositive speed bound')
        total += step/upper.sqrt()
    return dict(kind='flight_time', barrier_radius=None, barrier_margin=arb(0),
                time_lower=low(total), cells_evaluated=cells)


def certify_classical(radii, radial_velocities, tangent_velocities, source,
                      boundary='0.9', radial_cells=512, precision=128):
    """Prove non-crossing on the same horizon and work input as the old test.

    The initial tracer values and work upper endpoint are exact binary64.
    The model is specified by decimal strings. Failed tests are unresolved,
    never declarations of escape. Negative initial radial velocities are
    allowed; ignoring their initial inward journey only weakens the test.
    """
    from flint import ctx
    arb, exact, low, high = _arb_helpers()
    if not source.get('certified_source') or 'work_upper' not in source:
        raise ValueError('verified source and outward-current work bound required')
    if not (isinstance(radial_cells, int) and 1 <= radial_cells <= 2**20
            and isinstance(precision, int) and precision >= 64):
        raise ValueError('invalid radial cell count or arithmetic precision')
    previous = ctx.prec
    ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in source['model'].items()}
        T, b = arb(source['horizon']), arb(boundary)
        work = float(source['work_upper'])
        if not math.isfinite(work) or work < 0:
            raise ValueError('finite nonnegative work bound required')
        W = exact(work)
        if not (T > 0 and z['core_mass'] >= 0 and z['shell_mass'] >= 0
                and z['width'] > 0 and z['core_radius'] > 0
                and z['inner'] > z['core_radius'] and z['alpha'] >= 0
                and b > z['inner']+z['width']):
            raise ValueError('invalid horizon, mass, annulus or boundary')
        states = np.broadcast_arrays(radii, radial_velocities, tangent_velocities)
        rows = []
        for index, (rf, uf, vf) in enumerate(zip(*(x.ravel() for x in states))):
            if not all(math.isfinite(float(x)) for x in (rf, uf, vf)):
                raise ValueError('finite tracer initial data required')
            r, u, v = exact(rf), exact(uf), exact(vf)
            if not (r > 0 and r < b):
                raise ValueError('initial tracers must lie in 0 < r < boundary')
            j = r*r*v*v
            cap = (u*u+v*v)/2+_initial_potential(r, z)-z['alpha']*r*r/2+W
            result = _flight_bound(r, b, cap, j, z['core_mass']+z['shell_mass'],
                                   z['alpha'], radial_cells)
            barrier = result['kind'] != 'flight_time'
            certified = barrier or bool(result['time_lower'] > T)
            rows.append(dict(index=index, initial_radius=float(rf),
                radial_velocity=float(uf), tangent_velocity=float(vf),
                certified=certified, method=result['kind'] if certified else 'unresolved',
                energy_cap_upper=float(high(cap)),
                barrier_radius=None if not barrier else str(result['barrier_radius']),
                barrier_margin_lower=float(result['barrier_margin']),
                flight_time_lower=None if barrier else float(result['time_lower']),
                time_margin_lower=None if barrier else float(low(result['time_lower']-T)),
                cells_evaluated=result['cells_evaluated']))
        return dict(certified=np.array([q['certified'] for q in rows]).reshape(states[0].shape),
                    states=rows, horizon=str(source['horizon']), boundary=str(boundary),
                    radial_cells=radial_cells, precision_bits=precision)
    finally:
        ctx.prec = previous
