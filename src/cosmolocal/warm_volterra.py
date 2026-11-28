"""Signed-force Volterra enclosure for the existing warm spherical source.

The artificial spring is an exact rewriting of the monotone-CDF bracket.
It is not an assumed density of the warm source. See docs/warm_volterra.md.
"""
import math
import numpy as np
from .cold_shells import ShellModel, _arb_helpers, _shell_cell
from .warm_shells import _short_p


def positive_dot_upper(a, b):
    """Upper bound for rowwise nonnegative binary64 dot products.

    IEEE round-to-nearest products and a reduction of at most n additions;
    2*n+8 eps dominates the standard gamma_(n+1) error. The absolute guard
    covers gradual-underflow errors. Used only for nonnegative upper endpoints.
    """
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape or a.ndim != 2 or a.shape[1] > 2**20:
        raise ValueError('matching 2D arrays with at most 2**20 columns required')
    if (not np.all(np.isfinite(a)) or not np.all(np.isfinite(b))
            or np.any(a < 0) or np.any(b < 0)):
        raise ValueError('finite nonnegative endpoints required')
    n = a.shape[1]
    if n == 0:
        return np.zeros(a.shape[0])
    with np.errstate(over='raise', invalid='raise'):
        result = np.sum(a*b, axis=1)
        result = result*(1+(2*n+8)*np.finfo(float).eps)+1e-300
    return np.nextafter(result, math.inf)


def _difference_H(r0, x, j, m, L):
    """H(r0+x)-H(r0), factored to preserve the shared radius."""
    a, b = 1/(r0+x), 1/r0
    return -x/(r0*(r0+x))*(-3*j*(a**3+a*a*b+a*b*b+b**3)
                              +2*m*(a*a+a*b+b*b)-L*(a+b))


def validate_volterra_source(model=ShellModel(kick='.015'), horizon='1',
        radial_width='.005', angular_width='.0005', s_cells=128,
        time_cells=1024, precision=128, integrate_work=True):
    """Verify a piecewise constant supersolution, including same-cell feedback.

    Every model/label/time coefficient uses Arb. Only positive history sums
    use explicitly error-inflated binary64. Failed runs supply no certificate.
    """
    from flint import ctx
    arb, exact, low, high = _arb_helpers()
    if not (1 <= s_cells <= 4096 and 1 <= time_cells <= 2**20 and precision >= 64):
        raise ValueError('invalid discretization or precision')
    old = ctx.prec; ctx.prec = precision
    try:
        T, dv, dj = map(arb, (horizon, radial_width, angular_width))
        z = {k: arb(v) for k,v in vars(model).items()}
        if not (T > 0 and dv > 0 and dj > 0 and z['width'] > 0
                and z['core_mass'] > 0 and z['shell_mass'] > 0
                and z['core_radius'] > 0 and z['inner'] > z['core_radius']
                and z['alpha'] >= 0
                and z['core_mass']*z['core_radius']-z['alpha']*z['core_radius']**4 > 0):
            raise ValueError('positive warm widths and valid core/annulus required')
        result = dict(model=vars(model), horizon=str(horizon), radial_width=str(radial_width),
            angular_width=str(angular_width), s_cells=s_cells, time_cells=time_cells,
            precision_bits=precision, certified_source=False,
            scope='Finite-time self-consistent warm continuum; no warm ordering assumption.')
        cells=[]
        for i in range(s_cells):
            sl, sh=arb(i)/s_cells, arb(i+1)/s_cells
            c=_shell_cell(model,sl,sh,T,2)
            if not c['valid']:
                return result | dict(reason='cold_energy_not_verified')
            c['p_lower']=_short_p(c,model,sl.union(sh),T)
            cells.append(c)
        pmin=min(c['p_lower'] for c in cells)
        result['cold_p_lower']=float(pmin)
        if not pmin > 0:
            return result | dict(reason='cold_order_not_verified')
        L=high(z['shell_mass']/pmin)
        result['cold_mass_lipschitz']=float(L)
        for c in cells:
            r,m,j,D=(c[k] for k in ('r0','m','j','displacement'))
            if not j-dj > 0:
                return result | dict(reason='angular_momentum_not_positive')
            # These discriminants make H increasing and B0 positive/decreasing
            # on all positive radii, so endpoint bounds below are justified.
            if not L*j > m*m:
                return result | dict(reason='coefficient_monotonicity_not_verified')
            c['omega2']=c['w2']+L/r**2
            c['omega']=c['omega2'].sqrt()
            c['A']=max(high(abs(_difference_H(r,-D,j,m,L))),
                       high(abs(_difference_H(r,D,j,m,L))))
        dt=T/time_cells
        kernels=np.zeros((s_cells,time_cells))
        free=np.empty((s_cells,time_cells))
        for i,c in enumerate(cells):
            om=c['omega']
            for n in range(time_cells):
                interval=(dt*n).union(dt*(n+1)); phase=om*interval
                free[i,n]=float(high(dv*abs(phase.sin())/om
                    +dj/c['r0']**3*(1-phase.cos())/c['omega2']))
                if n:
                    age=(dt*(n-1)).union(dt*(n+1))
                    kernels[i,n]=float(high(abs((om*age).sin())/om))
        forces=np.zeros_like(free); envelope=[]; residuals=[]
        max_allowed=low(z['inner']-z['core_radius'])
        def force_bounds(ef):
            e=exact(ef); ans=[]
            for c in cells:
                r,m,j,D=(c[k] for k in ('r0','m','j','displacement'))
                rr=max(low(r-D-e),low(z['inner']-e))
                if not rr > z['core_radius']:
                    return None
                # B0 is positive and decreasing. Its interval contains all
                # label values; evaluating at rr bounds all intermediate radii.
                B=high(12*j/rr**5-6*m/rr**4+4*L/rr**3+6*L*e/rr**4)
                f=c['A']*e+B*e*e/2+L*e/rr**2+3*dj*(D+e)/rr**4
                ans.append(float(high(f)))
            return np.array(ans)
        for n in range(time_cells):
            history=positive_dot_upper(kernels[:,n:0:-1],forces[:,:n])
            base=np.array([float(high(exact(free[i,n])+dt*exact(history[i])))
                           for i in range(s_cells)])
            candidate=max(envelope[-1] if envelope else 0.,float(base.max())*1.0001+1e-14)
            accepted=False
            for iteration in range(20):
                if not exact(candidate) < max_allowed:
                    break
                fn=force_bounds(candidate)
                if fn is None:
                    break
                rhs=np.array([float(high(exact(base[i])+dt*dt/2*exact(fn[i])))
                              for i in range(s_cells)])
                maximum=float(rhs.max())
                if exact(candidate) > exact(maximum):
                    accepted=True; break
                candidate=max(candidate,maximum*1.0001+1e-14)
            if not accepted:
                return result | dict(reason='volterra_supersolution_not_verified',
                    failed_time_cell=n, verified_through_time=float(low(dt*n)),
                    last_verified_radius_error=envelope[-1] if envelope else 0.,
                    rejected_candidate=candidate)
            envelope.append(candidate); forces[:,n]=fn
            residuals.append(float(low(exact(candidate)-exact(maximum))))
        e=exact(envelope[-1])
        # A finite velocity bound suffices for continuation; this intentionally
        # drops the cosine cancellation and is not used for the work estimate.
        velocity=max(float(high(dv+dj/c['r0']**3/c['omega']
                    +dt*sum(exact(v) for v in forces[i,:]))) for i,c in enumerate(cells))
        result.update(certified_source=True, reason='strict_volterra_supersolution',
            radius_error_upper=envelope[-1], velocity_error_upper=velocity,
            support_lower=float(low(z['inner']-e)),
            support_upper=float(high(z['inner']+z['width']+e)),
            min_supersolution_margin=min(residuals), radius_error_by_time_cell=envelope,
            supersolution_margin_by_time_cell=residuals)
        if not integrate_work:
            return result
        absolute=arb(0); final_q=None; min_secant=None; kinetic_max=arb(0)
        excitation=z['shell_mass']*(z['kick']**2/4+dv**2/6)
        angular_second=z['shell_mass']*dj**2/3
        for ef in envelope:
            e=exact(ef); rmin=low(z['inner']-e)
            secants=[]
            for c in cells:
                r,m,D=(c[k] for k in ('r0','m','displacement'))
                upper=min(high(r+D+e),high(z['inner']+z['width']+e))
                # 2[Us(R)-Us(r0)]/(R-r0)^2 =
                # [m/r0-alpha*(R+r0)^2]/R^2, decreasing in this interval.
                if not m/r-z['alpha']*r*r-z['alpha']*r*upper > 0:
                    return result | dict(work_reason='secant_monotonicity_not_verified')
                secants.append(low((m/r-z['alpha']*(upper+r)**2)/upper**2))
            k=min(secants)
            min_secant=k if min_secant is None else min(min_secant,k)
            if not k > 0:
                return result | dict(work_reason='positive_secant_not_verified')
            # Angular inverse-square potential has Lipschitz constant rmin^-3.
            kinetic=high(excitation+angular_second/(2*k*rmin**6))
            kinetic_max=max(kinetic_max,kinetic)
            absolute+=dt*(2*z['shell_mass']*kinetic).sqrt()/rmin**2
            d=rmin**-3*angular_second.sqrt()
            final_q=high((d+(d*d+2*k*excitation).sqrt())/k)
        absolute=high(absolute)
        # Integral V_+/R^2 = .5 integral |V|/R^2 + .5(I(0)-I(T)).
        moment=high(z['shell_mass'].sqrt()*final_q/(rmin*z['inner']))
        signed=high((absolute+moment)/2)
        best=min(absolute,signed)
        result.update(work_lower=0., work_upper=float(best), work_upper_ball=best.str(35),
            gross_absolute_energy_work_upper=float(absolute),
            gross_moment_work_upper=float(signed), inverse_radius_moment_change_upper=float(moment),
            radial_kinetic_upper=float(kinetic_max), radial_secant_lower=float(min_secant),
            work_method='Energy and inverse-radius endpoint moment; still bounds gross current.')
        return result
    finally:
        ctx.prec=old
