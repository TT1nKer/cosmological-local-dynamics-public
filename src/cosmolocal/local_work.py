"""Label-dependent first-exit barriers with localized physical current bounds.

The trial bands and positive dual multipliers are choices, not assumptions
about an evolved solution. Every choice is checked on whole Arb intervals.
See docs/local_work.md for the centered energy and clipped-moment argument.
"""
from .cold_shells import ShellModel, _arb_helpers
from .classical_comparison import _initial_potential


DEFAULT_GAMMAS = tuple(str(2000 * 2**(i/2)) for i in range(29))
DEFAULT_LAMBDAS = ('40', '60', '80', '100', '120', '140', '160', '200',
                   '250', '320', '400', '600')


def validate_local_source(bands, model=ShellModel(kick='.015'), horizon='4.2',
        radial_width='.005', angular_width='.0005', cells_per_band=64,
        q_cells=512, precision=128, gammas=DEFAULT_GAMMAS,
        lambdas=DEFAULT_LAMBDAS):
    """Return a physical-source certificate only if every band closes.

    Initial labels in a band share two fixed barriers. Folding is permitted;
    the barriers need not be disjoint or preserve physical radial order.
    """
    from flint import ctx
    arb, exact, low, high = _arb_helpers()
    if not (isinstance(cells_per_band, int) and 1 <= cells_per_band <= 4096
            and isinstance(q_cells, int) and 1 <= q_cells <= 2**18
            and isinstance(precision, int) and precision >= 64 and bands):
        raise ValueError('positive cell counts, bands and precision >=64 required')
    previous = ctx.prec
    ctx.prec = precision
    try:
        z = {k: arb(v) for k, v in vars(model).items()}
        mc, ms, a, b, al = (z[k] for k in ('core_mass','shell_mass','inner','width','alpha'))
        T, dv, dj = map(arb, (horizon, radial_width, angular_width))
        if not (T > 0 and dv > 0 and dj > 0 and mc > 0 and ms > 0 and b > 0
                and al >= 0 and z['core_radius'] > 0
                and mc*z['core_radius']-al*z['core_radius']**4 > 0):
            raise ValueError('invalid initial model or warm widths')
        gs, ls = [arb(x) for x in gammas], [arb(x) for x in lambdas]
        if not gs or not ls or not all(v > 0 for v in gs+ls):
            raise ValueError('positive dual multipliers required')
        parsed = []
        # Decimal strings describing shared endpoints must be identical.
        endpoint = '0'
        for band in bands:
            if arb(band['label_lower']) != arb(endpoint):
                raise ValueError('trial label bands must cover [0,1] without gaps')
            lo, hi, A, B = [arb(band[k]) for k in ('label_lower','label_upper','inner','outer')]
            if not (hi > lo and hi <= 1 and z['core_radius'] < A
                    and A < a+b*lo and a+b*hi < B):
                raise ValueError('each barrier must strictly enclose its initial band')
            parsed.append((lo, hi, A, B))
            endpoint = band['label_upper']
        if arb(endpoint) != 1:
            raise ValueError('trial label bands must end at one')
        answer = dict(model=vars(model), horizon=str(horizon), radial_width=str(radial_width),
            angular_width=str(angular_width), bands=bands, cells_per_band=cells_per_band,
            q_cells=q_cells, precision_bits=precision, gammas=list(gammas), lambdas=list(lambdas),
            certified_source=False, scope='Finite-time physical warm continuum; folds permitted; label-dependent barriers and localized currents.')
        Amin, Bmax = min(x[2] for x in parsed), max(x[3] for x in parsed)
        E = high(ms*(z['kick']**2/4+dv**2/6))
        D2 = A1sq = A3sq = S = arb(0)
        A2, cells, band_gaps = arb(0), [], []
        for bi, (lo, hi, A, B) in enumerate(parsed):
            gap_in = gap_out = None
            mass = ms*(hi-lo)/cells_per_band
            phiA, phiB = _initial_potential(A,z), _initial_potential(B,z)
            for i in range(cells_per_band):
                s = (lo+(hi-lo)*i/cells_per_band).union(lo+(hi-lo)*(i+1)/cells_per_band)
                r = a+b*s; m = mc+ms*s; j = m*r-al*r**4
                C = m/r-al*(B+r)**2-dj/r**2
                if not (C > 0 and j-dj > 0):
                    return answer | dict(reason='positive_energy_coefficient_not_verified', failed_band=bi, failed_cell=i)
                delta = dj/(r*r*C)
                D2 += mass*C*delta*delta/3
                A1sq += mass/(r**8*C); A3sq += mass/(r*r*C)
                k = (3+2*r/Amin+(r/Amin)**2)/r**4
                A2 = max(A2, high(k/C)); S += mass*k*delta*delta/3
                phi = -(mc+ms)/(a+b)-(ms/b)*((a+b)/r).log()-(mc-ms*a/b)*(1/r-1/(a+b))
                vmax = abs(z['kick']*(2*arb.pi()*s).sin())+dv
                gi = low(-(vmax*vmax/2+(j-dj)/2*(r**-2-A**-2)+phi-phiA+al*(A*A-r*r)/2))
                go = low(-(vmax*vmax/2+(j+dj)/2*(r**-2-B**-2)+phi-phiB+al*(B*B-r*r)/2))
                gap_in = gi if gap_in is None else min(gap_in,gi)
                gap_out = go if gap_out is None else min(gap_out,go)
                cells.append((r,C,delta,mass))
            band_gaps.append((gap_in,gap_out))
        D2, S = high(D2), high(S)
        Ee = high(E+D2/2); Q = high((2*Ee).sqrt())
        A1, A3 = high(A1sq.sqrt()), high(A3sq.sqrt())
        I40 = high(ms/(3*b)*(a**-3-(a+b)**-3))
        q_intervals = [(Q*i/q_cells).union(Q*(i+1)/q_cells) for i in range(q_cells)]
        kinetic = [max(arb(0), high(Ee-q*q/2)) for q in q_intervals]
        global_rate = arb(0)
        for q,K in zip(q_intervals,kinetic):
            I4 = high(I40+S+(4*A1+2*(A2*S).sqrt())*q+A2*q*q)
            global_rate = max(global_rate,high((2*K*I4).sqrt()))
        global_work = high((T*global_rate+A3*Q)/2)
        cut_cache, band_results = {}, []
        for bi, (_,_,cut,_) in enumerate(parsed):
            key = bands[bi]['inner']
            if key not in cut_cache:
                intercepts = []
                for gamma in gs:
                    total, valid = arb(0), True
                    for r,C,delta,mass in cells:
                        p = r**-4; xmin = 1-r/cut
                        k = (6-4*xmin+xmin*xmin)*p
                        gc = gamma*C; h = gc-k
                        if not h > 0:
                            valid = False; break
                        if r >= cut:
                            # Unrestricted quadratic maximum is positive:
                            # k >= 6p > 4p. Average its linear shift exactly.
                            H = p+4*p*p/h+gc*k*delta*delta/(3*h)
                        elif xmin > delta:
                            # For every admissible x, the worst shift is +delta.
                            vertex = (gc*delta-2*p)/h
                            if xmin > vertex:
                                H = cut**-4-gc*(xmin-delta)**2
                            else:
                                H = p-gc*delta*delta+(gc*delta-2*p)**2/h
                            H = max(arb(0),high(H))
                        else:
                            # Near/straddling the sharp cut, this universal
                            # intercept avoids an unjustified branch choice.
                            H = cut**-4
                        total += mass*H
                    if valid:
                        intercepts.append((gamma,high(total)))
                if not intercepts:
                    return answer | dict(reason='no_concave_dual_multiplier', failed_cut=key)
                mom_candidates = []
                inward_norm = arb(0)
                for r,C,delta,mass in cells:
                    if not r < cut:
                        inward_norm += mass/(r*r*C)
                for lam in ls:
                    total = arb(0)
                    for r,C,delta,mass in cells:
                        xmin = 1-r/cut
                        # Uniform-shift average of max(A+v,0), v in [-w,w].
                        aa = high(1/(4*lam*C*r*r)-xmin/r)
                        w = high(delta/r)
                        if aa >= w: hinge = aa
                        elif aa <= -w: hinge = arb(0)
                        else: hinge = high((aa+w)**2/(4*w))
                        constant = min(arb(0),high(xmin/r))
                        total += mass*(constant+hinge)
                    mom_candidates.append((lam,high(lam*Q*Q+total)))
                moment_plus = min(x[1] for x in mom_candidates)
                moment_minus = high(Q*inward_norm.sqrt())
                rate, q_rows = arb(0), []
                for i,(q,K) in enumerate(zip(q_intervals,kinetic)):
                    I4 = min(high(g*q*q+f) for g,f in intercepts)
                    value = high((2*K*I4).sqrt()); rate = max(rate,value)
                    q_rows.append(dict(cell=i, kinetic_upper=float(K), moment_upper=float(I4), rate_upper=float(value)))
                cut_cache[key] = dict(cut=key, rate_upper=float(rate),
                    moment_plus_upper=float(moment_plus), moment_minus_upper=float(moment_minus),
                    work_plus_upper=float(high((T*rate+moment_plus)/2)),
                    work_minus_upper=float(high((T*rate+moment_minus)/2)),
                    dual_intercepts=[dict(gamma=str(g),intercept_upper=float(f)) for g,f in intercepts],
                    moment_candidates=[dict(multiplier=str(l),upper=float(v)) for l,v in mom_candidates],
                    norm_cells=q_rows)
            local = cut_cache[key]
            gi,go = band_gaps[bi]
            mi,mo = low(gi-exact(local['work_minus_upper'])),low(go-exact(local['work_plus_upper']))
            band_results.append(dict(band=bi, inward_initial_gap_lower=float(gi), outward_initial_gap_lower=float(go),
                inward_margin_lower=float(mi), outward_margin_lower=float(mo)))
        success = all(x['inward_margin_lower'] > 0 and x['outward_margin_lower'] > 0 for x in band_results)
        answer.update(certified_source=success, reason='strict_localized_first_exit' if success else 'first_exit_margin_not_positive',
            excitation_upper=float(E), angular_shift_norm_squared_upper=float(D2), centered_energy_upper=float(Ee),
            centered_norm_upper=float(Q), inverse_fourth_initial_upper=float(I40),
            global_linear_coefficient_upper=float(A1), global_quadratic_coefficient_upper=float(A2),
            global_shift_moment_upper=float(S), global_inverse_radius_norm_upper=float(A3),
            global_rate_upper=float(global_rate), candidate_global_work_upper=float(global_work),
            cut_bounds=cut_cache, band_bounds=band_results,
            inward_margin_lower=min(x['inward_margin_lower'] for x in band_results),
            outward_margin_lower=min(x['outward_margin_lower'] for x in band_results))
        if success:
            Jmax = high((mc+ms)*(a+b)+dj)
            acceleration = high(Jmax/Amin**3+(mc+ms)/Amin**2+al*Bmax)
            answer.update(support_lower=float(low(Amin)),support_upper=float(high(Bmax)),
                velocity_upper=float(high(abs(z['kick'])+dv+T*acceleration)),
                work_lower=0.,work_upper=float(global_work),work_upper_ball=global_work.str(35),
                work_method='Centered physical energy; localized signed current closes source bands, global current bounds tracer work.')
        return answer
    finally:
        ctx.prec = previous
