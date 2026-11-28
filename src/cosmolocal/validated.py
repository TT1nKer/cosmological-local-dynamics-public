"""Arb ball-arithmetic check of a FIXED candidate annulus and budget.

The analytic argument is not machine-proved here. This encloses arithmetic
in its sufficient inequalities without requiring a validated trajectory.
Inputs are the exact binary64 values supplied by the caller. Optional dependency:
python-flint. No uncertain float comparison authorizes a positive result.
"""
from flint import arb,ctx


def exact(x):
    n,d=float(x).as_integer_ratio()
    return arb(n)/arb(d)


def norm(v):return sum(x*x for x in v).sqrt()


def positive_part_lower(x):
    # If sign cannot be decided, zero is a valid lower bound on max(0,x).
    return x if x>0 else arb(0)


def angular(r,l,kt,kz):
    if kz<=kt:return -kt*r*r/2+l*l/(2*r*r)
    d=kz-kt;cut=d.sqrt()*r*r
    if l>cut:return -kt*r*r/2+l*l/(2*r*r)
    # The unconstrained minimum is also a lower bound if the branch straddles.
    return -kz*r*r/2+d.sqrt()*l


def alpha(t,omega=.315,a_initial=1):
    om=exact(omega);ai=exact(a_initial)
    eta=(((1-om)/om).sqrt()*ai*ai.sqrt()).asinh()+3*t/2
    z=(-2*eta).exp()
    return 1-2*z/(1-z)**2


def check_recession_premise(host_mass_upper,companion_mass,distance,radial_speed,
                            rate,bg=None,precision=128):
    """Enclose sufficient initial conditions for the softened-pair recession proof."""
    previous=ctx.prec;ctx.prec=precision
    try:
        d=exact(distance);g=exact(rate);vr=exact(radial_speed)
        m=exact(host_mass_upper);mu=exact(companion_mass)
        if not d>0 or not g>0 or not m>0 or not mu>=0:
            return dict(positive=False,reason='invalid_mass_distance_or_rate')
        a0=alpha(arb(0),bg.omega_m if bg else .315,bg.a_initial if bg else 1)
        acceleration_gap=a0-(m+mu)/d**3-g*g
        speed_gap=vr-g*d
        return dict(positive=bool(acceleration_gap>0 and speed_gap>=0),
                    acceleration_gap_ball=acceleration_gap.str(35),
                    initial_speed_gap_ball=speed_gap.str(35),precision_bits=precision)
    finally:ctx.prec=previous


def check_candidate(y,scale,K0,budget,candidate,bg=None,tau=0,precision=128,companion=None):
    if len(y)!=6 or K0.shape!=(3,3) or K0[0,0]!=K0[1,1] or any(K0[i,j]!=0 for i in range(3) for j in range(3) if i!=j):
        raise ValueError('Require six-state and an axial diagonal nominal tensor')
    previous=ctx.prec;ctx.prec=precision
    try:
        q=[exact(x) for x in y[:3]];v=[exact(x) for x in y[3:]]
        r=norm(q);speed=norm(v);s=exact(scale)
        a=exact(candidate['inner_radius']);b=exact(candidate['outer_radius'])
        dq=exact(budget.position_error);dv=exact(budget.velocity_error)
        eps=exact(budget.tide_amplitude);T=exact(budget.horizon)
        integrated=None
        if companion is not None:
            separation=exact(companion['distance_lower'])-b
            if not separation>0:return dict(positive=False,geometry=False,reason='companion_too_close')
            mu=exact(companion['mass']);distance=exact(companion['distance_lower'])
            eps=(2*mu/separation**3 if companion.get('kind')=='hessian' else
                 mu*(2*distance-b)/(distance**2*separation**2))
            if 'recession_rate' in companion:
                gamma=exact(companion['recession_rate'])
                if not gamma>0:raise ValueError('Require positive recession rate')
                x=b/distance
                # Exact analytic integral, independent of the float search series.
                integrated=mu/(gamma*b**3)*(x**3/(1-x)+(1-x).log()+x+x*x/2)
        all_future=candidate.get('all_future',False)
        if all_future and (integrated is None or candidate['route'] not in ('coupled_barrier','coupled_bihari')):
            raise ValueError('All-future validation requires a supported recession envelope')
        if candidate.get('integrated_forcing',False) and integrated is None:
            raise ValueError('An independently specified force integral needs its own validation envelope')
        if companion is None and candidate.get('forcing_amplitude',budget.tide_amplitude)!=budget.tide_amplitude:
            raise ValueError('A custom force bound needs its validation envelope')
        impulse=eps*T if integrated is None else integrated
        mlo=exact(budget.mass_initial_min);mup=exact(budget.mass_upper);loss=exact(budget.mass_loss)
        tv=exact(budget.tide_variation)
        kt=exact(K0[0,0]);kz=exact(K0[2,2]);knorm=max(abs(kt),abs(kz))
        rlo=positive_part_lower(r-dq);rhi=r+dq
        geometry=bool(b>rhi and (a==0 or a<rlo))
        if not geometry:return dict(positive=False,geometry=False,reason='uncertain_or_failed_geometry')
        if candidate.get('angular_mode')=='full_L':
            if not K0[0,0]==K0[1,1]==K0[2,2]:raise ValueError('Full L requires isotropic nominal tensor')
            l0=norm([q[1]*v[2]-q[2]*v[1],q[2]*v[0]-q[0]*v[2],q[0]*v[1]-q[1]*v[0]])
            lerr=r*dv+speed*dq+dq*dv
        else:
            l0=abs(q[0]*v[1]-q[1]*v[0])
            lerr=norm(q[:2])*dv+norm(v[:2])*dq+dq*dv
        lmin=positive_part_lower(l0-lerr-impulse*b*b)
        om=bg.omega_m if bg else .315;ai=bg.a_initial if bg else 1
        a0=alpha(exact(tau),om,ai);cap=arb(1) if all_future else alpha(exact(tau)+T,om,ai)
        h=lambda x:1/(x*x+s*s).sqrt()
        quadratic=-(kt*(q[0]**2+q[1]**2)+kz*q[2]**2)/2
        common=(speed+dv)**2/2-a0*rlo*rlo/2+quadratic+knorm*(r*dq+dq*dq/2)
        initial=common-mlo*(h(rhi)-h(b))+cap*b*b/2
        outer=angular(b,lmin,kt,kz)
        inner=None if a==0 else -mup*(h(a)-h(b))+cap*(b*b-a*a)/2+angular(a,lmin,kt,kz)
        workloss=loss*(h(a)-h(b))
        route=candidate['route']
        comparison_margin=None
        if route=='variation':
            initial+=eps*rhi*rhi/2
            upper=initial+workloss+b*b*tv/2
            outer-=eps*b*b/2
            if inner is not None:inner-=eps*a*a/2
        elif route in ('amplitude','coupled','coupled_barrier','coupled_bihari'):
            if route.startswith('coupled'):
                if not kt==kz==0 or candidate.get('angular_mode')!='full_L':
                    raise ValueError('Coupled comparison requires zero nominal tensor and full L')
                li=positive_part_lower(l0-lerr)
                initial-=li*li/(2*b*b)
                outer=arb(0)
                inner=None if a==0 else (-mup*(h(a)-h(b))+cap*(b*b-a*a)/2
                                         +lmin*lmin*(1/(a*a)-1/(b*b))/2)
            if route in ('coupled_barrier','coupled_bihari'):
                threshold=arb(0)
                if inner is not None:
                    threshold=inner if inner<0 else (arb(0) if inner>=0 else -abs(inner))
                if route=='coupled_bihari':
                    A=mup*h(b);x0=initial+workloss
                    if not x0<threshold:
                        return dict(positive=False,geometry=True,reason='initial_comparison_not_below_threshold')
                    z0=A-x0;zb=A-threshold
                    remaining=z0*z0.sqrt()-3*mup*impulse/(2*arb(2).sqrt())
                    # Independently evaluate the threshold power gap, rather
                    # than relying only on the fractional-power output bound.
                    comparison_margin=remaining-zb*zb.sqrt()
                    if not comparison_margin>0:
                        return dict(positive=False,geometry=True,reason='nonlinear_comparison_not_positive',
                                    comparison_margin_ball=comparison_margin.str(35))
                    upper=A-remaining.root(3)**2
                else:
                    upper=initial+workloss+impulse*mup/(2*(mup*h(b)-threshold)).sqrt()
                    comparison_margin=threshold-upper
            else:
                C=mup*(h(a)-h(b))+max(arb(0),kt,kz)*b*b/2
                z=initial+C+workloss
                if not z>=0:return dict(positive=False,geometry=True,reason='uncertain_kinetic_comparison')
                upper=(z.sqrt()+eps*b*T/arb(2).sqrt())**2-C
        elif route=='separate':
            initial=common-mlo*h(rhi)+eps*rhi*rhi/2
            upper=initial+loss/s+b*b*tv/2
            outer=-mup*h(b)-cap*b*b/2+outer-eps*b*b/2
            inner=None
        else:raise ValueError('Unknown candidate route')
        outer_margin=outer-upper
        inner_margin=None if inner is None else inner-upper
        positive=bool(outer_margin>0 and (inner_margin is None or inner_margin>0)
                      and (comparison_margin is None or comparison_margin>0))
        return dict(positive=positive,geometry=True,precision_bits=precision,
                    outer_margin_ball=outer_margin.str(35),
                    inner_margin_ball=None if inner_margin is None else inner_margin.str(35),
                    comparison_margin_ball=None if comparison_margin is None else comparison_margin.str(35),
                    reason='strict_positive_lower_bounds' if positive else 'not_proved_positive')
    finally:ctx.prec=previous
