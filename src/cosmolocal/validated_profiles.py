"""Independent Arb arithmetic for fixed candidates with evolving Plummer cores."""
from flint import arb,ctx
from .validated import exact,norm,positive_part_lower,alpha
from .model import LCDM,ConstantTide


def check_profile_candidate(y,budget,shape,candidate,bg=None,tau=0.,
                            forcing_integral=0.,precision=128):
    bg=bg or LCDM()
    if forcing_integral<0 or budget.tide_amplitude!=0 or budget.tide_variation!=0:
        raise ValueError('Invalid forcing declaration')
    previous=ctx.prec;ctx.prec=precision
    try:
        q=[exact(x) for x in y[:3]];v=[exact(x) for x in y[3:]]
        r=norm(q);speed=norm(v);dq=exact(budget.position_error);dv=exact(budget.velocity_error)
        a=exact(candidate['inner_radius']);b=exact(candidate['outer_radius'])
        rlo=positive_part_lower(r-dq);rhi=r+dq
        if not b>rhi or not (a==0 or 0<a<rlo):return dict(positive=False,reason='geometry')
        L=norm([q[1]*v[2]-q[2]*v[1],q[2]*v[0]-q[0]*v[2],q[0]*v[1]-q[1]*v[0]])
        Li=positive_part_lower(L-r*dv-speed*dq-dq*dv)
        I=exact(forcing_integral);Lf=positive_part_lower(Li-I*b*b)
        if isinstance(bg,LCDM):
            a0=alpha(exact(tau),bg.omega_m,bg.a_initial)
            cap=arb(1) if candidate['all_future'] else alpha(exact(tau)+exact(budget.horizon),bg.omega_m,bg.a_initial)
        elif isinstance(bg,ConstantTide):a0=cap=exact(bg.value)
        else:raise ValueError('Unsupported background')
        if not 0<a0<=cap:return dict(positive=False,reason='background')
        # Direct reciprocal roots are independent of the rationalized float search.
        def D(r,b,s):return 1/(r*r+s*s).sqrt()-1/(b*b+s*s).sqrt()
        M=exact(budget.mass_upper);m0=exact(budget.mass_initial_min)
        s0=exact(shape.initial_scale);sm=exact(shape.minimum_scale)
        initial=(speed+dv)**2/2-a0*rlo*rlo/2-m0*D(rhi,b,s0)+cap*b*b/2-Li*Li/(2*b*b)
        W=exact(budget.mass_loss)*D(a,b,sm)
        for lo,hi in shape.expansion_legs:W+=M*(D(a,b,exact(lo))-D(a,b,exact(hi)))
        B=arb(0)
        if a>0:
            inner=-M*D(a,b,sm)+cap*(b*b-a*a)/2+Lf*Lf*(1/(a*a)-1/(b*b))/2
            B=inner if inner<0 else (arb(0) if inner>=0 else -abs(inner))
        x0=initial+W;A=M/b
        if not x0<B:return dict(positive=False,reason='initial_comparison')
        power=(A-x0)*(A-x0).sqrt()-3*M*I/(2*arb(2).sqrt())-(A-B)*(A-B).sqrt()
        return dict(positive=bool(power>0),power_margin_ball=power.str(35),
                    initial_margin_ball=(B-x0).str(35),precision_bits=precision)
    finally:ctx.prec=previous
