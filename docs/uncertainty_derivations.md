# Time-dependent uncertainty: working derivations

Cycle 3, 2026-11-06. These are sufficient conditions for a stated Newtonian
model, not claims of new physics or general mathematical originality. The
energy and barrier framework has established prior art listed in
[related_work.md](../references/related_work.md). Numerical status and broader
interpretation are recorded separately from these arguments.

## Model, uncertainty and meaning of a certificate

Use the preceding reference units and a smooth Plummer profile of fixed scale
s>0, with `h(r)=1/sqrt(r²+s²)` and potential `Phi=-m(t)h(r)`. Let

`q''=-m(t)q/(r²+s²)^(3/2)+alpha(t)q+K0 q+f(t,q,v)`.

K0 is a fixed axial tensor; the variation-based route assumes
`f=D(t)q`, D symmetric and absolutely continuous. The amplitude-based route
only requires `|f|<=epsilon r` on the candidate region; it also covers
nonlinear differential companion forces. For full-L rather than Lz bounds,
K0 must be isotropic. All histories are assumed well posed, with finite
positive mass and locally bounded forcing.

The present nominal state is `(qhat,vhat)` and the true state lies in independent
Euclidean balls of radii dq and dv. At the present epoch,
`m>=m_min`; through duration T, `m<=m_max` and the **total negative variation**
of mass is at most Delta_m. Net mass change is not a substitute for this last
condition. Require `m_min>Delta_m`. Monotone mass growth is otherwise allowed.

Write `r_- = max(0,|qhat|-dq)`, `r_+=|qhat|+dq`, and choose `a<r_-`, `b>r_+`.
The choice a=0 means no inner exclusion and is allowed because the core is
smooth. A positive result proves retention in `a<r<b` when a>0, or `0<=r<b`
when a=0, for the entire duration,
not infinite-future binding or asymptotic escape of its complement.

## Angular momentum budget and boundary envelope

Before the first exit from the proposed region,
`|Lz'|<=epsilon b²`. For Lz the initial error bound is

`delta_L = |qhat_xy| dv + |vhat_xy| dq + dq dv`.

For full L use `delta_L=|qhat|dv+|vhat|dq+dq dv`. Thus define
`ell=max(0,L_initial_lower-epsilon b² T)`. It is a lower bound on |Lz|,
or on |L| when the nominal tensor is isotropic. Denote the angular envelope
from the previous derivation by A(r,ell;kt,kz). A vectorized form is

`A=-kz*r²/2+sqrt(kz-kt)*ell` if `kz>kt` and `ell<=sqrt(kz-kt)*r²`,

and otherwise `A=-kt*r²/2+ell²/(2r²)`. In the full-L isotropic case the
second expression is exact as a centrifugal contribution.

## Relative energy cancels harmful overestimation of mass growth

Set `alpha_cap=alpha(t_*+T)`, an upper bound through the finite horizon, and
let E be the actual energy including D's potential. Define

`F_b=E-Phi(b,t)+alpha_cap*b²/2`.

Inside r<b,

`F_b'=-m'(h(r)-h(b))-alpha' r²/2-q^T D' q/2`.

The first term is nonpositive during mass growth. This is why separately
maximizing E and lowering Phi(b) with an unrelated largest mass is needlessly
conservative. Loss can add at most
`W_m=Delta_m [h(a)-h(b)]`; variation of the tide adds at most
`W_D=b² V_D/2`, where `V_D>=integral ||D'||_2 dt`.

An upper bound on the initial F_b is

`F0 = (|vhat|+dv)²/2 - m_min[h(r_+)-h(b)] - alpha_* r_-²/2`

`     -qhat^T K0 qhat/2 + ||K0||_2 (|qhat|dq+dq²/2)`

`     +epsilon*r_+²/2 + alpha_cap*b²/2`.

At a first outer crossing, F_b is at least
`B_out=A(b,ell)-epsilon*b²/2`.
At a first inner crossing, it is at least

`B_in=-m_max[h(a)-h(b)]+alpha_cap(b²-a²)/2+A(a,ell)-epsilon*a²/2`.

For a=0 there is no inner boundary condition. If
`F0+W_m+W_D < min(B_out,B_in)`, no first exit is possible. Each candidate
annulus is independently sufficient; failing to find the best annulus only
weakens coverage. A numerical grid is not a proof of globally optimal bounds.

## A frequency-independent amplitude route

Use nominal energy E0 without the D potential, and define
`F_b=E0-Phi(b,t)+alpha_cap*b²/2`. Its perturbation work is now `v.f`, so a
bound on D' is unnecessary. Before exit,

`F_b' <= (-m')_+ [h(a)-h(b)] + epsilon*b*|v|`.

With `C=m_max[h(a)-h(b)]+max(0,kt,kz)b²/2`,
`|v|²/2 <= F_b+C`. Add the remaining mass-loss work budget to this quantity.
Its square root grows no faster than `epsilon*b/sqrt(2)`. Consequently

`F_b(t) <= [sqrt(F0+C+W_m)+epsilon*b*T/sqrt(2)]²-C`.

Here F0 omits the initial `epsilon*r_+²/2` term, and the two boundary lower
bounds omit the perturbing-potential terms. Comparing this upper bound with
both boundary lower bounds gives another sufficient condition. It works for
arbitrarily fast bounded forcing, but can be more conservative for long T or
large m_max. Neither route universally dominates the other.

## A point companion supplies a nonlinear force bound

For companion/reference mass ratio mu and position R(t), subtract the host
origin's uniform acceleration to obtain the full differential force

`f(q,t)=mu[(R-q)/|R-q|³-R/|R|³]`.

If `|R(t)|>=d>b`, the simple Jacobian-norm bound is
`|f|<=2mu*r/(d-b)³`. A sharper bound follows by integrating the Jacobian
along the segment rather than replacing its norm by the endpoint maximum:

`|f| <= integral_0^1 2mu*r/(d-u*r)³ du`

`      = mu[(d-r)^(-2)-d^(-2)] <= epsilon_b*r`,

`epsilon_b = mu(2d-b)/[d²(d-b)²]`.

The last ratio is increasing in r on 0<r<d. Equality at r=b is attained
when the particle lies directly toward a companion at distance d. Thus this
is a sharp uniform force/r bound for the specified distance information.
It does not use a quadrupole expansion. Applying the amplitude proof with
this candidate-dependent epsilon_b covers every prescribed companion path
respecting d. It does not prove that a real interacting companion will
respect d; that must come from a separate dynamical model or justified input.

In the companion experiment K0=0, so full L can be bounded. Using only an
arbitrarily chosen Lz would discard valid rotational information. The tests
check rotational invariance and direct force saturation of the sharp bound.

## Couple energy and angular momentum before bounding their changes

For K0=0, define the scalar

`G_b=E0-L²/(2b²)-Phi(b,t)+alpha_cap*b²/2`.

Its kinetic term is
`K_b=vr²/2+(1-r²/b²)vt²/2`, which is nonnegative for r<=b. Differentiating
the complete expression, including the torque, gives

`G_b'=-m'[h(r)-h(b)]-alpha' r²/2+f.w`,

`w=v-(L cross q)/b²=vr e_r+(1-r²/b²)vt`.

Therefore `|w|²<=2K_b`. The identity is independently checked by differentiating
in six Cartesian phase-space variables with SymPy. Keeping the correlated
work and torque matters: the force that maximizes energy gain need not also
maximize loss of the centrifugal barrier.

The initial upper bound is `G0=F0-L_initial_lower²/(2b²)`, with nominal F0
from the amplitude route. At the outer boundary, the tangential kinetic
term cancels exactly, leaving the lower bound zero. At a>0 the lower bound is

`B_in=-m_max[h(a)-h(b)]+alpha_cap(b²-a²)/2`

`     +ell²(1/a²-1/b²)/2`.

Set `B=min(0,B_in)`, or B=0 when a=0. With
`C=m_max[h(a)-h(b)]`, the square-root comparison from the previous section
applies to G in place of F. This is the implemented `coupled` route.

## Retain the radial dependence of forcing: a stronger barrier comparison

The preceding square-root estimate still pairs the largest speed, possible
near the core, with the force bound epsilon*b at the outer edge. A comparison
that retains r in the force estimate avoids this unnecessary combination.
Until G first reaches B<=0, and while a<=r<=b,

`r² K_b <= r² G + m_max r²[h(r)-h(b)]`

`          <= m_max r - [m_max h(b)-B]r²`

`          <= m_max² / {4[m_max h(b)-B]}`.

The first line discards the nonnegative term
`[alpha_cap*b²-alpha(t)*r²]/2`; the second uses `r²h(r)<=r`; the third is the
global maximum of a concave quadratic. Thus, while G<=B,

`f.w <= epsilon*m_max / sqrt(2[m_max h(b)-B])`.

It follows that the strict inequality

`G0 + Delta_m[h(a)-h(b)]`

`   + epsilon*T*m_max/sqrt(2[m_max h(b)-B]) < B`

excludes a first crossing of G=B, and consequently excludes either radial
boundary crossing. This is the implemented `coupled_barrier` route.
The reasoning is a first-crossing argument, not an assumption that the desired
energy inequality already holds for all time. It remains valid under arbitrary
time-dependent bounded forcing, not only a symmetric tidal tensor. The
remaining angular-momentum budget is needed at the inner boundary only.

Without mass loss, the work estimate has a finite limit as s tends to zero.
That fact alone does not authorize a point-centre model: collision exclusion
must still be established separately. The executed population retains s=.05.

Energy/angular-momentum forbidden regions and barrier arguments have extensive
prior art. This derivation records a useful specialized sufficient condition;
it does not establish its originality. In particular, it is not the classical
three-body Hill criterion, whose energy and angular momentum are conserved
global quantities and whose conclusion is different.

## What ball arithmetic does and does not establish

Candidate sphere radii and all input numbers are interpreted as their exact
binary64 values. `validated.py` recomputes the scalar inequalities with
128-bit Arb ball arithmetic via python-flint 0.9.0. A positive result requires
strictly positive lower bounds on both energy separations and verified
initial containment. The companion force bound is itself recomputed in ball
arithmetic from mass and distance inputs.

This encloses the arithmetic in the sufficient inequalities. It does not
machine-check the mathematical proof, validate a full ODE trajectory, establish
empirical error budgets, or make an unknown future cosmology certain. Unlike
the trajectory audits, a certificate's arithmetic check does not rely on
integrating the future trajectory at all. The distinction is material.
