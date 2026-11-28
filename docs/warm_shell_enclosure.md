# A finite-time enclosure with two nonzero velocity widths

Date: 2026-11-07. This extends the [cold-source enclosure](cold_shell_enclosure.md)
to a particular ordinary outer phase-space density. It allows different
radial streams to pass through each other. The useful proved time interval
is much shorter than for the cold source. No general warm stability,
permanent confinement, observational inference or historical priority is claimed.

## 1. Precisely specified source

Keep the stationary finite Kurth core and initial mass labels from the cold
report: `Mc=Ms=.5`, `Rc=.2`, `a=.35`, `b=.1`, `alpha=1`, `epsilon=.015`.
For `s in [0,1]`, write

```
r0(s)=a+b s,   m(s)=Mc+Ms s,
j(s)=m(s)r0(s)-alpha r0(s)^4,   u(s)=epsilon sin(2 pi s).
```

Here `j` is **squared** specific angular momentum. Introduce independent
uniform variables `eta in [-dv,dv]` and `zeta in [-dj,dj]`, and set

```
R(0,s,eta,zeta)=r0(s),  V(0,s,eta,zeta)=u(s)+eta,
J(s,zeta)=j(s)+zeta,
dmu=Ms ds d eta/(2 dv) d zeta/(2 dj).
```

Position directions and tangent-velocity directions are rotationally
invariant. With reduced phase-space volume `4 pi^2 dr dv_r dJ`, the outer
initial density is the constant `Ms/(16 pi^2 b dv dj)` on the indicated
waterbag and zero elsewhere. If both widths are positive and `j>dj`, this
is a bounded, compactly supported density in the full six-dimensional
phase space, with sharp edges. It is not a smooth/C-infinity distribution.
The known core density in phase space is integrable but not bounded; the
core is treated separately below. No delta in radial velocity or angular
momentum remains in the outer source.

The warm evolution is

```
R''=J/R^3-Mw(t,R)/R^2+alpha R,
Mw(t,x)=Mc+integral 1_{R(t,lambda)<=x} dmu(lambda)
```

outside the core. **`Mw(t,R)` is not frozen at `m(s)`.** The initial spatial
mass is unchanged by the two broadenings, which is why the existing tracer
initial-energy calculation can be reused.

## 2. Existence and core consistency

First solve the outer problem with the fixed finite uniform-core force
and the smooth external acceleration `alpha x`. For bounded spherical
initial data, local Lagrangian existence, uniqueness and support continuation
are established methods; see [Körner–Rein (2021), theorem 2.2 and sections
3.1–3.5](https://arxiv.org/html/2106.08065v1). Their stated theorem has no
external alpha term and does not apply directly to the unbounded Kurth
phase density. We use the following restricted adaptation for the bounded
outer component, not their global theorem for the combined source.

The prescribed core force is globally Lipschitz (linear inside its uniform
ball and inverse square outside, continuously matched). Add it and `alpha x`
to every characteristic iteration. On any bounded position/velocity set,
their field-size and Lipschitz constants are finite. The usual local support
majorant becomes, for suitable fixed constants, `R'<=P` and
`P'<=C_f P^2+C_core+alpha R`, which has a positive local existence time.
In successive-field differences the prescribed field cancels; its Lipschitz
constant only adds to the trajectory Gronwall coefficient. Thus the same
spherical iteration converges and continues as long as position and velocity
support stay bounded. Transport preserves the outer L-infinity norm. The
time-independent external potentials enter the conserved energy in the
usual single-counted way.

The strict tube in section 3 bounds the entire support and keeps every outer
particle outside `Rc`. It also bounds full speed because `J` is conserved,
`R` is bounded below and `V` is bounded. Continuation therefore reaches the
specified finite `T`. By the shell theorem, the outer component exerts zero
force inside the core; the known stationary core remains an exact solution.
Adding the two components gives a self-consistent weak Vlasov source. This
is not a theorem about arbitrary singular initial data: the implementation
rejects families with just one zero width; the both-zero case is the already
proved cold source.

## 3. A transport tube that does not forbid warm crossings

Let `rc(t,s)` be the proved ordered cold solution, with `p=partial_s rc>=p*>0`.
Its outer mass CDF, extended as zero below its support and `Ms` above it,
has Lipschitz constant `Lm=Ms/p*`. Its two edges stay fixed, so its support
is in `[a,a+b]`. Couple every warm characteristic to its cold label `s`.
Write `er=sup|R-rc|` and `ev=sup|V-vc|`.

The coupling gives the elementary CDF bracket

```
Mc+Fc(t,x-er) <= Mw(t,x) <= Mc+Fc(t,x+er).
```

At `x=R(t,s,eta,zeta)`, comparison with `Fc(t,rc)=Ms s` yields
`|Mw(t,R)-m(s)|<=2 Lm er`. This uses the extended **outer** CDF; it does not
apply a cold-density bound inside the core. No ordering of the warm labels
is needed.

Choose a trial `h>0` and `a-h>Rc`. Until the first `er=h`, all warm radii are
in `[a-h,a+b+h]`. For the cold labelled radial force
`Fs(r)=j(s)/r^3-m(s)/r^2+alpha r`, enclose
`K0>=sup|partial_r Fs|` on every segment between the cold and warm radii.
Then

```
D+ er <= ev,
D+ ev <= K er+C,
K=K0+2 Lm/(a-h)^2,     C=dj/(a-h)^3,
er(0)=0,               ev(0)<=dv.
```

The nonnegative linear comparison system gives, for `omega=sqrt(K)`,

```
Er(t)=dv sinh(omega t)/omega+C[cosh(omega t)-1]/K,
Ev(t)=dv cosh(omega t)+C sinh(omega t)/omega.
```

If the outward-rounded endpoint satisfies `Er(T)<h`, continuity excludes
the first exit. The full coupled continuum stays in the tube throughout
`[0,T]`. If the test fails, it proves nothing about actual escape or crossing.
The candidate exponential beyond its unverified tube is **not** an actual
error bound; failed scan rows retain it only as a rejection diagnostic.

For short times, tighten the cold sensitivity estimate using its zero initial
position error. If the cold proof has `|y'|<=Z(t)<=U exp(mu t)+H Phi(mu,t)`,
where `y=p-b`, then

```
|y(t)| <= min[Z(t)/omega_min, U Phi(mu,t)+H Psi(mu,t)],
Phi=(exp(mu t)-1)/mu,
Psi=(Phi-t)/mu,
```

with limits `Phi=t`, `Psi=t^2/2` at zero. This only sharpens a cold reference
bound; it imposes no Jacobian condition on the warm solution.

All decimal model inputs, strict inequalities, force constants and entire
label/time rectangles are evaluated with Arb. Binary64 output endpoints
are moved outward and checked in Arb. The warm radius/velocity bounds are
added to the cold analytic approximation and its independently proved defect
bound; sampled ODEs never supply certificate inputs.

## 4. Net outward work versus gross outward current

Let `Jr(t,r)` be the signed radial mass current through radius `r`.
The stationary core contributes zero **net** current, even though its
particles have nonzero gross radial traffic. For the outer component the
continuity equation gives `partial_t Mw=-Jr`. Consequently the work
needed by the relative-energy barrier obeys

```
W(T)=integral_0^T integral_0^bout [Jr(t,r)]+/r^2 dr dt
    <= integral_0^T integral [V(t,lambda)]+/R(t,lambda)^2 dmu dt.
```

For warm streams the inequality need not be equality. At time zero the net
current averages `u+eta` to `u`; its positive part is generally smaller than
the average positive velocity. With `u=0`, the initial net current is zero
while the gross integrand integrated in radius equals `Ms dv/[4a(a+b)]`.
This is an initial identity, not a stationary warm-solution claim.

The code integrates a rigorous upper envelope of the gross current over all
label/time rectangles. The lower bound for **true net work** is zero; a
positive gross lower bound would not provide a true-work lower bound.

## 5. A second bound from spherical pair energy

The angular average of the Newtonian pair kernel is `1/max(R,R')`. Label the
two particles by their initial `s<s'`, including their velocity coordinates.
For every such pair,

```
-1/max(R,R') = -1/R' + [1/R'-1/R]+.
```

Therefore, even after radial reordering, the outer energy is exactly

```
E = integral [V^2/2+j(s)/(2R^2)-m(s)/R-alpha R^2/2] dmu
    + integral zeta/(2R^2) dmu + Pcross,
Pcross = integral_{s<s'} [1/R'-1/R]+ dmu dmu' >=0.
```

The fixed core's own energy is omitted; its interaction with the outer
source is included once in `m(s)`. The diagonal set `s=s'` has zero continuum
measure. This identity is an algebraic rearrangement of the established
spherical pair energy, not a claim to a new energy conservation law.

Let `Us(r)=j(s)/(2r^2)-m(s)/r-alpha r^2/2`. Since `Us'(r0)=0`, if the
validated annulus also gives `Us''>=k>0` on each segment from `r0` to `R`,
then `Us(R)-Us(r0)>=k(R-r0)^2/2`. The initial excitation is

```
Eexc=Ms(epsilon^2/4+dv^2/6).
```

The initially zero-mean angular perturbation gives

```
|zeta [1/(2R^2)-1/(2r0^2)]| <= |zeta| |R-r0|/(a-h)^3.
```

Completing the square and using `integral zeta^2 dmu=Ms dj^2/3` yields

```
Krad=integral V^2/2 dmu
    <= Eexc+Ms dj^2/[6k(a-h)^6] = Kcap.
W(T) <= T sqrt(2 Ms Kcap)/(a-h)^2.
```

The last step is Cauchy–Schwarz plus `[V]+<=|V|`. Use the smaller of this
bound and the transport-current bound. The energy estimate depends on the
independently verified support tube; an L2 energy inequality cannot itself
control the support of an arbitrarily small amount of mass. In particular
it does not bypass the failed long-time test.

## 6. Tracers and observed results

For a massless tracer with initial `(ri,vr,vt)`, squared angular momentum
`J=ri^2 vt^2`, and boundary `bout=.9`, use the earlier exact initial depth:

```
G0=(vr^2+vt^2)/2-J/(2 bout^2)
   -integral_ri^bout M0(x)/x^2 dx+alpha(bout^2-ri^2)/2.
```

If the strict Arb inequality `G0+Wupper<0` holds, the first outward crossing
of `bout` is impossible on `[0,T]`. This is the existing relative-energy
argument with a new, verified source input.

The main broadenings are `dv=.005`, `dj=.0005`, at `T=.25`, `h=.005`.
The radial half-width is one third of the maximum coherent kick. It is an
explicit finite broadening, although the time is only about 0.10–0.12 of
the cold small-amplitude radial period. These are dimensionless model times.

At 128 label cells and 128 time rectangles:

- The cold Jacobian lower bound is `.07638721`.
- The warm displacement envelope is `.004218784<h`; the entire warm outer
  source lies inside `[.3457812,.4542188]`.
- The direct gross-current bound is `.01524664`; the energy bound lowers it
  to `.01199967`. These displayed numbers round up for work upper bounds.
- **1319 of the specified 2907 tracer initial states** satisfy the strict
  finite-time confinement test. These are grid counts, not source fractions.

Independent numerical controls recompute mass after sorting every kick.
They use spherical quadrature shells with a symmetric half-self-force and
Gauss quadrature of both velocity intervals. The three joint refinements use
1152, 6400 and 25088 particles. Gross-work samples approach `.00393155`,
below both bounds; the finest sampled deviation from the cold source is
about `.00130714`, below the continuum envelope. All three controls show zero
crossings among certified tracers and 483 crossings in the full grid.
Their maximum certified radius is about `.792973`. A separate halved-time-step
control checks integration sensitivity at fixed particle quadrature.

Because the horizon is short, also compare an elementary time-of-flight
bound on the same source and initial grid. Until first exit at `.9`,
`|q''|<=A=12.5`: inside the core the maximum gravitational acceleration is
`Mc/Rc^2`; outside it the empty gap and the proved warm inner radius give
the same or a smaller bound, while `alpha r<=.9`. Hence
`|q(t)|<=|q0+t v0|+A t^2/2`. All grid radial velocities are nonnegative, so
the right-hand side increases and an endpoint check suffices. Strict Arb
checks certify **371** states by this comparator, versus **1319** by the
work criterion. This is one elementary baseline, not a benchmark against
an optimized reachability method. Counts at different horizons, including
the earlier cold T=4 result, should not be compared as equal-duration gains.

At `dv=.001,dj=.0001`, the method verifies `T=.35` and `.4`, but the tested
`T=.5,h=.02` fails. At `T=1`, a positive case requires the much smaller
tested widths `1e-7,1e-8`. For the main widths at `T=4`, the exponential
candidate exceeds the trial tube by roughly 24 orders of magnitude.
Numerical long controls remain close to the cold source, but they cannot
replace the rejected proof or establish continuum stability.

Increasing arithmetic precision or spatial/time quadrature does not remove
this exponential amplification. The next material obstacle is the stability
estimate itself, particularly its loss of restoring-force signs and of
velocity cancellation. Larger copies of the same quadrature are not evidence
that this obstacle has been solved.

## 7. Prior art and reproduction

Transport stability methods are established. [Iacobelli (2022), sections
1–3](https://link.springer.com/article/10.1007/s00205-021-01705-9) reviews and
improves Dobrushin/Loeper estimates; theorem 3.1 has bounded-density inputs
for both solutions and is not the annular estimate derived here. The targeted
review does not establish priority for this specific combined benchmark.
This remains a methods result requiring external mathematical review.

```
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python scripts/run_warm_shell_enclosure.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python scripts/analyze_warm_shell_enclosure.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python scripts/audit_warm_shell_enclosure.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

`tmp/validation` contains the optional `python-flint` installation in this
workspace; alternatively install the project's `validation` extra. The
[pre-experiment note](warm_shell_plan.md), code, interval scan, failed cases,
raw controls, execution receipts and figures are retained. No external
message or submission was made for this extension.
