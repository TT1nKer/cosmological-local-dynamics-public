# A signed-force enclosure at fixed warm widths

Date: 2026-11-08. This continues the [warm-source report](warm_shell_enclosure.md).
The physical initial distribution is unchanged: radial half-width `.005`,
squared-angular-momentum half-width `.0005`, and coherent kick `.015`.
The new finite-time certificate reaches `T=1`, versus the earlier demonstrated
`T=.25`. The main configuration certifies 1254 of the same 2907 tracer states.
Neither a full radial period nor permanent confinement has been proved.

Follow-up, 2026-11-14: the [classical comparison](classical_comparison.md)
reuses this source proof and work budget, certifying 1307 states at T=1 and
2417 at T=.25. The counts below retain the original fixed-boundary classifier
for reproducibility. Its coverage advantage over a stronger classical
comparator is not supported; the source proof itself is unchanged.

## 1. Scope and the missing sign

Use exactly the prior warm waterbag and finite stationary Kurth core. All
existence, bounded-density transport, spherical symmetry and core-gap
conditions in that report continue to apply. No warm shell ordering is
assumed; enclosed mass is that of the entire evolving warm continuum.
The independent cold reference is ordered on the chosen interval, with
`p=partial_s rc >= p*>0`. Its outer CDF `Fc` is nondecreasing and globally
Lipschitz with constant `L=Ms/p*`, including its constant extensions outside
its support. Define

```
delta=R-rc,   e(t)=sup_labels |delta|,
Fs(r)=j(s)/r^3-m(s)/r^2+alpha r.
```

The coupling bracket is `Fc(R-e)<=Fw(R)<=Fc(R+e)`. Since
`delta-e<=0<=delta+e`, monotonicity and the single Lipschitz constant give

```
m(s)+L(delta-e) <= Mw(R) <= m(s)+L(delta+e).
```

The lower expression may lie below the core mass and the upper one above
total mass; they remain valid inequalities. In particular the *recentered*
mass residual satisfies

```
Mw(R)-m(s)=L delta+q,     |q|<=L e.
```

This is stronger for the intended comparison than discarding the sign and
using `|Mw(R)-m(s)|<=2 L e`. The additional spring is an algebraic rewriting
of a CDF bracket, **not** an assertion that the warm density is constant.
It also avoids differentiating the actual warm CDF or introducing a false
smoothness assumption at a waterbag edge.

## 2. Oscillator equation and nonlinear remainder

Let `r0=a+b s`, retain the already proved cold energy displacement `D(s)`,
and set

```
omega(s)^2 = m(s)/r0^3-4 alpha+L/r0^2.
```

This is a comparison frequency, not the physical radial oscillation frequency.
The exact error equation can be rewritten

```
delta''+omega^2 delta = zeta/r0^3 + g,
delta(0)=0,   delta'(0)=eta.
```

To bound `g`, define `H(r)=Fs'(r)-L/r^2`. If `|delta|<=E`, all intermediate
radii between `rc` and `R` lie above

```
r_-(s,E)=max(r0-D-E, a-E).
```

With outward interval bounds define

```
A(s) >= max_{|x|<=D} |H(r0+x)-H(r0)|,
B0(r)=12 j/r^5-6 m/r^4+4 L/r^3,
B(s,E) >= B0(r_-)+6 L E/r_-^4,
F(s,E)= A E+B E^2/2+L E/r_-^2+3 dj(D+E)/r_-^4.
```

Then `|g|<=F(s,E)`. Indeed the position part is
`Fs(rc+delta)-Fs(rc)-L delta/(rc+delta)^2`; its derivative at zero is
`H(rc)`, and its second derivative is
`B0(rc+delta)-6 L delta/(rc+delta)^4`. The angular remainder is
`zeta[(rc+delta)^(-3)-r0^(-3)]`, bounded by the last term above.

The implementation verifies the sufficient condition `L*j>m^2` on each
whole label cell. It implies that `H` is increasing on positive radii and
that `B0` is positive and decreasing. Thus endpoint evaluation supplies `A`
and the stated upper bound for `B`; no interior sampled extremum is used.
Differences of inverse powers in `H(r0+x)-H(r0)` are factored before interval
evaluation to retain their shared `r0` dependence.

Variation of constants now yields

```
|delta(t,s,eta,zeta)| <=
  dv |sin(omega t)|/omega
  +dj [1-cos(omega t)]/(r0^3 omega^2)
  +integral_0^t |sin(omega(t-u))|/omega * F(s,E(u)) du.
```

Keeping the constant angular forcing inside `1-cos` avoids another unnecessary
absolute-value accumulation. The remaining kernel is still absolute-valued;
long-time phase cancellation has not been fully preserved.

## 3. Verifying the entire continuum and time interval

Partition `[0,T]` into equal cells of width `dt`. Construct nondecreasing
piecewise constant upper values `E_n`. For every complete label cell and every
`t` in time cell `n`, interval arithmetic bounds the two free terms by `b_i,n`.
For earlier cell `j<n`, the time lag lies in
`[(n-j-1)dt,(n-j+1)dt]`; enclose the entire sine kernel there by `K_i,n-j`.
On the same time cell use `|sin(omega tau)|/omega<=tau`, so its integral is
at most `dt^2/2`. Verify the **strict** inequalities

```
b_i,n + dt sum_{j<n} K_i,n-j F_i(E_j)
      + dt^2 F_i(E_n)/2 < E_n
```

for all cells, together with `a-E_n>Rc`. A first-exit argument proves the
supersolution: if the actual error first reaches the assigned envelope, its
integral representation is strictly smaller. Previous time cells have already
been enclosed, and the same-cell contribution is explicitly included.
Monotonicity of the chosen `E_n` prevents an artificial downward envelope jump.
The finite velocity bound follows by differentiating the same representation
and using `|cos|<=1`. The bounded outer solution therefore continues to `T`,
and the strict gap leaves the exact stationary core undisturbed.

Model constants, cold energy/order bounds, complete label/time coefficients,
nonlinear remainder endpoints and strict tests use Arb. Positive history sums
use binary64 arrays with an explicit rounding allowance: for `n<=2^20` terms,
`(1+(2n+8) eps)` exceeds the standard product-plus-reduction error factor;
`1e-300` covers accumulated gradual-underflow errors, and the endpoint is
moved upward by `nextafter`. Inputs must be finite and nonnegative; overflow
raises an exception. The model assumes IEEE round-to-nearest arithmetic and
ordinary floating reductions. Tests compare these sums with 256-bit Arb,
including large dynamic ranges and underflow. There is no Monte Carlo input
to the proof and no use of a sampled trajectory as a certificate input.

The main 256-by-1024 enclosure has

- `p* = .06303653517893043` and `L = 7.931908036835152`;
- `E(T) = .11983572000633815`, enclosing source radii within
  `[.23016427999366182, .5698357200063383]`;
- a minimum strict supersolution margin exceeding `3.31e-10`.

These bounds are quite conservative. That is acceptable for a sufficient
condition but must not be mistaken for measured physical displacement.

## 4. Energy without an unnecessary convexity restriction

The pair-energy identity and nonnegative crossing penalty from the prior
report still apply. Here it helps to use an exact *secant* identity instead
of requiring `Us''>0` throughout a wide annulus. For
`Us(R)=j/(2R^2)-m/R-alpha R^2/2` and `j=m r0-alpha r0^4`,

```
2[Us(R)-Us(r0)]/(R-r0)^2
  = [m/r0-alpha(R+r0)^2]/R^2.
```

The right side also has the correct limit at `R=r0`. It decreases with `R`
whenever `m/r0-alpha r0^2-alpha r0 R>0`; this is checked on every interval.
Using the independently proved radius envelope gives a positive `k_n` with
`Us(R)-Us(r0)>=k_n(R-r0)^2/2`, even where a global lower bound for `Us''`
would be negative. This does not use energy to prove its own support premise.

Write `rmin_n=a-E_n`, `Z2=Ms dj^2/3`, and
`Eexc=Ms(epsilon^2/4+dv^2/6)`. Completing the angular square gives

```
Krad(t) <= K_n=Eexc+Z2/(2 k_n rmin_n^6),
Aabs(T) <= sum_n dt sqrt(2 Ms K_n)/rmin_n^2.
```

The actual positive net-current work is bounded by the gross positive
current, which is at most `Aabs`. The time-dependent energy bounds are
integrated cellwise; substituting only the worst endpoint would be looser.
The main result is `W<=.05275540170978295`, yielding 1254 strict tracer
inequalities at outer boundary `.9` on `[0,1]`.

We also tested a signed endpoint-moment refinement. For `I(t)=integral dmu/R`,

```
integral_0^T integral [V]+/R^2 dmu dt
   = (integral_0^T integral |V|/R^2 dmu dt + I(0)-I(T))/2.
```

The energy inequality bounds the L2 displacement by
`q=(d+sqrt(d^2+2 k Eexc))/k`, where `d=sqrt(Z2)/rmin^3`.
Thus `|I(T)-I(0)|<=sqrt(Ms) q/(rmin a)`. The implementation takes the smaller
of `Aabs` and half the sum of `Aabs` and this moment bound. **This refinement
is worse in the main case** (`.07637` versus `.05276`) and is not credited
with the time extension. Neither formula recovers zero work in a stationary
warm source; both still upper-bound gross current.

## 5. Net-current reconstruction: separate numerical evidence

A second implementation represents each radial stream by affine segments in
its initial mass coordinate. On each segment its radial current has the form
`J_seg(r)=A r+B` on the segment's radial image. Summing all segment currents
before taking the positive part gives a piecewise affine net current. The
weighted integral is analytic after splitting at zero crossings:

```
integral (A r+B)/r^2 dr = A log r-B/r.
```

The gross counterpart instead takes the positive part of each segment before
summing. Folded streams are permitted; a zero-length segment is singular and
rejected. This is a continuous reconstruction of the chosen numerical measure,
not event-by-event variation of an atomic particle CDF. It is exact for the
affine reconstruction in real arithmetic; the implementation uses ordinary
floating point and does not claim a continuum error bound.

A known stationary Kurth source has an even semicircle radial-velocity marginal
`V=sqrt(1-r^2) z`, with density `2 sqrt(1-z^2)/pi` on `[-1,1]`.
Paired velocity nodes cancel the reconstructed net current while leaving
positive gross traffic. Excluding `r<.05`, the exact gross weighted flux is

```
1/2-[a sqrt(1-a^2)+asin(a)]/pi,  a=.05.
```

This is a stationary-current control at one instant, not a new equilibrium or
an evolved warm-waterbag validation. Radial and velocity reconstruction errors
in gross flux remain measurable.

For the actual warm source, a distinct endpoint/trapezoid radial quadrature,
Gauss velocity nodes and self-consistent sorted-mass kick steps provide net
and gross flux histories. Spatial/velocity refinement, fixed-quadrature time
step halving, and output-time refinement are recorded separately. Their
measured net currents **are not substituted into the rigorous tracer test**.

At the finest tested reconstruction the integrated net and gross values are
`.00920295845` and `.00973968849`, a reduction of about 5.51%. Halving the
time step at fixed quadrature changes the net value by `2.4e-9`; halving the
output interval changes it by `4.1e-8`. The finest stream slope reaches about
`-.001744`: numerical folding occurs, which the reconstruction and proof both
permit. An initial artifact-audit assertion that all numerical streams remained
ordered was therefore removed as an inapplicable assumption; the adverse
observation was retained. This does not establish a continuum caustic.

Four separate particle/tracer controls have no crossings among the 1254
certified states and 1499 crossings in the complete grid. The finest sampled
source displacement is about `.0031712`, much smaller than the enclosure;
support extrema remain quadrature-sensitive. Numerical gross work is about
`.0097401`, below the rigorous `.0527555` upper bound. The 256-by-2048 interval
run improves that bound to `.052315991` and certifies 1255 states; increasing
arithmetic precision preserves the corresponding 128-by-1024 count of 1252.
At the matched old `T=.25` horizon the new count is 1320 versus 1319, with
work bounds `.01157024` and `.01199967` respectively.

If a future calculation supplies
`integral |J-Jrec|/r^2 dr <= epsilon(t)`, the 1-Lipschitz property of positive
part would immediately give `W<=integral(Wrec+epsilon) dt`. The missing input
is that weighted continuum-current error, not the algebra of positive parts.

## 6. What has and has not advanced

The fixed-width `T=1` milestone has been reached through the signed CDF
rewriting, oscillator supersolution and secant energy estimate. The earlier
absolute-value comparison fails at the same horizon. Coarse time discretization
can also fail near this threshold; finer or higher-precision runs distinguish
that numerical enclosure loss from the remaining long-time limitation.
The tested `T=1.05`, `1.25` and `2.4` cases are retained even when rejected.
A rejection is not an escape theorem. Around one full reference radial period
(roughly 2.24–2.38 time units), this method still has no positive result.

There is an analytic reason to stop merely refining this scalar comparison.
Freeze the coefficients, omit nonlinear remainders, and write
`omega^2=omega_c^2+B`, with `B=L/r0^2>0`. The signed equation
`y''+omega^2 y=B y`, with initial velocity `dv`, is a bounded oscillator
because `omega_c^2>0`. Its absolute-kernel majorant instead satisfies

```
Y=dv k+B k*Y,       k(t)=|sin(omega t)|/omega.
```

Integrating over one half-period and summing the geometric series gives

```
Khat(lambda)=coth(pi lambda/(2 omega))/(lambda^2+omega^2), lambda>0.
```

`B Khat(lambda)` decreases strictly from infinity to zero, so it equals one
at a unique positive `lambda_*`. The transformed equation has a positive
real pole there. In particular this nonnegative majorant cannot be bounded:
if it were, its Laplace transform at `lambda_*` would be finite, but the
transformed equation would imply `0=dv Khat(lambda_*)>0`. In contrast, keeping
the signed sine kernel gives `dv/(lambda^2+omega_c^2)`, the bounded oscillator.

At the representative radius `.4`, mass `.75`, alpha `1`, `omega_c^2=7.71875`.
For cold CDF slope `5`, Arb brackets the comparison pole at
`[3.0584371641487818,3.0584371641487826]`; for the main proof's slope it is
`[3.9776774404634994,3.9776774404635002]`. These are **comparison poles, not
physical instability rates**. The frozen-coefficient argument neither proves
escape nor rules out a different finite-time proof at `T=2.4`. It identifies
the phase-information loss that an improved long-time argument must address,
even before nonlinear and density-variation errors are added.

The 1254 versus earlier 1319 counts correspond to different horizons and must
not be presented as a same-duration coverage comparison. A matched `T=.25`
run is included separately. No optimized external validated-trajectory or
classical-barrier benchmark has yet been completed; method superiority and
historical originality remain open.

Flow-adapted stability bounds have established prior art, including
[Iacobelli (2022), introduction and sections 2–3](https://link.springer.com/article/10.1007/s00205-021-01705-9).
Waterbag/contour representations also predate this work; see the abstract and
method description of [Colombi and Touma, *Vlasov–Poisson in 1D: waterbags*
(2014)](https://academic.oup.com/mnras/article/441/3/2414/1131192).
The latter was available through search excerpts; a direct page retrieval
failed. No unseen theorem from that paper is used. These sources supply context,
not a proof of the specific estimate here or an originality assessment.

## 7. Reproduction and records

```
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python scripts/run_warm_volterra.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" python scripts/analyze_warm_volterra.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" python scripts/audit_warm_volterra.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

The optional Arb dependency is in the existing `tmp/validation` environment.
Raw interval envelopes, failed cases, all tracer states, particle/flux time
series, source/output hashes and execution logs are retained under
`results/warm_volterra/`. Exploratory float-only comparisons are explicitly
separated from certificate inputs. No external message or submission was made.
