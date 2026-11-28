# Localized current extends the physical warm-source proof to T=4.2

Research date: 2026-11-14. The previous [energy bootstrap](energy_bootstrap.md)
certified T=2.6. This extension certifies **T=4.2** for exactly the same
initial warm source, with radial velocity half-width .005 and squared-angular-
momentum half-width .0005. No computed trajectory enters the source proof.

Every characteristic stays inside its specified label band's barriers;
their union is contained in **.246<R<.767**. Labels are initial data, not
current radial ranks: streams may fold and pass through one another.
T=4.2 is about 1.76–1.87 cold small-amplitude reference periods. It does
**not** complete two periods for the entire cold reference, and the warm
source is not asserted to be periodic. All units are the existing model's
dimensionless units.

The extension retains two pieces of information previously discarded:

1. The initially symmetric angular shift can be centered exactly in the
   conserved-energy inequality, even after radius and angular shift correlate.
2. A characteristic staying above a fixed radius d can only receive the
   relevant field work from currents at radii above d. Charging all source
   current to every characteristic was unnecessarily conservative.

## Model and conditional energy

The model and the restricted outer-solution existence/continuation argument
are those in [the previous proof](energy_bootstrap.md#1-statement-and-assumptions):
Mc=Ms=.5, Rc=.2, r0=.35+.1s, m=.5+.5s, alpha=1,
j=m r0-r0^4, u=.015 sin(2 pi s). Initially R=r0, V=u+eta,
J=j+zeta. Eta and zeta are independent uniform shifts with the half-widths
above; dmu=Ms ds dnu.

Partition the initial label interval into 32 closed bands, with fixed
barriers A_i<r0<B_i. Adjacent band closures overlap only at an endpoint;
checking both there is harmless. The saved decimal choices are in
`results/local_work/trial_bands.json`. They were chosen by floating
exploration and then verified from scratch in Arb. They are not assumptions
about the evolved source and need not form nonoverlapping radial annuli.

Until a hypothetical first exit from any band, put

$$
x=1-r_0/R,\quad
C(s)=m/r_0-\alpha(B_i+r_0)^2-d_j/r_0^2>0,\quad
\delta(s,\zeta)=\frac{\zeta}{r_0^2C(s)}.
$$

The exact pair-energy identity has a nonnegative crossing term. The same
factorization as before yields

$$K+\frac12\int Cx^2d\mu-\int\frac{\zeta x}{r_0^2}d\mu\le E_0,
\qquad E_0=M_s(\epsilon^2/4+d_v^2/6).$$

Complete the square instead of bounding the angular linear term by its
absolute value:

$$
K+\tfrac12 q^2\le E_c:=E_0+\tfrac12 D^2,\qquad
q^2=\int C(x-\delta)^2d\mu,\qquad
D^2=\int C\delta^2d\mu
=\frac{M_s d_j^2}{3}\int_0^1\frac{ds}{r_0^4C}.
$$

Thus 0<=q<=q*=sqrt(2Ec). The shift delta retains its initial uniform
distribution conditional on s, so its mean is zero and its variance is
d(s)^2/3, where d(s)=dj/(r0^2 C). This statement does not require x and
delta to remain independent. Main-grid upper bounds are Ec=3.107952756e-5
and q*=.007884101415.

## A localized fourth moment

For a fixed cut d define I4,d=integral 1_{R>d} R^-4 dmu. Cauchy–Schwarz gives

$$\int_{R>d}\frac{|V|}{R^2}d\mu\le\sqrt{2K I_{4,d}}.$$

For any gamma>0, construct a label-wise bound H_gamma such that

$$\mathbf1_{R>d}R^{-4}\le\gamma C(x-\delta)^2+H_\gamma(s,\delta).$$

With p=r0^-4, xmin=1-r0/d and k=p(6-4xmin+xmin^2), the polynomial identity

$$(1-x)^4=1-4x+(6-4x+x^2)x^2$$

implies R^-4<=p-4px+kx^2 whenever R>d. This uses x>=xmin and x<1;
the coefficient 6-4x+x^2 decreases on that whole range. Choose gamma with
h=gamma C-k>0. Subtracting the cost leaves the concave quadratic

$$p-\gamma C\delta^2+(2\gamma C\delta-4p)x-hx^2.$$

Its maximum on x>=xmin is obtained at the vertex or at xmin. For R<=d,
zero is a safe additional intercept. The implementation encloses its
uniform-angular-shift average in three cases:

- If r0>=d, use the unrestricted maximum. It is positive since k>=6p,
  and its exact averaged value is
  $$p+4p^2/h+(\gamma Ck/h)d(s)^2/3.$$
- If xmin>d(s), every admissible x exceeds every angular shift, so the
  largest shift +d(s) gives a pointwise upper bound; use its vertex or
  boundary maximum, clipped below at zero.
- Near or across the sharp cut, use H=d^-4. This deliberately avoids an
  invalid branch decision at the spatial edge.

Let F_gamma be the integral of this averaged intercept. Then

$$I_{4,d}\le\min_\gamma[\gamma q^2+F_\gamma],\qquad
J_d=\max_{0\le q\le q_*}
\sqrt{2(E_c-q^2/2)\min_\gamma(\gamma q^2+F_\gamma)}.$$

Only positive, explicitly checked multipliers are used. Taking a minimum
over valid upper bounds is valid; neither an optimizer nor sampled q values
are trusted. Every q-cell and every initial label cell is interval-covered.

## Two signed budgets from a clipped inverse radius

Define the clipped moment

$$I_d(t)=\int\min(d^{-1},R^{-1})d\mu.$$

It is absolutely continuous along the flow and has derivative
I_d'=-integral 1_{R>d} V/R^2 dmu almost everywhere. Level crossings of the
cut cause no missing jump term because the clipping function is continuous.
Therefore

$$\int_0^t\int_{R>d}\frac{[\pm V]_+}{R^2}d\mu d\tau
=\tfrac12\left[\int_0^t\int_{R>d}\frac{|V|}{R^2}d\mu d\tau
\ \pm(I_d(0)-I_d(t))\right].$$

The endpoint moments also retain angular centering. For the outward sign,
the per-label difference is

$$g(x)=\frac{\max(x,x_{\min})-\max(0,x_{\min})}{r_0}.$$

For lambda>0 the exact unconstrained quadratic-cost conjugate is

$$\sup_x\{g(x)-\lambda C(x-\delta)^2\}
=\frac{\min(x_{\min},0)}{r_0}
+\left[\frac{1}{4\lambda Cr_0^2}-\frac{x_{\min}}{r_0}
+\frac{\delta}{r_0}\right]_+.$$

The average of [a+v]+ for uniform v in [-w,w] equals a if a>=w, zero if
a<=-w, and (a+w)^2/(4w) otherwise. Integrating this expression gives

$$I_d(0)-I_d(t)\le P_d:=\min_\lambda\left[\lambda q_*^2+\int H_\lambda d\mu\right].$$

For the inward sign, labels initially below d cannot increase their clipped
moment. Above d the increase is at most -x/r0; the angular mean cancels:

$$I_d(t)-I_d(0)\le N_d:=q_*\left(\int_{r_0>d}\frac{d\mu}{r_0^2C}\right)^{1/2}.$$

Hence W_d^+(T)=(T J_d+P_d)/2 and W_d^-(T)=(T J_d+N_d)/2 bound the two
localized gross-current budgets. Net-current cancellation only improves them.

## Closing all physical bands without circularity

For a characteristic in band i and either boundary b=A_i or B_i, use the
same relative energy G_b as before. Exactly,

$$G_b'=\int_R^b J_r(t,r)r^{-2}dr.$$

Before a first exit, A_i<R<B_i. The outward derivative is bounded by the
positive current above A_i; the inward derivative is bounded by the negative
current above A_i. At a boundary hit, G_b=V^2/2>=0. Thus

$$\sup G_{A_i}(0)+W^-_{A_i}(T)<0,\qquad
\sup G_{B_i}(0)+W^+_{A_i}(T)<0$$

for every band exclude the earliest hit. Finite band count and compact
initial support give an attained first exit if any exists. The previous
finite-velocity continuation argument applies with Amin=.246 and Bmax=.767.
The stationary core remains self-consistent because Amin>Rc. Only after
closing this argument do we export a physical-source certificate.

No L-infinity support conclusion is inferred directly from an average norm.
The energy controls the field work; the individual barriers control support.

## Global work exported to the tracer classifier

The localized source budgets cannot be substituted into a generic tracer
test without a proved tracer lower radius. Instead export a separate global
bound. Set Amin=min A_i and

$$k_0=\frac{3+2r_0/A_{\min}+(r_0/A_{\min})^2}{r_0^4},\quad
A_2=\sup_s k_0/C,\quad S=\int k_0\delta^2d\mu,$$
$$A_1^2=\int(r_0^8C)^{-1}d\mu,\qquad
A_3^2=\int(r_0^2C)^{-1}d\mu,\qquad I_{4,0}=\int r_0^{-4}d\mu.$$

The angular mean cancels in the linear inverse-radius terms. Triangle and
Cauchy–Schwarz inequalities for the remaining square give

$$I_4(t)\le I_{4,0}+4A_1q+(\sqrt{A_2}q+\sqrt S)^2.$$

Maximize sqrt(2(Ec-q^2/2)I4_bound(q)) on all q-cells to obtain Jglobal.
The unclipped inverse-radius change is at most A3 q*, so

$$W_{\rm global}(T)=\tfrac12(TJ_{\rm global}+A_3q_*).$$

This global work is exported only after all source bands close. Failed
source checks have no `work_upper` and the existing classifier rejects them.

## Results and limits

The main run uses 64 label cells per band (2048 total), 512 norm cells and
128-bit Arb arithmetic. Its smallest inward and outward margins are
.00757378457 and .00067849032. Doubling both cell counts gives
.00787528828 and .00101134519; a 192-bit control preserves the decisions.
The coarse 16/128 run fails, so the successful enclosure is not automatic.

The same trial bands also pass T=4.2 with dv=.0052 and dj=.00052, a 4%
increase in both widths. Raising the kick to .0155 fails these chosen
barriers. T=4.5 and T=4.8 fail as well. These failures do not establish
physical escape or an impossibility theorem for better bounds.

An ablation is informative: the global work cap is .08218889323, exceeding
the smallest outward initial gap .06190450527. Applying that global work
to every band fails, even after the other improvements. Localized work
is needed for this demonstrated result.

For tracers we conservatively export a separate **global** signed work cap,
derived from the centered energy and the uncut fourth moment. The existing
classical classifier then certifies **1196 of 2907** initial states inside
radius .9 through T=4.2. Both 1024 and 2048 radial cells give the same count.
At matched T=2.6 the count is **1255**, versus the prior 1241, with global
work .05356385059 versus .06120440105. These are selected states, not mass
fractions, galaxy survival rates or all-future guarantees.

The remaining limitation is still a work budget growing linearly with time.
This extension recovers spatial localization and angular centering; it does
not prove damping or cancellation across arbitrarily many oscillations.
Historical originality and external mathematical review remain open.

## Verification and numerical challenges

The complete suite passes **152 tests**. A separate audit passes **52,717
checks**: 80-digit coefficient integrals and barrier challenges, independent
piecewise-quadratic maxima of the current envelope, adaptive integration of
the clipped-moment conjugate, and direct quartic stationary-point challenges.
For the independent clipped-moment integration, every enclosure slack is
over ten times the quadrature error estimate. This is internal independent
computation, not external peer review or proof-assistant verification.

The main source JSON and T=4.2 tracer CSV reproduce byte for byte. The exact
decimal dual inputs are stored in the top-level `gammas` list; individual
intercepts also show Arb's rendered balls, which are displays rather than
new exact inputs. The audit resolves each display to its unique saved input.

Four numerical controls complete T=4.2. Among the 1196 classically certified
states, all four have zero outward crossings of .9 and maximum radius below
.762105. All 2907-state grids contain crossings, so the controls are not
trivial universally confined examples.

| Solver | Label / velocity nodes per axis | dt | Source min / max radius | Gross outward work | Max absolute energy drift |
|---|---:|---:|---:|---:|---:|
| Particle | 256 / 5 | .0005 | .3477830 / .4519424 | .041155061 | 1.33e-9 |
| Particle | 512 / 7 | .00025 | .3467960 / .4524848 | .041217340 | 3.31e-10 |
| Affine mass | 256 / 5 | .0005 | .3458045 / .4531223 | .041207587 | 1.85e-8 |
| Affine mass | 512 / 7 | .00025 | .3457093 / .4531055 | .041218948 | 1.31e-8 |

Affine velocity grids also include zero-weight endpoint probes. Those runs
remain inside every sampled label's band, with minimum margin above .055726.
The source extrema remain representation-sensitive; close agreement in
integrated work does not establish a converged continuum support boundary.
These computed trajectories and sampled integrals are challenges, never
proof inputs. The figure's blue source spread is a final-time snapshot,
whereas the green band barriers apply throughout [0,4.2].

![Physical label barriers, localized work and centered energy](../figures/local_work.png)

## Relation to established work

Energy methods and quadratic dual bounds are established techniques. The
construction here is a checked combination for this restricted initial family.
[Hadžić, Rein, Schrecker and Straub (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12271275/)
study a linear damping/oscillation dichotomy for particular polytropic shells
with fixed angular-momentum modulus and a central point mass. Their result
does not apply directly to this nonlinear warm waterbag with an alpha*r
force. In particular, it supplies no justification for assuming our source
damps. [Rein (2002)](https://arxiv.org/abs/math-ph/0105017) gives established
energy-Casimir context; only its abstract and metadata were rechecked here,
and no theorem from it is imported into this proof.

## Reproduction

Use the pinned environment, with `PYTHONPATH=tmp/validation:src` if python-flint
is installed in the existing local validation directory. Production proof
inputs are only the model, trial bands, multipliers and arithmetic settings.

```bash
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_local_work.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/reproduce_local_work.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_local_controls.py --solver particle --level medium
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_local_controls.py --solver particle --level fine
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_local_controls.py --solver affine --level medium
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_local_controls.py --solver affine --level fine
python scripts/assemble_local_controls.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/audit_local_work.py
MPLCONFIGDIR=/tmp/cosmolocal-mpl PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/analyze_local_work.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

Scripts, per-case receipts, rejected cases and full bounds are in
`results/local_work/`. An initial combined numerical job ended with signal
15 after two cases; its partial log is retained, and only separately completed
and hash-checked jobs enter the assembled validation results. No new external
message, public issue, PR or paper submission was made.

The exploratory `centered_exploration_superseded.log` predates correction
of a sharp-cut branch: choosing the largest angular shift is not valid when
xmin<=d(s). The corrected exploration and the production proof use the
universal d^-4 intercept there. The superseded values are not certificates.
