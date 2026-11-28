# A full-reference-period enclosure of the physical warm source

Research date: 2026-11-14. The original warm widths are unchanged.

Subsequent result: [localized work and angular centering](local_work.md)
extend the physical guarantee to T=4.2. This report preserves the T=2.6
proof and its original arithmetic records.

The physical outer continuum is now enclosed through **T=2.6**, with
every characteristic strictly inside **.25<R<.75**. This exceeds all the
cold small-amplitude reference periods, enclosed in [2.2409787,2.3801689].
The warm source need not be periodic. The previous physical guarantee was
T=1; the intervening T=2.4 simulations were not a continuum certificate.

The proof permits radial stream folding and sharp initial spatial edges.
It uses no numerical trajectory, approximate density, cold ordering, or
error bound for the full-rank reference. It combines the physical conserved
energy with current-work estimates and two strict first-exit barriers.
The bound is intentionally much wider than the numerically observed support.
It is finite-time, model-specific and not an all-future stability theorem.

## 1. Statement and assumptions

Use the previously specified spherical model, in the same dimensionless units:

$$
M_c=M_s=.5,\quad R_c=.2,\quad a=.35,\quad b=.1,\quad \alpha=1,
$$
$$
r_0(s)=a+bs,\quad m(s)=M_c+M_s s,\quad
j(s)=m(s)r_0(s)-\alpha r_0(s)^4,\quad u(s)=.015\sin(2\pi s).
$$

The initial data are R=r0, V=u+eta, J=j+zeta, with eta and zeta independent
uniform variables of half-widths dv=.005 and dj=.0005. J is squared specific
angular momentum and dmu=M_s ds dnu has outer mass M_s. The bounded outer
phase density, rotational averaging and stationary finite core are exactly
those of [the warm-source report](warm_shell_enclosure.md).

**Finite-time criterion.** Choose Rc<A<a<a+b<B and T>0. Define the
coefficients and source initial barrier gaps below. If C(s)>0 for all labels,
J>0 initially, and both gaps are strictly larger than the calculated W(T),
then the self-consistent outer source exists through T and remains in
A<R<B. Its positive and negative gross-current work budgets are each
at most W(T). Hence the same W is a valid input to the existing tracer
confinement criteria. Whole-interval checks establish these hypotheses
for A=.25, B=.75, T=2.4 and T=2.6.

### Local solution and continuation

First solve the bounded outer component with the fixed uniform-core force
and the external acceleration alpha x. Bounded, compact, spherically
symmetric data admit a pointwise strong Lagrangian flow and conserved
energy by established methods. The relevant local existence, continuation
and energy arguments are in Körner–Rein (2021), theorem 2.2 and sections
3.1–3.5. Their theorem does not include our external field or singular
Kurth core unchanged. [Primary text](https://arxiv.org/html/2106.08065v1).

The restricted adaptation is as in the earlier report: the prescribed
core force is globally Lipschitz and alpha x is smooth and Lipschitz.
They add finite constants to local support/flow estimates and cancel in
successive self-field differences. Their time-independent potentials are
included in the conserved outer energy. Bounded phase density is preserved.
The local construction continues whenever position and full velocity
supports stay bounded. No global theorem for arbitrary singular data is
imported. Once the outer source stays above A>Rc, the shell theorem makes
its force zero throughout the core, so the known stationary core is
self-consistent with that outer solution.

Until a first annular exit, angular momentum is bounded by
Jmax<=(Mc+Ms)(a+b)+dj. Therefore

$$|\dot V|\leq J_{\max}/A^3+(M_c+M_s)/A^2+\alpha B.$$

This bounds radial velocity on every finite time interval. Tangential
speed is bounded by sqrt(Jmax)/A. Thus continuation cannot break down
before the first-exit argument can be applied. This coarse velocity bound
is only for continuation, not for the sharp current estimate.

## 2. Physical energy in an inverse-radius displacement

The exact pair-energy identity, valid after reordering, is

$$
E_{\rm exc}=K+\int\left[U_s(R)-U_s(r_0)
+\frac{\zeta}{2}(R^{-2}-r_0^{-2})\right]d\mu+P_{\rm cross},
$$
$$
K=\frac12\int V^2d\mu,\quad
U_s(R)=\frac{j(s)}{2R^2}-\frac{m(s)}R-\frac{\alpha R^2}2,\quad
P_{\rm cross}=\int_{s<s'}[R'^{-1}-R^{-1}]_+\,d\mu d\mu'\geq0.
$$

The initial excitation is exactly

$$E_{\rm exc}=M_s(\epsilon^2/4+d_v^2/6),\qquad\epsilon=.015.$$

Initial angular shifts average to zero. Keeping the potential difference
inside the integral retains correlations formed during evolution. The nonnegative crossing term
comes from the spherical pair kernel 1/max(R,R'), as derived previously.

Set **x=1-r0/R**, a dimensionless inverse-radius displacement. Exact algebra gives

$$
U_s(R)-U_s(r_0)+\frac{\zeta}{2}(R^{-2}-r_0^{-2})
=\frac12\left[\frac{m}{r_0}-\alpha(R+r_0)^2+\frac{\zeta}{r_0^2}\right]x^2
-\frac{\zeta}{r_0^2}x.
$$

Until the first exit define the label-dependent lower coefficient

$$C(s)=\frac{m(s)}{r_0(s)}-\alpha(B+r_0(s))^2-\frac{d_j}{r_0(s)^2}>0.$$

For alpha>=0 this bounds the square coefficient for all A<=R<=B.
Let

$$Q^2=\int C(s)x^2d\mu,\qquad
D^2=\frac{M_s d_j^2}{3}\int_0^1\frac{ds}{r_0(s)^4C(s)}.$$

Weighted Cauchy–Schwarz and Pcross>=0 give the **joint** constraint

$$K+\frac12Q^2-DQ\leq E_{\rm exc}.$$

Consequently

$$0\leq Q\leq Q_*:=D+\sqrt{D^2+2E_{\rm exc}},\qquad
K\leq E_{\rm exc}+DQ-Q^2/2.$$

Keeping the dependence on the same Q matters: the maximum kinetic energy
and maximum displacement cannot be attained simultaneously. No individual
trajectory is bounded directly from this L2 inequality.

## 3. From energy to two signed work budgets

Define the fixed coefficients

$$
I_{4,0}=\int r_0^{-4}d\mu=\frac{M_s}{3b}[a^{-3}-(a+b)^{-3}],
$$
$$
A_1^2=\int\frac{d\mu}{r_0^8C},\qquad
A_3^2=\int\frac{d\mu}{r_0^2C},\qquad
A_2=\sup_s\frac{3+2r_0/A+(r_0/A)^2}{r_0^4C}.
$$

Since x>=xmin=1-r0/A and x<1,

$$
(1-x)^4=1-4x+(6-4x+x^2)x^2,
\qquad 6-4x+x^2\leq6-4x_{\min}+x_{\min}^2.
$$

The latter quadratic decreases for x<2. Weighted Cauchy–Schwarz therefore yields

$$
I_4(t):=\int R^{-4}d\mu\leq I_{4,0}+4A_1Q+A_2Q^2.
$$

Also, with I1(t)=integral R^{-1} dmu,

$$|I_1(0)-I_1(t)|=\left|\int\frac{x}{r_0}d\mu\right|\leq A_3Q_*.$$

Thus an instantaneous absolute-current bound is

$$
\int\frac{|V|}{R^2}d\mu\leq\sqrt{2K I_4}\leq\mathcal J_*,
$$
$$
\mathcal J_*:=\max_{0\leq q\leq Q_*}
\sqrt{2(E_{\rm exc}+Dq-q^2/2)(I_{4,0}+4A_1q+A_2q^2)}.
$$

Finally, I1'=-integral V/R^2 dmu and the positive/negative-part identity imply

$$
\int_0^t\!\int\frac{[\pm V]_+}{R^2}d\mu d\tau
=\frac12\left[\int_0^t\!\int\frac{|V|}{R^2}d\mu d\tau
\ \pm(I_1(0)-I_1(t))\right]
\leq W(t):=\frac{t\mathcal J_*+A_3Q_*}{2}.
$$

Both directions receive the same conservative cap. The net radial current
Jr satisfies integral [±Jr]+/r^2 dr <= integral [±V]+/R^2 dmu; cancellation
between streams can only reduce it. The stationary core has zero net current.
The bound W(0)>0 is harmless but conservative; it explains why this method
can be worse than the earlier transport estimate at very short times.

## 4. The first-exit closure and why it is not circular

For a characteristic with fixed J and either boundary b*=A or b*=B, set

$$
G_{b_*}(t)=\frac{V^2}{2}+\frac{J}{2R^2}-\frac{J}{2b_*^2}
-\int_R^{b_*}\frac{M(t,r)}{r^2}dr+\frac{\alpha}{2}(b_*^2-R^2).
$$

The integral is oriented. Differentiating along the characteristic cancels
the force terms and, using M_t=-Jr, gives

$$\frac{d}{dt}G_{b_*}(t)=\int_R^{b_*}\frac{J_r(t,r)}{r^2}dr.$$

Before an outward exit through B, this is bounded by the positive-current
rate. Before an inward exit through A, it is bounded by the negative-current
rate. Therefore G_A(t)<=G_A(0)+W(t) and G_B(t)<=G_B(0)+W(t).
At a boundary hit, G_b*=V^2/2>=0. If all initial source states satisfy

$$\sup G_A(0)+W(T)<0,\qquad\sup G_B(0)+W(T)<0,$$

neither hit can occur by T. Compact initial support and the continuous
flow ensure an earliest exit is attained if one exists. The continuation
bound in section 1 excludes an earlier loss of the local solution.

The logical order is essential:

1. The source initially lies strictly inside the trial annulus.
2. Energy and current bounds are derived only up to a hypothetical first exit.
3. Strict inequalities contradict that exit, uniformly over all initial states.
4. Only then are the annulus and work cap certified throughout [0,T].

This does not infer pointwise support from average energy alone. Average
energy controls the field's cumulative work, which then bounds every
characteristic through its own barrier. No pre-existing long-time tube is
assumed in the final conclusion.

### Exact initial gaps

For r0 in [a,c], c=a+b and L=M_s/b, the initial Newtonian potential is

$$\Phi_0(r_0)=-\frac{M_c+M_s}{c}-L\log(c/r_0)
-(M_c-La)(r_0^{-1}-c^{-1}).$$

At A it is -Mc/A-L log(c/a), and at B it is -(Mc+Ms)/B. The worst initial
radial kinetic term is (|u(s)|+dv)^2/2. The inward gap uses J=j-dj and the
outward gap uses J=j+dj, because their centrifugal coefficients have
opposite signs. Entire label intervals, including both endpoints, are checked.

## 5. Arithmetic certificate and results

Arb encloses all model inputs, label integrals, supremum coefficients and
initial gaps. The one-dimensional quartic maximum is enclosed on **all**
q-cells in [0,Q*], without trusting a floating optimizer. Every exported
binary64 bound is moved outward and checked in Arb. Failure does not
export a usable `work_upper`, and downstream certification rejects it.

| Case | Label / norm cells | T | W upper, or conditional candidate on failure | Outward margin lower | Result |
|---|---:|---:|---:|---:|---|
| Coarse | 128 / 128 | 2.4 | .057879658 | -.005263 | Unresolved |
| Main | 1024 / 1024 | 2.4 | .057553735 | .0030787517 | Certified |
| 192-bit control | 1024 / 1024 | 2.4 | .057553735 | .0030787517 | Certified |
| Fine | 4096 / 2048 | 2.4 | .057523547 | .0039659642 | Certified |
| Extended | 4096 / 2048 | 2.6 | .061204402 | .0002851094 | Certified |
| Fine extended | 8192 / 4096 | 2.6 | .061196390 | .0004359241 | Certified |
| Longer adverse case | 4096 / 2048 | 2.7 | .063044829 | -.001555318 | Unresolved |

The main and extended inward margins are .0244988782 and .0219442787
(rounded down in the displayed positive margins). Complete bounds and
exact stored endpoints are in the source JSONs. A wider trial outer radius
.9 fails positive coercivity; doubling the kick to .03 fails the first-exit
margin at T=2.4. These are failures of this sufficient criterion, not
evidence of physical escape.

For the extended arithmetic grid, the strict conditional horizon cap is
at least 2.61549148; the finer calculation raises it to 2.62368852.
The floating exploratory optimum is near 2.632. It is not a certificate.
Further refinement of this same estimate will not reach several periods.
The chosen annulus contains a large safety region; the proof does not
assert that the physical source approaches either boundary.

### Tracer consequence and a matched comparison

Apply the already derived classical barrier/travel-time classifier to the
same 2,907 initial tracer states and outer boundary .9:

| Source horizon | Fixed-boundary certificates | Classical certificates |
|---:|---:|---:|
| 1, new source bound | 1,284 | 1,342 |
| 2.4 | 1,246 | 1,248 |
| 2.6 | 1,239 | 1,241 |

The classical test uses 2048 radial cells; at T=2.4, 512 cells give the
same 1,248 membership. At the matched T=1, the previous classical count
was 1,307, with W=.052755402; the new work bound is .031780535 and all
old certificates are retained. At T=.25 the new bound .017973464 is
worse than the previous .011570232. There is no uniform superiority
claim across horizons. Counts are selected grid states, not galaxy
survival fractions. All conclusions are finite-time.

## 6. Independent challenges and reproducibility

The complete suite passes **141 tests**. The separate audit has **353,711
checks**, including an independent symbolic potential factorization,
80-digit coefficient integrals and interval challenges, a separate
high-precision cubic-root optimization of the quartic current bound,
and 59 independent flight-time integrals. The source proof's main and
extended JSONs and the extended classical CSV were recomputed byte for
byte. This is independent code and algebra within the project, not external
mathematical peer review or formal verification in a proof assistant.

Four reordered particle runs and two affine continuous-mass runs reach
T=2.6. Both families have **zero crossings among the 1,241 certified
tracers**, with largest observed radius below .78251. The fine affine
source stays numerically in [.3458273182,.4531055474], its sampled gross
outward work is .028001302, and its absolute energy drift is 7.91e-9.
The fine particle source gives outward work .027995318 and energy drift
3.28e-10. These are adverse numerical checks, not proof inputs. Their
source extrema remain representation-sensitive, especially near sharp
edges, despite much closer agreement in integrated work and tracer maxima.

Source arithmetic, classifications, separate numerical controls, failed
cases, timings, hashes, and the floating candidate search are under
`results/energy_bootstrap/`. The certificate generator never reads the
candidate search or any trajectory. The source calculation itself takes
fractions of a second for the displayed grids; classification and numerical
controls dominate runtime. Concurrent workloads make these diagnostic
timings unsuitable as a controlled performance benchmark.

![Full-period source horizon, work closure and coupled energy budgets](../figures/energy_bootstrap.png)

```bash
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_energy_bootstrap.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_energy_controls.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_energy_affine.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/reproduce_energy_headline.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/audit_energy_bootstrap.py
MPLCONFIGDIR=/tmp/cosmolocal-mpl PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/analyze_energy_bootstrap.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

The existing local python-flint installation is under `tmp/validation`;
omit that component when the declared validation dependency is installed
normally. The exploratory script is optional and is deliberately excluded
from the proof's dependency chain.

## 7. Interpretation and remaining questions

The fixed-width full-reference-period target is now met for this restricted
warm source, with nonempty error-inclusive tracer certificates. The main
advance is closure of the actual self-consistent source, not a new tracer
criterion. The sharp-edge counterexample and the full-rank reference study
remain valid, but this proof bypasses the need for a uniformly accurate
reference trajectory.

Energy conservation, Cauchy–Schwarz, positive/negative-current splitting and
first-exit barriers are established tools. The inverse-radius factorization
and their quantitative combination here are derived and checked; historical
originality remains unverified. This is a stronger, reviewable mathematical
result than the previous numerical reference improvement, not evidence for
a new cosmological effect or a fully reviewed publication.

The next substantive questions are robustness beyond this one initial family
and the accumulation of the work bound over several periods. T=2.7 fails
this enclosure even though numerical trajectories remain confined. The
linear-in-time gross-current budget and the endpoint-moment allowance now
limit the proof; merely increasing arithmetic precision or label cells
will not remove that limitation. The independent external-solver validation
and radVP published-configuration impact study remain separate open work.
No new outreach, public post, PR or paper submission was made.
