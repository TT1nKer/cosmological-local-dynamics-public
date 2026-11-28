# A finite-time continuum enclosure for a nonhomologous cold source

Date: 2026-11-07. This follows the [sampling-limit audit](variation_sampling.md).
It supplies actual continuum error inputs for a restricted evolving source,
and obtains nonempty confinement certificates after including those errors.
It does **not** validate the earlier interacting-particle simulations.

The main example has a stationary finite core and a continuum of rotating
shells with a radial kick of amplitude 0.015. On dimensionless time [0,4],
Arb verifies a strictly positive shell Jacobian, at least 0.04216489 in the
main run. The time-integrated mass-loss work lies in
[0.03374999, 0.04173361]. Applying its upper endpoint certifies that 1271
of a specified 2907-state tracer grid stay inside radius 0.9 throughout
that interval. These are grid counts, not source mass fractions. The
source itself also stays inside radius 0.45 during the proved interval.

The source is a cold, measure-valued spherical Vlasov model. At a given
shell label, radial velocity and angular-momentum magnitude have zero
dispersion. It is not a smooth six-dimensional distribution, not an
observed galaxy, and not an all-future conclusion. The cold-shell and
Einstein-cluster model classes are established prior art.

## 1. Source and the self-consistency question

Use the existing dimensionless weak-field model with G absorbed and constant
positive cosmological acceleration coefficient alpha=1. The total mass is 1.
The core has mass Mc=1/2 and radius Rc=1/5. It is the known stationary Kurth
ball with Cc=Mc Rc-alpha Rc^4=0.0984. Its density and force are stationary,
and its kinetic and gravitational energies are finite.

For s in [0,1], set

\[
 r_0(s)=a+bs=0.35+0.1s,\quad m(s)=M_c+M_s s=0.5+0.5s,
\]
\[
 j(s)=m(s)r_0(s)-\alpha r_0(s)^4,\qquad
 u(s)=\epsilon\sin(2\pi s),\quad M_s=0.5.
\]

Here j is **squared** specific angular momentum. Shell mass is Ms ds;
positions and tangent directions are distributed with rotational symmetry.
As long as shells stay ordered, the exact radial characteristic equation is

\[
 r_{tt}=F(s,r):=j(s)/r^3-m(s)/r^2+\alpha r,
 \quad r(s,0)=r_0(s),\quad r_t(s,0)=u(s).                 \tag{1}
\]

The enclosed mass label m is constant in (1) only until shell crossing.
It must not be continued as a self-consistent gravitational source after
crossing. This is the premise that the following argument proves on [0,T].

One can first solve the smooth, parameterized ODE family (1) independently.
If r_s>0 and r>Rc are then proved, reconstruct the continuum shell density

\[
 \rho(t,r(s,t))=\frac{M_s}{4\pi r(s,t)^2r_s(s,t)}.          \tag{2}
\]

Its enclosed mass is m(s), so its Poisson force is exactly the one in (1).
Rotationally symmetric pushforward of the initial shell phase-space measure
along these characteristics solves the Vlasov equation in the weak sense.
Thus the verification is an a posteriori self-consistency construction,
not an assumption that sampled particles remain ordered.

The edge labels have u(0)=u(1)=0 and F(s,r0)=0, hence remain exactly at
0.35 and 0.45. With ordering, the core and shells remain disjoint. Outer
shells exert zero force inside the core, so adding them preserves its
stationary phase-space distribution. Their changing spatially constant
potential inside the core does not change that statement. There is no
central point mass or infinite-energy core. Shell speeds and density stay
bounded on the proved interval; their velocity measure remains singular.

Different labels have different u/r0 and generally different oscillation
frequencies, so the source is not an overall rescaling of one equilibrium.

## 2. Energy tube and a continuum no-crossing inequality

Define

\[
 U_s(r)=j(s)/(2r^2)-m(s)/r-\alpha r^2/2,\quad
 \omega(s)^2=m(s)/r_0(s)^3-4\alpha>0.
\]

Then F(s,r0)=0, F_r(s,r0)=-omega^2 and each shell conserves
v^2/2+U_s(r)=u^2/2+U_s(r0). For a label cell, find d>0 and k>0 such that

\[
 -F_r(s,r)\ge k\quad(|r-r_0(s)|\le d),\qquad
 k d^2>u_{\max}^2,
\]

with the whole tube above Rc. Both tube endpoints cost more potential
energy than available kinetic energy, so a first-exit argument gives

\[
 |r-r_0|\le D:=u_{\max}/\sqrt{k}<d,\qquad |v|\le u_{\max}. \tag{3}
\]

The shell need not have a globally coercive potential; local barriers at
the two tube endpoints suffice. This is important for positive alpha.
The implementation checks k using both direct interval evaluation and
the cancellation-preserving bound omega_min^2-Bd, with B>=sup|F_rr|.
Here U_s is the potential of a radial first integral at fixed enclosed-mass
label. It is not the instantaneous full-source potential, since exterior
shells contribute a spatially constant, time-dependent term. The numerical
`max_shell_energy_drift` checks this radial first integral. In the total
shell-energy diagnostic, integrating -m(s)/r(s) against Ms ds counts each
gravitational pair once, including core-shell interactions; adding the
constant core self-energy/kinetic contribution gives total source energy.

Let p=r_s, y=p-b and

\[
 H(s,r)=bF_r(s,r)+F_s(s,r),\quad H(s,r_0)=0.
\]

Differentiating (1), keeping the shell label as the parameter, gives

\[
 y''+\omega^2y=(F_r+\omega^2)y+H(s,r),
 \quad y(0)=0,\quad y'(0)=u'(s).                         \tag{4}
\]

For Z=sqrt(omega^2 y^2+y'^2), direct differentiation gives

\[
 Z'\le\mu Z+H_{\max},\qquad
 \mu=\frac{BD}{2\omega_{\min}},\quad
 H_{\max}\ge D\sup|H_r|.                                \tag{5}
\]

Indeed |y y'|<=Z^2/(2 omega), and the H contribution is at most |H|.
The same inequality holds by continuity at Z=0. Therefore, with
Phi(mu,t)=(exp(mu t)-1)/mu and Phi(0,t)=t,

\[
 p(s,t)\ge b-
 \frac{|u'|_{\max}e^{\mu T}+H_{\max}\Phi(\mu,T)}
 {\omega_{\min}}=:p_*>0.                                \tag{6}
\]

Checking (6) for every label cell proves ordering for all s and t, not
just at cell centers. The parameter derivatives used in this check are

\[
 H_r=bF_{rr}-3j'/r^4+2M_s/r^3,
\]
\[
 H_r(s,r_0)=-M_s/r_0^3+3mb/r_0^4,
 \quad H_{rr}=bF_{rrr}+12j'/r^5-6M_s/r^4.
\]

The smaller of direct and mean-value bounds on |H_r| is used. A negative
p_* means this estimate is inconclusive; it does not prove a crossing.

## 3. Defect enclosure without treating an approximation as exact

The explicit leading terms are

\[
 x_1=\frac{u}{\omega}\sin(\omega t),
 \quad
 x_2=\frac{F_{rr}(s,r_0)u^2}{12\omega^4}
       [3-4\cos(\omega t)+\cos(2\omega t)],
\]

with approximate radius r_app=r0+x1+x2 and velocity its time derivative.
They satisfy x1''+omega^2 x1=0 and
x2''+omega^2 x2=F_rr(s,r0)x1^2/2, with the correct initial data. Let

\[
 X_1=|u|_{\max}/\omega_{\min},\quad
 X_2\ge\frac{2|F_{rr}(s,r_0)|u^2}{3\omega^4},\quad
 X=X_1+X_2<d.
\]

Taylor's theorem encloses the defect r_app''-F(s,r_app) by

\[
 Q_2=|F_{rr}(s,r_0)|_{\max}(X_1X_2+X_2^2/2)
          +\sup|F_{rrr}|X^3/6.                          \tag{7}
\]

For a first-order approximation the alternative is Q1=B X1^2/2.
For e=r-r_app, the mean-value theorem gives e''=A(t)e-defect, where A
is F_r at a point between true and approximate radii. The same norm
calculation as in (5) gives

\[
 \sqrt{\omega^2e^2+e'^2}\le Q\Phi(\mu_e,t),\quad
 \mu_e=\frac{B\max(D,X)}{2\omega_{\min}}.                \tag{8}
\]

Thus (8) supplies continuous-time position and velocity enclosures. It
accounts for the nonlinear omitted terms rather than relying on a small
step-size extrapolation. It is a standard stability/defect argument,
derived here in the oscillator norm; it is not a new norm principle.

## 4. Enclosed positive-current work

The earlier fixed-radius variation budget is

\[
 W(T)=\int_0^{b_{\rm out}}\frac{V^-(m(\cdot,x);[0,T])}{x^2}\,dx.
\]

In this ordered single-radial-stream source, differentiating
m(t,r(s,t))=Mc+Ms s gives m_t=-Ms v/p. Since dr=p ds and the core is
stationary, for b_out>0.45 the exact identity is

\[
 W(T)=M_s\int_0^T\int_0^1\frac{[v(s,t)]_+}{r(s,t)^2}\,ds\,dt. \tag{9}
\]

This is a continuity-equation change of variables. It does not assert
that gross particle crossings equal net continuum flux in a multistream
distribution. That distinction is precisely why the previous stationary
Kurth counterexample does not contradict (9). At each outer-shell radius
here there is one radial velocity, so no hidden inward/outward cancellation.

On each label/time rectangle, interval trigonometry plus (8) encloses r
and v. Intersect these intervals with the energy bounds (3). If their
endpoints are r_-,r_+,v_-,v_+, then

\[
 \frac{[v_-]_+}{r_+^2}\le\frac{[v]_+}{r^2}
                    \le\frac{[v_+]_+}{r_-^2}.            \tag{10}
\]

Summing rectangle areas times (10) is a lower and upper Riemann enclosure
of (9). There is no omitted time quadrature remainder: the entire
rectangle is enclosed. No finite-particle CDF, estimated noise subtraction,
or unproved temporal independence enters the result. This uses direct
current information instead of the endpoint/Lipschitz formula in the
previous report. It supplies error inputs for this special source, not
for arbitrary existing simulation snapshots.

## 5. Finite-time tracer certificate

For a massless tracer with angular momentum squared J and initial radius
r_i<b_out, define

\[
 G_i=\frac{|v_i|^2}{2}-\frac{J}{2b_{\rm out}^2}
     -\int_{r_i}^{b_{\rm out}}\frac{m(0,x)}{x^2}\,dx
     +\frac{\alpha}{2}(b_{\rm out}^2-r_i^2).
\]

The potential-depth integral is elementary for the initial piecewise
mass profile: uniform core, vacuum gap, linearly increasing shell mass,
then constant total mass. Along a tracer while r<b_out,

\[
 \dot G=-\int_r^{b_{\rm out}}\frac{m_t(t,x)}{x^2}\,dx,
 \quad G(t)\le G_i+W(T).
\]

At a first crossing of b_out, G=v_r^2/2>=0. Consequently

\[
                    G_i+W_{\rm upper}(T)<0              \tag{11}
\]

proves r(t)<b_out for all 0<=t<=T. Arb evaluates both the initial integral
and the strict inequality. The tracers have no source backreaction. Their
independent numerical integration is an adverse check, not a premise of
(11). This condition is sufficient, not necessary.

## 6. Executed evidence and failures

All decimal model parameters are read as exact decimal specifications.
The interval computations use python-flint/Arb, normally 128-bit precision.
Stored float upper/lower endpoints are explicitly rounded outward and
checked against their originating Arb balls. This encloses the arithmetic
of the written proof; it is not a formal proof-assistant verification.

Main epsilon=0.015, T=4, second-order approximation:
Table entries are rounded for display; the stored outward-rounded endpoints
are the arithmetic bounds used by the certifier.

| Label cells | Time cells | Proven p lower | Work interval | Certified grid states |
|---:|---:|---:|---:|---:|
| 32 | 64 | 0.0241744 | [0.0228926, 0.0550929] | 1250 |
| 64 | 128 | 0.0354139 | [0.0290496, 0.0469943] | 1262 |
| 128 | 256 | 0.0400097 | [0.0321869, 0.0434259] | 1270 |
| 256 | 512 | 0.0421649 | [0.0337500, 0.0417336] | 1271 |
| 512 | 1024 | 0.0432084 | [0.0345274, 0.0409077] | 1272 |

At 256x512, a first-order approximation gives the wider interval
[0.0200655, 0.0563247] and 1249 labels. The second-order 192-bit calculation
returns the same 1271 labels; its upper work endpoint differs from the
128-bit result by about 4.5e-13. Spatial/time refinement cannot eliminate
the analytic defect bound, which remains conservative.

Independent nonlinear ODE/Gauss/Simpson controls at 128, 256 and 512 label
nodes give work 0.03778850, 0.03778503 and 0.03778416, all inside the
corresponding enclosures. These reference values have no interval error
claim. The last control has sampled min p=0.06431120, maximum second-order
radius discrepancy 3.42e-5 and nonhomologous scale spread about 2.732%.
The main rigorous radius-error bound is about 0.0010272, substantially larger
than the sampled discrepancy; the conservatism is visible, not hidden.

The tracer grid is the Cartesian product of 17 radii from .22 to .72,
19 outward radial speeds from 0 to 1.8, and 9 tangent speeds from .2 to
1.6: 2907 states. Boundary is .9. The main certificate labels 1271 states
(43.72% of this arbitrarily selected grid). The zero-work static comparison
labels 1336; it is a comparison, not the truth for a moving source.
Of the 1271 certified states, 275 start within the evolving shell region;
another 239 start below it and numerically traverse it to radii above .45.
The positive result therefore includes tracers exposed to the changing
interior field, rather than only exterior orbits in a static monopole.

Independent tracer controls use 257/513 source labels and time steps
.002/.001. Both have zero observed boundary violations among certified
states, while 1564 of all 2907 states cross the boundary. The largest
sampled certified radius changes from .815239 to .815426. Thus the grid
contains many actually boundary-crossing trajectories; positivity is not
being demonstrated on an entirely unchallenging set. Sampled agreement
does not replace the continuous proof or establish accuracy of unlabelled
trajectories. Crossing .9 is not itself a proof of eventual escape.

Additional retained outcomes:

- At epsilon=0 the exact work enclosure is [0,0].
- At epsilon=.01 the same method proves ordering and nonzero budgets to
  T=8 and T=12. At T=12, p_*>=.00818565 and W<=.09176649; the independent
  reference work is .07711688. The same grid has 1174 finite-time labels.
- At epsilon=.01,T=20, the sensitivity lower bound is negative. No source
  certificate or work certificate is returned. No crossing is inferred.
- At epsilon=.02,T=4, the lower bound is also negative, despite a positive
  sampled min p about .0524149. This demonstrates a conservative failure.
- At epsilon=.03,T=4, the implemented energy-tube search fails on some
  cells. This is a failure of this sufficient check, not a proof of escape.

The full suite contains 16 interval configurations, five nonlinear source
controls and two tracer controls. These are distinct types of evidence;
131072 rectangles in one proof are not 131072 independent simulations.
The initial suite took 46.54 seconds; a complete repeat took 40.51 seconds
and reproduced the scientific outputs. Regeneration with explicit LF CSV
line endings took 41.52 seconds. All three execution logs are retained;
the final receipt refers to the final runner and stored byte hashes.
Seven added tests check the perturbative equation, Newtonian potential
quadrature, an independently inverted Eulerian mass derivative, nonlinear
trajectory containment, failure rejection, the stationary limit, and precision
stability. The full repository suite passes **106 tests in 12.53 seconds**
with the existing optional Arb dependency loaded. A separate 181-check
artifact audit reconciles hashes, reference containment and classification;
those checks are not additional physical simulations or a formal proof.

![Continuum enclosure and controls](../figures/cold_shell_enclosure.png)

## 7. Prior art and what changed

Cold, rotating spherical systems are long-established. Gair's
[2001 paper](https://arxiv.org/html/gr-qc/0110017v1), especially sections
2, 3.1, the shell-crossing discussion and 3.3, already treats dynamical
angular-momentum shells, a cosmological constant and oscillating clusters.
Its shell-crossing discussion explicitly prevents extrapolating an ordered
oscillation through arbitrarily many cycles with unequal periods. We use a
Newtonian model here and do not claim to rederive the relativistic solution.

Böhmer and Harko's [2007 paper](https://arxiv.org/html/0705.1756v2), section
2, equation (19), gives the Newtonian circular balance including Lambda.
That balance is the origin of our j(s), not a new relation. Their stability
analysis has different approximations and is not used to certify this
finite-amplitude evolution. The 2020 paper
[Einstein clusters as models of inhomogeneous spacetimes](https://link.springer.com/article/10.1140/epjc/s10052-020-7948-0)
also documents the established circular-orbit construction and limitations
of dust descriptions. Reading scopes and retrieval records are retained.

The useful advance in this project is now constructive: a continuously
evolving, nonhomologous, self-consistent source has an explicit finite-time
error enclosure, and the error-inclusive confinement test is nonvacuous.
The previous proof only said what an independently supplied enclosure
would have to contain. Here those inputs are supplied for a narrow source
class without resolving discrete particle crossings.

This is still a restricted methods benchmark. It supplies neither a smooth
Vlasov stability theorem, a multistream/post-crossing error bound, an
observational prediction, nor a historical novelty result. Generalizing
the verified current representation to finite radial velocity dispersion
is the substantive next uncertainty. Merely running more cold-shell grids
would not settle it.

## 8. Reproduction and trace

From the repository root, with the already installed optional dependency:

```bash
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python scripts/run_cold_shell_enclosure.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" python scripts/analyze_cold_shell_enclosure.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" python scripts/audit_cold_shell_enclosure.py
PYTHONPATH="$PWD/tmp/validation:$PWD/src" OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

Model and inequalities: `src/cosmolocal/cold_shells.py`. Raw interval runs,
per-label bounds, source references, tracer states, classifications and
execution hashes: `results/cold_shell_enclosure/`. The source suite receipt
hashes its code and outputs; the analysis/audit records cover derived
artifacts. The research log records the hypothesis, failures and assessment.
