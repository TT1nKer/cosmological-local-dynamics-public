# Escape driven by a permanently confined periodic source

2026-11-14. This investigation replaces another small extension of the warm
time horizon with a test of a proposed long-time shortcut. It gives an
explicit interval-validated counterexample and an analytical small-amplitude
existence result. The mechanism is established time-dependent gravitational
energy transfer; historical priority for the formulation below is unverified.

**A source can remain permanently confined, repeat its potential exactly,
and eject a tracer that would be permanently confined in every frozen
snapshot of that source.** The statement concerns a massless tracer in an
exact self-consistent source. It does not establish instability or escape of
the source's own particles, nor escape of the separate warm waterbag whose
current guarantee remains [T=4.2](local_work.md).

## 1. Exact source and concrete result

Use the known Kurth scaling family reviewed and checked in
[finite_profiles.md](finite_profiles.md), with M=alpha=1 and

\[
 \ddot R=C/R^3-1/R^2+R,\quad C=234/625,\qquad
 e_s=\dot R^2/2+C/(2R^2)-1/R-R^2/2=-41581/30000.
\]

Start at the lower turning point a with zero scale velocity. The four
distinct roots of

\[
 P(R)=R^4+2e_s R^2+2R-C
      =(R-a)(b-R)(c-R)(R-d)
\]

are d<0<a<b<c, with b=12/25 exactly. Sign brackets exhausting the quartic
degree and the one-dimensional energy integral prove periodic motion
between a and b. All occupied source characteristics stay inside R(t) by
the established scaled harmonic invariant. No particle simulation is needed
for the source's all-future confinement. Its distribution has the Kurth
integrable phase-space singularity; it is not a generic smooth galaxy.

The tracer has conserved squared angular momentum J and obeys

\[
 \ddot r=J/r^3-r/\max(r,R(t))^3+r.
\]

Choose the exact rational initial data r0=3/5, v0=-1/10, J=1/10. Outside
the source the effective potential is

\[
 V_J(r)=J/(2r^2)-1/r-r^2/2.
\]

Let r_s be its outer local maximum and B=V_J(r_s). The following numbers are
displayed approximations to the stored Arb enclosures, not exact decimals.

| Quantity | Value |
|---|---:|
| Source minimum a | 0.3457129607197168 |
| Source maximum b | 0.48, exact |
| Source period | 1.971675282759155 |
| Initial tracer energy E0 | -1.702777777777778 |
| Exterior saddle energy B | -1.448188192184878 |
| Initial barrier margin B-E0 | 0.2545895855928998 |
| First inward source crossing | t=0.3905268224527735 |
| First outward source crossing | t=0.9125570055408524 |
| Energy after that crossing | -1.377485590069097 |
| Net energy gain | 0.3252921877086808 |
| Excess above escape barrier | 0.0707026021157809 |

Initially r0>b and r0<r_s. For **every fixed radius Rf in [a,b]**, the
same initial state has the same exterior energy E0<B and cannot cross r_s
in the corresponding static uniform-ball potential. J>0 also excludes
central collision. Thus each frozen comparison is an all-future statement,
not a finite numerical classification. Here “every frozen snapshot” always
means restarting from this same initial state, not freezing at the evolved
tracer state after it has already gained energy.

The evolving source gives the opposite fate. After the first outward
crossing, the tracer cannot be recaptured by the moving source; section 2
proves this. Its exterior energy exceeds B, its radial velocity is positive,
and it therefore escapes to infinity. At a fixed radius the source potential
returns to its original value every period, including after the tracer has
irreversibly acquired enough energy to leave.

This is not a finely tuned single orbit. Every initial state in

\[
 r_0\in[.599,.601],\quad v_0\in[-.101,-.099],\quad
 J\in[.099,.101]
\]

has both frozen-snapshot confinement and actual escape. Whole-cell interval
quadrature at 4,096 cells gives uniform lower margins

\[
 B-E_0>0.2487193,\quad E_{\rm out}-B>0.0337231,\quad
 v_{\rm min,out}-\max|\dot R|>0.8444749.
\]

These are enclosures of the **entire three-dimensional box**, not inference
from its sampled corners. Angular orientations may be chosen arbitrarily
by spherical symmetry. The proof does not interpret this box as a physical
population fraction or add its mass to the source.

## 2. Proof by quadrature and exact interior motion

Introduce an increasing source phase phi by

\[
 R(\phi)=a+(b-a)\sin^2\phi,
\quad {dt\over d\phi}={2R\over\sqrt{(c-R)(R-d)}},
\quad {d\theta\over d\phi}={2\sqrt C\over R\sqrt{(c-R)(R-d)}}.
\]

The source starts at phi=0; its first maximum is at pi/2. These integrands
are regular at both turning points. For the initial inward exterior orbit,

\[
 t_{\rm ext}(r)=\int_r^{r_0}{dx\over\sqrt{2(E_0-V_J(x))}}.
\]

The entry equation is t(phi)=t_ext(R(phi)). Source radius and time increase,
while t_ext(R(phi)) decreases on this branch. V'_J>0 on the relevant
pre-entry segment ensures the inward tracer does not turn. Strict interval
signs at two phase endpoints therefore enclose the unique first contact.
Indeterminate signs are never treated as positive or negative.

At entry define normalized vectors X=q/R and
V=(R qdot-Rdot q)/sqrt(C). Choose the radial direction as the first axis.
Then X=(1,0), V=(p,sqrt(J/C)), where

\[
 p={R_i(v_i-\dot R_i)\over\sqrt C}<0.
\]

While inside the ball, X'=omega V, V'=-omega X, with omega=sqrt(C)/R^2.
Consequently

\[
 |X(\vartheta)|^2=\cos^2\vartheta+
 2p\cos\vartheta\sin\vartheta+(p^2+J/C)\sin^2\vartheta.
\]

The first positive return to |X|=1 has

\[
 \Delta\theta=\operatorname{atan2}(-2p,p^2+J/C-1)\in(0,\pi).
\]

For every intermediate angle |X|<1, so using the interior force is
self-consistent. At this return X dot V=-p. Solve the strictly increasing
equation theta(phi_out)-theta(phi_in)=Delta theta and evaluate

\[
 v_{\rm out}=\dot R_{\rm out}-{\sqrt C\over R_{\rm out}}p,
\quad E_{\rm out}=v_{\rm out}^2/2+V_J(R_{\rm out}).
\]

There remains a real logical obligation: an outward surface crossing does
not by itself guarantee that the source will never catch up. Here V_J is
increasing between the exit radius and b. A putative exterior continuation
therefore has speed at least sqrt(2(E_out-V_J(b))). The maximum source speed
is exactly sqrt(719/15000), since the scale potential reaches its minimum
at R=2/5. The strict speed margin above prevents a first recapture until
the tracer reaches b. Beyond b the source is always interior. E_out>B
and positive radial velocity then give an all-future exterior solution,
with speed at least sqrt(2(E_out-B))>0. This proves unbounded radius.

For singleton data, Arb complex quadrature is used with the analytic flag
forwarded to every square root. For parameter boxes a separate elementary
real interval integral covers every cell of u in [0,1]. Its exterior-flight
integrand uses x=r0-(r0-R)u and the identity

\[
 2(E_0-V_J(x))=v_0^2+2(r_0-x)
 \left[{1\over r_0x}-{J(r_0+x)\over2r_0^2x^2}-{r_0+x\over2}\right].
\]

This retains cancellation at x=r0 without replacing uncertain parameters
by their centers. Time and angle at interval endpoints are enclosed using
their monotonicity. Floating solver trajectories are absent from this proof.

## 3. Arbitrarily small periodic oscillations can suffice near the barrier

The finite example has a substantial source amplitude. A separate analytic
argument establishes an existence result at arbitrarily small amplitudes.
It does **not** say that a fixed deeply bound orbit escapes under arbitrarily
small changes, or that every phase ejects particles.

**Proposition.** Fix M>0, alpha>0 and an equilibrium radius R_* satisfying
M/R_*^3>4 alpha. Set C=M R_*-alpha R_*^4 and choose 0<J<C. Let r_s>R_*
be the outer maximum of V_J=J/(2r^2)-M/r-alpha r^2/2, and B=V_J(r_s).
Choose any launch radius r0 between R_* and r_s. There exist arbitrarily
small nonconstant periodic Kurth oscillations about R_*, and inward launches
at r0 with energy below B, such that the tracer escapes after one passage
through the source. The same launch is confined in every frozen potential
encountered by that source. The source's own distribution remains confined.

Here is the proof, including the smallness quantifier.

The source's linear frequency and the interior harmonic frequency are

\[
 \Omega^2=M/R_*^3-4\alpha>0,\qquad
 \omega^2=M/R_*^3-\alpha,\qquad 0<\Omega<\omega.
\]

For the unperturbed critical orbit of energy B, center time at pericentre.
Its passage inside the stationary source is

\[
 r_h^2(t)={F-D\cos(2\omega t)\over\omega^2},\quad
 F=B+{3M\over2R_*},\quad D=\sqrt{F^2-\omega^2J},
\]
\[
 |t|<\tau={1\over2\omega}
 \arccos{F-\omega^2R_*^2\over D}< {\pi\over2\omega}.
\]

Since J<C, V'_J(R_*)>0 and B>V_J(R_*). Entry and exit are transverse and
the pericentre is positive. Let t_p be the critical orbit's pericentre time
measured from the specified launch. Choose the exact source initial data

\[
 R_\epsilon(0)=R_*+\epsilon\sin(-\Omega t_p),\qquad
 \dot R_\epsilon(0)=\epsilon\Omega\cos(-\Omega t_p).
\]

The scale potential has a strict local minimum at R_*. Its energy is
e_min+Omega^2 epsilon^2/2+O(epsilon^3), so for every sufficiently small
epsilon>0 this is a nonconstant permanently confined periodic source.
Smooth dependence of its scalar ODE gives, on the finite passage interval,
R_epsilon(t)=R_*+epsilon sin(Omega(t-t_p))+O(epsilon^2), with the analogous
velocity expansion. No sinusoidal forcing is substituted for the exact
nonlinear source.

The potential's scale derivative is the continuous function

\[
 g(r)=\partial_R\Phi(r;R_*)=
 {3M\over2R_*^2}\left(1-{r^2\over R_*^2}\right)_+.
\]

For any fixed kappa>0 choose the incoming velocity so its initial exterior
energy is E_epsilon=B-kappa epsilon. The exact energy-work identity,
continuous dependence and the transverse surface crossings give

\[
 E_{\rm out}-E_\epsilon
 =\epsilon\mathcal A+o(\epsilon),\qquad
 \mathcal A=\Omega\int_{-\tau}^{\tau}
 g(r_h(t))\cos(\Omega t)\,dt>0.
\]

Positivity is analytic: g is positive in the interior of the passage and
Omega tau<pi/2. The force is continuous and locally Lipschitz jointly in
r,R away from zero; its derivatives may jump at the surface. The work
integrand g is continuous and vanishes at that surface. One may therefore
apply dominated convergence on a fixed finite time window containing the
passage to obtain the displayed o(epsilon) statement. No differentiability
of the force across the edge or infinite-time interchange is assumed.

Set kappa=A/2. Then E_out-B=epsilon A/2+o(epsilon)>0 for all sufficiently
small positive epsilon. Initially E_epsilon<B and r0 is outside the entire
source excursion, so all the frozen launches are confined. The outgoing
critical speed at R_* is nonzero, while the source speed is O(epsilon).
Continuous dependence on the finite outbound segment gives no recapture
before a fixed radius strictly between R_* and r_s. Thereafter the source
is interior forever and the positive exterior energy margin proves escape.
This completes the existence argument. It supplies no numerical upper
threshold epsilon_0 for its remainder.

For M=alpha=1, R_*=.4, J=.1, r0=.6, independently checked values are

\[
 \Omega\tau=0.7089188173680396,\qquad
 \mathcal A=6.8745232155810666,\qquad
 t_p=0.4166822473866405.
\]

The integral also has an elementary closed form. With
g0=(3M/(2R_*^2))(1-F/(omega^2 R_*^2)) and
g1=3M D/(2 omega^2 R_*^4),

\[
 \mathcal A=2g_0\sin(\Omega\tau)+\Omega g_1
 \left[{\sin((2\omega-\Omega)\tau)\over2\omega-\Omega}
       +{\sin((2\omega+\Omega)\tau)\over2\omega+\Omega}\right].
\]

Reversing the source's small oscillation phase changes the leading work to
-epsilon A. That only predicts cooling on this passage; it is not a proof
of later retention. An analogous argument at alpha=0 uses the escape energy
B=0 at infinity and Omega=omega; positivity still holds. Thus the underlying
mechanism does not require cosmological repulsion. Positive alpha provides
the finite exterior escape saddle in the specific examples studied here.

## 4. Attempts to break the result

The complete suite passes **159 tests**. The independent audit passes **222
checks**. Singleton, full-box and small-amplitude-coefficient JSON outputs
were regenerated byte for byte; no tolerance-based comparison was substituted.

- **Independent arithmetic:** 128- and 192-bit enclosures give the same
  classifications. Singleton analytic quadrature and whole-cell real
  quadrature agree. Doubling box cells to 8,192 preserves its strict margins.
- **Failure controls:** a 16-cell box enclosure and a five-times-wider
  unsplit box fail the sufficient test. Neither is labeled a dynamical
  failure. There is no midpoint fallback.
- **Independent equations:** DOP853, tighter DOP853, implicit Radau and a
  Cartesian implementation agree with the analytic crossing and outgoing
  energy. The representative tracer reaches r=1.1 at t about 2.110384673;
  this numerical time is illustrative and is not needed by the proof.
- **Whole-box challenges:** 27 independently integrated grid/corner states
  all escape and lie within the certified exit enclosures. Three frozen
  source controls remain inside the outer saddle; their permanent retention
  follows from the static energy argument, not these finite runs.
- **Small-amplitude falsification:** for epsilon .01 down to .000625,
  gain/epsilon approaches +6.8745232 in the chosen phase and -6.8745232 in
  the reversed phase. The five positive values are 7.04719, 6.96660, 6.92191,
  6.89854 and 6.88661. Positive-phase launches all have positive first-exit
  excess; reverse-phase launches have negative excess. The measured remainder
  divided by epsilon squared stays bounded in this scan. This supports the
  derivation but is not an explicit remainder proof.
- **Independent work audit:** mpmath quadrature of the actual interior path
  reproduces the energy gain without using the endpoint reflection formula
  as the work integrand. A separate time integral checks the small-amplitude
  coefficient against its closed form. Stored input/output hashes are checked.

The initial test run had one failed assertion: a hand-chosen lower bound
for the critical orbit's edge kinetic energy was 1, while its value is
about .81931. The test was corrected to .8. This did not change the source,
certificate or proof. The failed log is retained. Exploratory un-factored
box flight-time expressions also lost cancellation and produced unusable
enclosures; production uses the factored identity in section 2.

![Periodic source, one-pass escape, and the small-amplitude limit](../figures/periodic_escape.png)

## 5. What changes in the research direction

The invalid shortcut is now precise: replacing the time history by a bounded
radius range, or by the zero net change of potential over a source period,
does not preserve all initially frozen-bound tracer orbits. The trajectory
samples different radii at different phases; work along it is not the
potential change at a fixed radius. Small amplitude alone cannot give a
uniform guarantee extending all the way to the escape boundary.

This does not refute the earlier sufficient work bounds, the coherent
interior invariant, energy-Casimir stability, or every possible bound using
time cancellation. Nor does it show that the specific warm source ejects
mass. It does eliminate a tempting overgeneralization before investing in
a universal long-time proof built on it.

The more consequential next target is a **phase-dependent retention/escape
map with a controlled error**, and then its persistence when the source
departs from exact Kurth scaling or the tracer has nonzero backreaction.
The explicit one-pass map here is a baseline for that question. No finite
tracer mass, generic source stability, observed galaxy population, resonance
locking or chaotic invariant set has been established.

The broad mechanism predates this project. Joyce, Marcos and Sylos Labini
describe particles gaining energy while traversing a re-expanding central
core in [their 2009 collapse study](https://arxiv.org/abs/0811.2752).
Levin et al. discuss density oscillations, particle-wave energy transfer and
core-halo formation in [their review](https://arxiv.org/abs/1310.1078).
These are sufficient to reject a “first discovery of gravitational pumping”
claim. This finite-pass argument does not require demonstrated parametric
resonance. The exact Kurth family is also established prior work, as reviewed
by [Kunze](https://arxiv.org/html/2107.01541v1).

The present contribution to the repository is the explicit all-frozen-bound
versus actual-escape construction, its entire-box arithmetic certificate,
and the quantified first-order existence argument. Publication potential is
at most a mathematical/verification note pending a focused priority review,
external checking and an application beyond this special source.

## Reproduction

```bash
PYTHONPATH=tmp/validation:src python scripts/run_periodic_escape.py
python scripts/check_periodic_escape.py
python scripts/audit_periodic_escape.py
MPLCONFIGDIR=/tmp/cosmolocal-mpl python scripts/plot_periodic_escape.py
PYTHONPATH=tmp/validation:src python -m pytest -q
python scripts/update_manifest.py
```

The optional python-flint dependency is in ignored tmp/validation. Inputs,
proof balls, independent quadratures, solver controls, rejected enclosures,
execution receipts and logs are in [results/periodic_escape](../results/periodic_escape/README.md).
