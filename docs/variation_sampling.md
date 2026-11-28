# Particle crossings and noncommuting limits in confinement budgets

Research note, 7 November 2026. This continues the confinement project after
the separate radVP code report. The result concerns estimating a nonlinear
diagnostic from particle data; it is not a new gravitational effect.

## Finding and scope

A stationary continuum equilibrium has zero negative time variation of its
enclosed mass. Nevertheless, taking the time resolution of an empirical
particle count to zero first produces the **gross outward crossing flux**,
which remains positive as the number of particles tends to infinity.
Reversing those limits gives zero. An exact Kurth equilibrium provides a
closed-form counterexample, an explicit joint-limit law, and a direct control
for the mesh diagnostic already used in this project.

The continuum equilibrium and harmonic characteristics are established.
Level-crossing fluxes, Poisson-difference statistics, and the need to refine
particle number together with smoothing width are also established ideas.
The work here derives and tests their quantitative consequence for our
enclosed-mass erosion functional. Historical priority for that application
has not been established.

The experiments use independent characteristics in the exact continuum
field, and therefore eliminate force-integration error. They do not solve
the propagation-of-chaos or a posteriori error problem for an interacting
particle simulation. Sobol controls are reported separately from IID theory.

![Exact-source sampling controls](../figures/variation_sampling.png)

## 1. Exact equilibrium, including a constant cosmological tide

Let total mass be M, radius R, gravitational constant one, and constant tide
alpha. Suppose C = MR - alpha R^4 > 0 and define

\[
 \omega=\sqrt C/R^2=\sqrt{M/R^3-\alpha},\qquad \theta=\omega t.
\]

The stationary rescaled Kurth distribution has uniform density
3M/(4 pi R^3) inside R. In normalized coordinates its characteristics are

\[
 X(\theta)=X_0\cos\theta+V_0\sin\theta,\qquad
 V(\theta)=-X_0\sin\theta+V_0\cos\theta.
\]

The distribution is invariant under this rotation. Physical coordinates
are q=RX and v=(sqrt(C)/R)V. Every characteristic in its support remains
inside R. This statement does not assert nonlinear stability under
perturbations, and no such stability assumption is used below.

An exact reduced sampler draws x=|X| with density 3x^2 on (0,1), independent
w^2 ~ Beta(3/2,1/2) and mu uniform on (-1,1), and sets

\[
 V_r=w\mu\sqrt{1-x^2},\qquad V_t=w\sqrt{1-\mu^2}.
\]

At each fixed x, V_r/sqrt(1-x^2) has the semicircle density
(2/pi)sqrt(1-u^2), -1<u<1. Thus

\[
 \mathbb E[(V_r)_+\mid x]=\frac{2}{3\pi}\sqrt{1-x^2},\qquad
 \mathbb E[V_r^2\mid x]=\frac{1-x^2}{4}.
\]

The normalized outward probability flux per unit theta is therefore

\[
 j(x)=3x^2\mathbb E[(V_r)_+\mid x]
     =\frac2\pi x^2\sqrt{1-x^2},\quad 0<x<1.
\]

The inward flux equals j. Physical outward mass flux is M omega j(x).
The true enclosed mass M x^3 is constant: its negative time variation is
exactly zero, despite the nonzero inward and outward streams.

## 2. Noncommuting limits: a precise statement

Take the first N states of one infinite IID sequence from that equilibrium
and use the exact trajectories.
Let F_N(theta,x)=N^{-1} sum_i 1{|X_i(theta)| <= x}. For K equal time bins over
one radial period P=pi, delta=P/K, define

\[
 L_{N,\delta}(x)=\sum_{k=0}^{K-1}
       [F_N(k\delta,x)-F_N((k+1)\delta,x)]_+.
\]

With probability one there are no simultaneous crossings between different
particles and no tangencies at a fixed interior sphere. Every orbit whose
minimum and maximum radii straddle x crosses outward once per radial period.
Consequently, resolving all events at fixed N gives

\[
 \lim_{\delta\to0}L_{N,\delta}(x)
 =\frac1N\sum_i1\{r_{i,\min}<x<r_{i,\max}\}.
\]

Stationarity, or integration of the outward velocity flux, makes the mean
crossing indicator P j(x). The strong law then gives

\[
 \lim_{N\to\infty}\lim_{\delta\to0}L_{N,\delta}(x)
 =Pj(x)=2x^2\sqrt{1-x^2}>0\quad\text{almost surely}.
\]

For fixed K, the strong law at the finitely many endpoints gives
F_N(k delta,x) -> x^3. Hence

\[
 \lim_{\delta\to0}\lim_{N\to\infty}L_{N,\delta}(x)=0.
\]

These are temporal variations of an enclosed-mass function. They are not
claims about total-variation distance between phase-space probability
measures. A downward jump of F_N is correctly counted; the error is treating
the resulting gross-crossing functional as a converged estimate of the
continuum net-loss functional.

## 3. Joint-limit law and a sufficient consistency condition

In a single time bin, a particle has endpoint indicators differing by +1,
-1 or zero. Stationarity gives equal probabilities p_delta for the two
nonzero cases. Multiple crossings within a bin can cancel, but

\[
 p_\delta/\delta\longrightarrow j(x),\qquad
 p_\delta\le j(x)\delta.
\]

The second inequality follows because endpoint departure requires an
outward crossing; the first is the usual local crossing-flux limit. For
the explicit smooth harmonic trajectories, grazing orbits do not alter
the first-order term. More explicitly, a crossing orbit spends an interval
of width w in the exterior during its phase period pi. Conditional on its
orbit shape, stationarity makes its phase uniform. For delta<=pi/2 its
endpoint-departure probability is min(delta,w,pi-w)/pi. Dividing by delta
and applying dominated convergence gives the crossing probability/pi=j.

If N delta -> kappa in (0,infinity), the two endpoint-change counts converge
jointly to independent Poisson variables of mean lambda=kappa j. Their
difference D is symmetric Skellam. The binwise second moment remains bounded,
so the positive-part expectations also converge. Stationarity, without any
assumption of independence between time bins, gives

\[
 \lim\frac{\mathbb E L_{N,\delta}}P
  =j(x)e^{-2\kappa j(x)}[I_0(2\kappa j(x))+I_1(2\kappa j(x))].
\]

To verify the moment formula directly, the Skellam series yields
E[D_+] = exp(-2 lambda) sum_{k>=1} k I_k(2 lambda).
The Bessel recurrence k I_k(z)=(z/2)(I_{k-1}(z)-I_{k+1}(z)) telescopes,
giving lambda exp(-2 lambda)(I_0(2 lambda)+I_1(2 lambda)). This is a standard
distribution identity applied here, not a new probability distribution.

As kappa decreases to zero the rate tends to j; as kappa increases it is
asymptotic to sqrt(j/(pi kappa)). More generally, the exact multinomial
variance gives, for all N and delta,

\[
 \frac{\mathbb E L_{N,\delta}}P
 \le \sqrt{\frac{j(x)}{2N\delta}}.
\]

Indeed, the signed count D has mean zero and variance 2N p_delta, so
E[D_+]=E|D|/2 <= sqrt(2N p_delta)/2. Therefore **N delta -> infinity is a
sufficient condition for convergence to zero in L1 and in probability**
at a fixed interior radius in this experiment. When delta -> 0 with
N delta approaching a finite positive constant, the nonzero expectation
and the bound 0<=L<=1 rule out convergence in probability to zero.

This proves an expectation law, not an almost-sure deterministic correction
for every run. The IID law must not be applied unmodified to weighted,
quiet-start, Sobol, correlated, or interacting samples.

## 4. Consequence for the radial work budget

For an event-resolved period, the normalized erosion-work functional is

\[
 W_N=\int_0^1\frac{L_{N,0}(x)}{x^2}\,dx
     =\frac1N\sum_i\left(\frac1{r_{i,\min}}-\frac1{r_{i,\max}}\right).
\]

Tonelli's theorem and the flux formula give the finite expectation

\[
 \mathbb E W_N=\pi\int_0^1\frac{j(x)}{x^2}\,dx=\frac\pi2.
\]

Thus W_N -> pi/2 almost surely by the strong law, although the continuum
erosion-work functional is zero. Restoring dimensions, the artificial
event-resolved work per radial period is pi M/(2R), and its expected rate
is M sqrt(C)/(2R^3). On an annulus a<=x<=b<=1 it is instead

\[
 [x\sqrt{1-x^2}+\arcsin x]_a^b.
\]

There is a further statistical restriction: **the origin-integrated
single-particle work has infinite IID variance**. To see this, restrict
initial radius to a fixed interval away from zero, radial velocity to a
small interval, and tangential velocity to (0,epsilon). In that compact
interior part of the Kurth support the reduced measure is proportional to
V_t dV_t times a bounded positive density, so this event has probability
at least c epsilon^2. Meanwhile r_max stays bounded below and
r_min=|X wedge V|/r_max <= V_t. Its work exceeds 1/epsilon minus a fixed
constant. Therefore the work tail is bounded below by c'/y^2, which makes
its second moment diverge. Its finite mean still permits the strong law.

Ordinary root-N confidence reasoning for that untruncated work is unjustified.
The raw replicate means are retained, but only empirical replicate spread
is reported for the origin integral; it is not labeled a valid population
standard error. The a=0.1 annular control is bounded and does have finite
variance. This restriction is derived, not inferred from a noisy tail fit.

## 5. The actual CIC mesh: an independent spatial counterpart

At a radial grid boundary x, away from the origin, the repository's
cloud-in-cell mass deposition has exactly the single-particle enclosed-mass
kernel clip((x+h/2-r)/h,0,1). Hence its outward signed current is

\[
 J_{N,h}=\frac1{Nh}\sum_i V_{r,i}1\{|r_i-x|<h/2\}.
\]

At equilibrium E J=0. For IID particles and a shell wholly inside (0,1),

\[
 \operatorname{Var}J_{N,h}
 =\frac1{Nh^2}\int_{x-h/2}^{x+h/2}\frac34 r^2(1-r^2)\,dr
 =\frac{[r^3/4-3r^5/20]_{x-h/2}^{x+h/2}}{Nh^2}.
\]

Symmetry gives E[J_+]=E|J|/2 <= sqrt(Var J)/2. By stationarity,
the expected continuous-time negative variation over P is P E[J_+].
Thus Nh -> infinity is sufficient to remove this local artificial budget.
For many particles in the shell, the Gaussian prediction is
E[J_+] approximately sqrt(Var J/(2 pi)), with leading dependence
sqrt(3x^2(1-x^2)/(8 pi Nh)). This Gaussian formula is an approximation,
whereas the variance identity and the upper bound are exact under IID
sampling. Mesh width h is normalized by R here.

Unit checks differentiate the **existing RadialMassMesh implementation** on
exact harmonic trajectories and recover this current, rather than merely
testing a duplicate kernel implementation. The N h condition is consistent
with established PIC smoothing/noise theory. It is not claimed as a new
general convergence theorem for PIC.

## 6. Executed results

The exact-source sweep uses N=256, 1024, 4096, 16384, 65536, 262144;
four interior radii; 24 independent IID seeds and 24 independent Sobol
scrambles at each N; ten temporal sampling choices. Its 11,520 rows reuse
each particle sample for several diagnostics and are **not 11,520 independent
physical simulations**. There are 288 particle samples and 36,864 current
measurements from 512 independent IID ensembles at each of six N values,
with shared samples across radius/width choices. The whole sweep took
72.55 seconds in the recorded environment.

At x=0.5, one radial period, IID means are:

| N | bins sqrt(N) | bins N | bins N^2 | true continuum |
|---:|---:|---:|---:|---:|
| 256 | 0.096029 | 0.302734 | 0.424154 | 0 |
| 4,096 | 0.045807 | 0.303945 | 0.433309 | 0 |
| 262,144 | 0.016419 | 0.304259 | 0.432688 | 0 |

The exact event-first limit is sqrt(3)/4 = 0.4330127. The consistent path's
last-four-resolution log slope is -0.2464, close to the predicted -1/4;
this is a descriptive slope, not an independent discovery or a fitted law
used in the prediction. Across 84 IID groups with N>=4096 and delta<=0.02,
the no-fit Poisson prediction has RMS discrepancy 0.001476 times the gross
crossing loss, and maximum discrepancy 0.004529 times that loss. These
compare replicate means to an asymptotic formula; they are not rigorous
finite-N error guarantees.

Meanwhile the maximum CDF error over nine specified phases decreases
from 0.06827 to 0.002261 for IID samples and from 0.03074 to 0.0003707 for
Sobol samples. Better density quadrature does not cure the event-first
erosion functional: the largest Sobol sample still gives 0.433006 at x=0.5.
The origin-integrated IID event-work mean at the largest N is 1.570825,
compared with pi/2 = 1.570796; its infinite variance prohibits attaching an
ordinary population SEM to that agreement.

For the CIC derivative at x=0.5, N=262144, the mean positive current is
0.002433 for fixed h=1/64, 0.006563 for h=N^(-1/2), and 0.096361 for h=2/N.
The last path keeps Nh fixed and does not remove the artificial rate.
The corresponding standard errors across 512 IID ensembles are 0.000151,
0.000430 and 0.007582. They quantify sample-mean uncertainty, not errors
in an individual confinement certificate.

The direct control using the project's original diagnostic is recorded
separately in results/variation_sampling/stationary_mesh/. It uses exact
stationary trajectories with R=0.4, C=0.3744, alpha=1, horizon T=4, and
separate time, space, particle-number and seed changes. All continuum
characteristics remain inside 0.4, safely within the diagnostic barrier 0.6.
The six runs took 390.03 seconds in total. Here h and dt are physical model
units, whereas the preceding analysis uses normalized radius and phase.

| Control | N | h / dt | max sampled mesh CDF error | inferred work, T=4 | variation labels | coherent labels |
|---|---:|---|---:|---:|---:|---:|
| Baseline | 32768 | .002 / .001 | .001917 | 2.86342 | 81.56% | 49.08% |
| Half dt | 32768 | .002 / .0005 | .001917 | 2.96130 | 79.26% | 49.08% |
| Half h | 32768 | .001 / .001 | .001213 | 3.68776 | 55.06% | 49.16% |
| Twice N | 65536 | .002 / .001 | .001893 | 2.19101 | 93.72% | 54.55% |
| Combined refinement | 65536 | .001 / .0005 | .000968 | 3.06428 | 76.66% | 56.94% |
| Second fine seed | 65536 | .001 / .0005 | .000963 | 3.04901 | 77.35% | 57.38% |

The true continuum work and coherent residual are zero in every row.
Halving radial spacing improves the sampled density error while increasing
the inferred work and reducing variation labels from 81.56% to 55.06%.
Halving only the time interval also makes the variation diagnostic worse.
Doubling only the particle number helps. These are sampling/deposition
effects, with no orbit integration or physical escape to explain them.

The coherent diagnostic is not immune: its sampled mass fractions are
49.08%-57.38%, below the variation fractions in all six controls. Its initial
coverage is already slightly below 100% because the implemented annular grid
excludes some low-angular-momentum states; its subsequent decline comes
from reconstructed-source error. Thus even a perfectly matched *continuum*
reference does not make its sampled bound universally better. Fixed-width
CIC also introduces a spatial bias, so these changes cannot all be identified
with IID counting noise alone. No noise-floor subtraction was applied.

These are losses of sufficient labels, not false declarations of escape.
All observed candidate-violation counts are zero, and all exact trajectories
remain confined independently of either diagnostic. The analytical breathing
example in the earlier report still defeats finite cumulative variation even
without particle noise; these stationary controls reveal a separate numerical
obstruction and constrain how much to infer from candidate-count comparisons.

![Actual diagnostic on exact stationary trajectories](../figures/stationary_mesh_noise.png)

## 7. What a defensible continuum upper bound would require

Simply subtracting the expected noise floor is not a valid upper bound.
Nor is making snapshots sparse: genuine inward and outward motion can
cancel within a bin. A useful deterministic statement makes the missing
information explicit.

Suppose, at a fixed radius, |m(t_k)-mhat_k|<=epsilon_k, and m' is
L_k-Lipschitz on each interval of width delta_k. Then

\[
 V^-(m;[0,T])\le\sum_k
  [\widehat m_k-\widehat m_{k+1}+\epsilon_k+\epsilon_{k+1}]_+
  +\frac16\sum_k L_k\delta_k^2.
\]

For proof, put g=m' and gbar=delta^(-1) integral g in one interval.
The difference between its true negative variation and its net endpoint
decrease is

\[
 \frac12\left(\int|g|-\left|\int g\right|\right)
 \le\frac12\int|g-\bar g|
 \le\frac{L}{2\delta}\int\!\int|t-s|\,dt\,ds
 =\frac{L\delta^2}{6}.
\]

Endpoint error bounds then give the displayed estimate. The constant is
sufficient; no optimality claim is made. Tests include complete oscillations
hidden between identical endpoints and deliberately perturbed observations.
The formula is a real-arithmetic theorem; the implementation is not an
outward-rounded interval certificate.

For IID exact characteristics, Hoeffding plus a union bound at K+1 endpoints
gives epsilon = M sqrt(log(2(K+1)/eta)/(2N)) with probability at least
1-eta. No temporal independence is needed. In a smooth problem, balancing
the O(epsilon/delta) observation term against O(L delta) temporal enclosure
suggests delta of order (log N/N)^(1/4), with a constant depending on the
physical regularity bounds. This conservative upper-bound balance differs
from estimating a mean noise floor. Here it is a conditional construction,
not a demonstrated useful certificate for the earlier self-consistent runs.

The remaining physical task is to obtain justified endpoint mass errors and
temporal regularity for an evolving, interacting source. An IID formula for
oracle trajectories does not provide those inputs. Without temporal
regularity, even exact endpoint values can hide arbitrarily many oscillations;
finite snapshots alone cannot bound the continuous-time variation.

The Lipschitz-derivative premise also needs care at moving compact-support
edges: a breathing sharp-edged uniform ball need not have a continuous time
derivative of enclosed mass at the crossing time. A valid alternative, when
m is absolutely continuous and g=m' has bounded variation Q_k on each interval, is a temporal remainder
delta_k Q_k/4. Indeed the same double-integral argument gives
integral integral |g(t)-g(s)| <= 2 integral (u-a)(b-u) |dg|(u)
<= delta_k^2 Q_k/2. This includes jumps, but the Q_k inputs still require
independent justification. No regularity constant is silently inferred from
a finite particle trace.

## 8. Prior art, interpretation, and next decision

- The source is the established Kurth equilibrium; see [Kunze's analysis](https://arxiv.org/abs/2107.01541).
- [Campos Pinto et al., introduction](https://arxiv.org/html/1211.5047v2)
  already distinguish smooth particle convergence from weak convergence and
  require increasing overlap for smooth estimates. Particle noise and joint
  smoothing refinement are not discoveries here.
- [Wilhelm and Kirchhart, sections 1–3](https://arxiv.org/html/2202.11078v3)
  discuss noise from quadrature-based particle reconstruction and motivate
  interpolation. Their method has not been implemented or benchmarked here.
- [Deluzet, Guillet and Narski, section 2.1.3](https://arxiv.org/html/2607.19898)
  explicitly separate smoothing bias and IID statistical variance. Their
  stochastic framework is relevant background, not a proof that numerical
  particles remain independent in our runs.
- [Skellam (1946)](https://doi.org/10.1111/j.2397-2335.1946.tb04670.x)
  is the original distribution reference. Bibliographic metadata was checked;
  the moment identity above is independently derived and checked by summing
  two Poisson distributions. The original one-page paper was not fully read.

The established noise mechanisms substantially limit any novelty claim.
The useful new project result is the explicit failure of a particular
confinement-budget estimator, with its exact flux constant, temporal
joint-limit curve, spatial-current counterpart, and uncertainty restriction
at the origin. This sharpens the interpretation of the earlier kinetic
comparison. Its noise-free breathing counterexample remains valid; its
finite-particle candidate fractions remain diagnostics.

This is suitable material for a focused numerical-methods investigation,
not yet a submission-ready original-physics paper. A stronger contribution
needs either a useful verified continuum/source enclosure or a documented
downstream decision that this correction changes. More stationary samples
would not answer that remaining question.

## Reproduction

```bash
python -m pytest -q tests/test_variation_sampling.py
OPENBLAS_NUM_THREADS=1 python scripts/run_variation_sampling.py
OPENBLAS_NUM_THREADS=1 python scripts/run_stationary_mesh_control.py
python scripts/analyze_variation_sampling.py
python scripts/audit_variation_sampling.py
```

Raw CSVs, independent-seed identifiers, execution receipts, source/data
hashes and aggregate uncertainty are under results/variation_sampling/.
The stationary mesh run is a separate experiment and has its own receipt.
