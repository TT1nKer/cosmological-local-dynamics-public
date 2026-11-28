# A falsifiable population law and the next physical test

2026-11-17. This extends the [single-pass counterexample](periodic_escape.md)
from selected orbits to an incoming ensemble. It separates a model-specific
asymptotic derivation, new floating experiments, and a broader unproved
hypothesis. No astronomical observations are fitted here.

## 1. Main hypothesis and what would make it consequential

**A coherent source oscillation can cause a nonzero first-pass loss of
near-barrier particles even when their arrival phases are uniform and the
mean first-order energy gain is zero. The leading loss exponent is set by
the incoming energy distribution at the escape boundary.**

The restricted exact-source result below follows from the previous work
integral. The consequential open hypothesis is persistence, with a modified
coefficient, for smooth self-consistent sources with velocity dispersion
and small but nonzero escaping-component mass. Those changes must be tested;
the Kurth source's own particles are not the incoming test ensemble.

This is not a claim that arbitrary oscillations evaporate every system, or
that a uniform phase average represents a thermodynamic equilibrium. The
incoming ensemble is one-sided in energy: it initially contains particles
below the barrier and no incoming unbound reservoir to balance their loss.

## 2. Quantitative prediction without fitting a coefficient

Use M=alpha=1, R*=.4, J=.1, launch radius r0=.6 and the outer barrier B from
the earlier report. Let epsilon be the source's upper-turning-radius excess,
so every phase uses the **same** source orbit with Rmax=R*+epsilon. Define
phase phi so the small-amplitude source displacement during the critical
passage is epsilon sin(Omega(t-tp)+phi). An exact time shift of this orbit
implements phi; the source energy is not separately adjusted at each phase.

Let delta=B-Ein>=0. For delta=epsilon*kappa with bounded kappa, the
finite-passage work expansion is uniform in kappa and phase:

\[
 \Delta E=\epsilon A\cos\phi+o(\epsilon),\qquad
 A=6.8745232155810666.
\]

The coefficient is read from the **previous**, independently validated
critical-orbit integral, not fitted to the new experiment. The sine term
vanishes because the critical passage and its work kernel are even about
pericentre. Thus <Delta E>/epsilon tends to zero under uniform phase, but
escape depends on the positive tail, not on that mean.

For initial deficit delta=q*A*epsilon, 0<q<1, the limiting first-pass
escape probability over uniform phase is

\[
 P_1(q)={\arccos q\over\pi}.
\]

In particular **q=1/2 predicts one third**, rather than zero or one half.
For q>1 the limiting fraction is zero. Failure on the first pass does not
mean permanent retention; later encounters are deliberately not counted.

Now specify the probability density of energy deficit **on the incoming
launch surface**, independent of arrival phase:

\[
 h(\delta)=c\delta^\beta+o(\delta^\beta),\qquad \beta>-1.
\]

For a fixed energy interval on which the unperturbed passage is transverse
and has uniformly finite duration, the leading first-pass fraction is

\[
 F_1(\epsilon)= {c(A\epsilon)^{\beta+1}\over\beta+1}
 K_{\beta+1}+o(\epsilon^{\beta+1}),\quad
 K_p={\Gamma((p+1)/2)\over2\sqrt\pi\Gamma((p+2)/2)}.
\]

For the normalized experiment h(delta)=(beta+1)delta^beta/D^(beta+1),
0<=delta<=D=.2, this becomes

\[
 F_1\sim K_{\beta+1}(A\epsilon/D)^{\beta+1}.
\]

Predicted exponents are 1, 2, 3 for beta=0, 1, 2 respectively, with
K1=1/pi, K2=1/4 and K3=2/(3pi). The initial energy distribution and its
support D are fixed while epsilon decreases. Only the particles capable
of crossing the barrier occupy a shrinking layer of width O(epsilon).

### Why the asymptotic integration is legitimate in this model

The exact source family is a small periodic perturbation of a strict scale
potential minimum. Its displacement and speed have uniform first-order
expansions on a finite passage window, uniformly over the phase circle.
The source force is locally Lipschitz and the work kernel is continuous
and zero at the ball surface. Transverse entry/exit and finite-window
continuous dependence therefore make the o(epsilon) work remainder uniform
for bounded delta/epsilon. The outgoing critical speed is positive, so
the no-recapture argument from the earlier report also holds uniformly
for the positive-work near-barrier launches.

On the full fixed launch interval [0,D], the static incoming speed and
surface-crossing speed stay bounded away from zero. Compactness gives a
uniform finite first-passage window for sufficiently small epsilon. The
bounded work kernel and source speed O(epsilon) then give |Delta E|<=K
epsilon uniformly. No first-pass escapes occur at delta>K epsilon.
Rescale delta=epsilon*x. The escape indicator converges except on
x=A*cos(phi), a set of measure zero. An integrable multiple of x^beta on
a bounded x interval dominates the weighted integral, giving the formula.
This supplies an asymptotic argument, **not an explicit finite-epsilon
remainder or an interval certificate for the new phase/population map**.

The measure qualification matters. h here is an incoming launch/flux
distribution; it is not automatically a galaxy's phase-space distribution
function or a distribution of particles sampled at one arbitrary time.
Converting those measures requires orbital residence-time factors. No
galactic mass-loss rate follows from these formulae alone.

## 3. Pre-specified numerical challenges

The runner and parameter choices were written before inspecting the new
results. Amplitudes are .01, .005, .0025, .00125, .000625. Each uses 128
equally spaced source phases, seven near-boundary scaled deficits, and
nine nodes spanning the remaining fixed energy interval. Extra root solves
locate the first-pass energy threshold and the phase-window boundaries.

For each phase, the deficit grid must show no positive gap above the
proposed boundary layer. Monotonicity is checked numerically; it is not
claimed as a separate analytic theorem. The beta=0,1,2 population estimates
integrate the numerically found threshold over phase, with 64-versus-128
phase comparison. A missed island between samples is a numerical limitation.

Checks that can reject this model-level prediction:

- Delta E/epsilon fails to approach A*cos(phi) on the full phase grid.
- The mean Delta E/epsilon fails to approach zero, or an O(1) sine harmonic
  remains after using the specified phase convention.
- The q=.25,.5,.75 escape fractions fail to approach acos(q)/pi.
- The normalized population fractions fail to approach the predicted
  coefficients/exponents as amplitude decreases and resolution increases.
- A putative first-pass escape lacks an outgoing speed margin preventing
  source recapture, or its energy gain fails the independent work integral.

Selected cases use tighter DOP853 tolerances, implicit Radau and independent
Cartesian equations. Unit tests also include a frozen source, whose work
vanishes. Numerical failure of an asymptotic trend at large amplitude alone
would not falsify a sufficiently-small-amplitude statement.

### Executed results

10,674 floating first-pass solves plus 24 independent-method controls were
completed in approximately 263 seconds. This includes threshold and phase
root finding; it is not 10,674 independent physical experiments or a
randomly selected population. All phases at each amplitude share one
source energy. No coefficients were fitted to obtain the predictions.

| epsilon | q=1/2 escape fraction | beta=0 fraction | beta=1 fraction | beta=2 fraction |
|---|---:|---:|---:|---:|
| .01 | .3266422982 | .1062213845 | .02799161262 | .007975635398 |
| .005 | .3300352348 | .05389992171 | .007188935997 | .001036368437 |
| .0025 | .3316965095 | .02714834743 | .001821514397 | .0001320769502 |
| .00125 | .3325180256 | .01362389114 | .0004584383374 | .00001666992436 |
| .000625 | .3329264629 | .006824389059 | .0001149935801 | .000002093826216 |

The q=1/2 limit is 1/3. The beta columns concern the fixed incoming density
on [0,.2] and have different limits (zero), not a third of every population.
The last amplitude-halving slopes are **.9973670, 1.9951744, 2.9930339**,
approaching the predicted 1,2,3. At the smallest amplitude the measured
population coefficients differ from the predictions by about .202%, .334%,
and .481%. The 64-versus-128 phase difference is below .060% for beta=0
and smaller for beta=1,2; these are convergence checks, not rigorous error
bars. Both finite-amplitude corrections and phase quadrature contribute.

For q=1/2 the mean energy gain is actually negative in all five finite
experiments, from -.0004044354 to -.00000162255. Its ratio to epsilon tends
toward zero while a positive tail escapes. We do not elevate this observed
second-order cooling sign to a theorem for other ensembles.

The largest energy-minus-work discrepancy is **1.815e-11**. The largest
gain difference among tighter DOP853, Radau and Cartesian controls is
**1.197e-11**. Five source periods independently evaluated by 55-digit
turning-point quadrature agree with the ODE periods within 4.74e-14.
All 10,825 audit assertions pass (most check individual saved passages),
and the complete repository suite has **164 passing tests**. These counts
are internal validation, not external review or a new interval proof.

An initial unsplit integration reached energy/work errors of about 1.76e-6
on some crossings despite tight nominal tolerances. It was interrupted
after the first two amplitude summaries. Splitting at the incoming and
outgoing surface events removes the force-derivative kink from each solve;
the complete experiment was restarted. The early source/runner snapshots
and interrupted log are retained under `results/escape_population/exploration`.
The first two q=1/2 escape fractions changed by less than 5e-9 in
absolute fraction. The final claims use only the restarted experiment.

![Phase dependence and incoming population scaling](../figures/escape_population.png)

## 4. The stronger experiment: remove special-model assumptions

This is the priority after the exact-source population test, not completed
work. Start with a smooth compact distribution close in its *force and
current during the passage* to the reference source. Merely choosing a
similar density snapshot is insufficient. Evolve its distribution with a
spherical Vlasov solver, retaining radial velocity and angular momentum
dispersion and allowing shell crossings. Recheck the radVP centre-mass
correction if using that code, and compare against the independent solver.

Use three controlled axes: source smoothing/dispersion eta, coherent mode
amplitude epsilon, and incoming-component mass fraction mu. First set mu=0
and vary eta at fixed epsilon; then add mu>0 and solve both components
self-consistently. For mu>0 include the source's energy change, rather than
continuing to impose a periodic source. Varying mu independently of epsilon
is essential: the available source oscillation energy is O(epsilon^2), so
the tracer limit need not be uniform when mu is fixed as epsilon tends to
zero. A fixed-mu small-amplitude law is a separate conjecture, not a direct
consequence of the test-particle calculation.

For each case measure the critical-passage work kernel before predicting
the phase map. Require convergence in time, radius, radial velocity and
angular momentum; count **first-pass** exits and follow their subsequent
fate separately. Include a stationary source, reversed phase and measured
energy conservation. Check that the mode remains coherent over the
passage. If phase mixing destroys coherence before a crossing, the claimed
coherent-passage regime was not realized; do not reinterpret that as a
successful universal evaporation law.

For a fixed finite escape margin, sufficiently small force perturbations
already preserve escape by continuous dependence; observing that alone
would be a modest robustness check. The substantial challenge is to
construct a self-consistent smooth source family and control the
near-threshold population law as epsilon decreases. Reject a proposed
coefficient model if its predicted phase dependence or exponent fails under
independent refinement in its stated coherence/limit regime. A fixed perturbation can
dominate epsilon as epsilon tends to zero; the order of limits must always
be reported.

## 5. Existing data: a practical test and an identifiability limit

**Best first external dataset: high-cadence gravitational simulations.**
The official [IllustrisTNG background documentation](https://www.tng-project.org/data/docs/background/)
describes public baryonic runs and smaller high-time-resolution subboxes.
The [data specifications](https://www.tng-project.org/data/docs/specifications/)
give subbox time spacings, particle fields, and a subhalo list for tracing
objects through them. These are simulation data, not observations. The
documentation was checked; no particle data have been downloaded/analyzed
for this study, and API authentication/access must be checked before choosing
a download path.

A concrete pilot should select isolated systems with a resolved radial
breathing episode and at least ten time samples across a tracer's passage.
Track collisionless particle IDs and reconstruct mass, force and potential
histories. Transform consistently to physical units and the accelerating
source-centred frame; account for external tides and cosmological terms
without adding a second expansion term to already evolved dynamics.
The public subbox catalogue includes interpolated centres; those must be
checked against actual most-bound particles, not treated as exact trajectories.

Measure the phase-conditioned energy changes, incoming deficit distribution,
and first-pass exits. In an evolving potential compare **E-B(t)** and
the work integral with the change of B subtracted: an arbitrary time-varying
potential offset cancels in this difference. Separate the spherical monopole
test from the full nonspherical force, where angular momentum and the
appropriate escape barrier can also evolve. A finite simulation never
establishes literal escape to infinity; report outward transport and
nonreturn over a stated horizon.

For a causal numerical control, replay the measured force history and a
frozen version from the same incoming states. A phase-label shuffle tests
the *conditional* phase-work correlation; it is **not** expected to erase
all marginal escape, since the present hypothesis explicitly permits
escape at uniform phase. Computing work along already observed future
paths is a diagnostic, not a prospective predictor. Any claimed prediction
advantage must use only information available at launch and hold out entire
systems/episodes during calibration.

**Gaia is a later observational constraint, not a direct proof.** The primary
[Gaia DR3 hypervelocity-star analysis](https://arxiv.org/abs/2206.06962)
uses measured six-dimensional stellar states to identify fast/unbound-star
candidates. Such data can constrain a forward model's velocity/position
distribution, with a selection function and astrometric uncertainties.
Our assessment is that present states alone do not identify a unique past
source oscillation: compare black-hole ejection, binaries, tidal stripping,
mergers and potential uncertainty before attributing a tail to this mechanism.
No claim that those data currently prove this hypothesis is made.

## 6. Prior art and claim level

[Joyce, Marcos & Sylos Labini (2009)](https://arxiv.org/abs/0811.2752)
already describe escape after passage through a re-expanding gravitational
core. [Meiss (2015)](https://arxiv.org/abs/1501.04364) reviews phase-space
transport and flux through partial barriers. The abstracts and metadata were
checked; no theorem from either was imported here. Neither energy pumping
nor measuring an escaping population is claimed as new. The coefficient
and measure-specific prediction are a concrete extension of this project's
model, with historical priority still unverified.

The useful next contribution would be an error-controlled scattering map
that survives a smooth self-consistent source and predicts held-out numerical
data. The warm source's separate T=4.2 guarantee remains unchanged.

## Reproduction

```sh
PYTHONPATH=src python scripts/run_escape_population.py
PYTHONPATH=src python scripts/audit_escape_population.py
MPLCONFIGDIR=/tmp/cosmolocal-mpl PYTHONPATH=src python scripts/plot_escape_population.py
PYTHONPATH=tmp/validation:src python -m pytest -q
python scripts/update_manifest.py
```
