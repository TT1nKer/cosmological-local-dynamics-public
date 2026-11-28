# Exploratory research report: future confinement in cosmological tides

**Date:** 2026-11-06. **Status:** completed initial exploratory cycle.

The [second-cycle report](environment_report.md) tests these results against
extended mass profiles and external tides. It preserves the mechanism but
shows that the original example is fragile, and develops finite-horizon
bounds under constant tidal uncertainty. This report records the first cycle.

## Main conclusion

A useful research direction is the classification of **future orbital confinement
from finite integrations**, with explicit assumptions about the surrounding
spacetime. The code and derivations here establish a workable starting point.
They do not establish a new cosmological force, observable Solar System
expansion, or a publishable discovery.

The most informative experiment found two states with identical initial radius,
angular momentum, and instantaneous energy, but different future fates. A
changing cosmological tidal potential retains information about radial phase
through its accumulated work. An instantaneous energy threshold alone therefore
does not describe the future confinement boundary.

## Evidence taxonomy

| Category | What this project supports |
|---|---|
| Established [E] | Local curvature produces tidal effects; bound McVittie orbits exist; frozen outer stability limits and evolving circular-launch experiments have precedents. |
| Derived here [D] | Sufficient conditions for confinement and escape in a specified monotone weak-field model, with proofs. No originality claim for these arguments. |
| Numerical [N] | Threshold bracket, phase-space map, opposite-velocity example, delay fit, coordinate checks, GR comparison, and unresolved literature discrepancy. |
| Hypothesis [H] | A generalized classifier with controlled uncertainty could help analyze halo outskirts. Novelty and observational utility remain unestablished. |

## 1. Selection and prior art

We compared curvature/embedding diagnostics, Solar System identifiability,
observational turnaround tests, and time-dependent escape classification.
The [opportunity register](opportunities.md) specifies tests and falsification
criteria. The selected question permits inexpensive experiments with independent
numerical and analytical controls.

The circular-launch experiment has a direct precedent in
[Nandra, Lasenby & Hobson (2012), §4.2.2](https://arxiv.org/abs/1104.4458).
It was retained as a benchmark, not presented as a discovery.
Recent checks included [Jayswal & Kopeikin (2025)](https://arxiv.org/abs/2410.19968)
on local coordinates and orbital elements, [Benisty (2025)](https://arxiv.org/abs/2504.03009)
on curvature diagnostics, and [Villanueva & Vega (2026)](https://arxiv.org/abs/2602.17154)
on weak-field SdS inspirals. Broad novelty claims about cosmic tidal corrections
or modified orbits are inappropriate. This was a targeted literature review,
not an exhaustive citation-network search.

## 2. Model and assumptions

We evolved a test particle around a fixed spherical mass excess:

\[
x''=J/x^3-1/x^2+\alpha(\tau)x,
\qquad\alpha=1-\tfrac12\operatorname{csch}^2(\eta_0+3\tau/2).
\]

Here `R=(GM/H_Lambda²)^(1/3)`, `x=r/R`, `tau=H_Lambda Δt`, and
`J=L²/(GM R)`. The fiducial flat dust+Lambda background has `Omega_m=0.315`,
`Omega_Lambda=0.685`, and initially `a=1`. `H0=67.4 km/s/Mpc` sets physical
units. These are an explicit historical [Planck benchmark](https://arxiv.org/abs/1807.06209),
not a new fit or a claim about the latest combined cosmological constraints.

The model excludes halo growth, neighboring bodies, nonspherical tides,
dissipation, particle self-gravity, and radiation. M denotes a central mass
excess, not an observed total enclosed halo mass. No astronomical catalog was
used. [Derivations](derivations.md) explain why Kottler and McVittie should not
be compared as if their surrounding matter distributions were identical.

## 3. Sufficient conditions [D]

For `U=J/(2x²)-1/x-alpha*x²/2`, `E'=-alpha'*x²/2`. Let b be the late-time
outer saddle. A particle inside b with `E<U(b,alpha=1)` cannot cross b:
energy decreases while the potential at that fixed boundary remains above
the limiting barrier. An outward-moving particle beyond the current outer
saddle must instead continue outward. A separate condition proves eventual
escape when J exceeds the limiting value permitting any potential well.

The implementation returns `unresolved` if neither sufficient condition holds.
These are analytical statements within the model, evaluated with floating-point
solvers and convergence studies, **not interval-validated ODE integration**.
They have not been proved for the exact GR equations.

## 4. Executed numerical results [N]

### Circular-launch transition

For `v0=0`, `J=x0-alpha0*x0⁴`, restricted to the frozen stable circular branch,
the observed transition lies in

`0.5233997987 < x0_critical < 0.5233998004`.

Three DOP853 tolerance/step settings and Radau returned this same bracket.
It is a numerical bracket, not an astrophysical measurement uncertainty. The
sampled family shows one transition; global uniqueness was not proved.

| Criterion for this launch family | Initial radius x0 |
|---|---:|
| Future-fate transition from integration | 0.52339980 |
| Largest launch whose J permits a limiting potential well | 0.53605982 |
| Frozen local circular-stability limit at launch | 0.68728369 |
| Force-balance radius at launch, J=0 | approximately 1.091 |

The limiting stable circular radius `4^(-1/3)=0.62996052` is another distinct
quantity. At `x0=0.525`, the trajectory escapes even though a future potential
well exists: its radial excitation exceeds the outer barrier. Well existence
alone is therefore insufficient.

For an illustrative `10^12` nominal solar masses, `R=1.11391 Mpc`,
`H_Lambda^-1=17.5284 Gyr`, and this launch threshold is about `0.58302 Mpc`.
It is not a prediction for an observed halo edge.

![Circular trajectories and escape delays](../figures/escape_threshold.png)

### Equal energy, different fate

At `J=0.46`, `x0=0.49`, velocities `v0=±0.05` have the same initial energy,
`E0=-1.1740793952`. The limiting outer barrier is `U_b=-1.2041836342`.

| Quantity | Initially inward, -0.05 | Initially outward, +0.05 |
|---|---:|---:|
| Future classification | Escape | Confined |
| Time sufficient condition first holds | 2.75768 | 1.73223 |
| Work accumulated by integration stop | -0.02788929 | -0.03032416 |
| Energy at integration stop | -1.20196868 | -1.20440356 |
| Stop time | 5.99005, at x=2 | 40 |
| Largest sampled radius | 2, plotting stop | 0.678998 |

The stop times differ. The escaping run's last energy is not a claimed energy
at infinity: its classification follows from the outward-saddle condition.
The confined run meets its sufficient condition at 1.73223, so integrating to
40 is only a consistency check.

The outward trajectory spends more of the early changing-background interval
at larger radius and loses more energy through `-alpha' x²/2`. That is enough
to place it below the limiting barrier. Two controls isolate this history
effect: freezing alpha at its initial value confines **both** states; setting
alpha immediately to its future value makes **both** escape. These controls
hold x, v and J fixed; they are ODE comparisons, not matched observations.

![Phase-dependent work](../figures/phase_memory.png)

### Phase-space map

The grid uses 55 radii in `[0.36,0.90]` and 57 radial velocities in
`[-0.35,0.35]`, at `J=0.46`. All **3,135** states were classified: 218 confined,
2,917 escaping, zero unresolved at the selected horizon. Of 1,246 frozen-bound
states, 1,028 later escaped. These are **grid counts**, not population fractions.
The grid is neither a distribution function nor a cosmological sample.

A complete second sweep tightened relative tolerance from `2e-9` to `3e-12`
and halved the maximum step: **zero label disagreements**. This verifies the
finite grid, not all states arbitrarily close to the boundary.

![Phase-space map](../figures/phase_space.png)

### Escape delay and history sensitivity

Near the circular-family boundary, exit time follows approximately
`-C log(delta_x)`. The fitted C is **1.08407**, versus **1.08451** from the outer
saddle eigenvalue: about 0.041% difference. The fit interval is
`2.15e-7 <= delta_x <= 1e-4`. This is a known hyperbolic-saddle scaling check,
and the regression uncertainty is not an observational error bar. Finite fit
range and the numerical uncertainty in the critical launch radius also affect
the slope, especially at the smallest offsets.

A trajectory only `1e-7` outside the threshold reaches x=2 after about 18 time
units, while meeting the escape condition after about 9. Its long near-stationary
interval shows why a finite no-escape observation does not prove confinement.

Changing the launch scale factor from 0.8 to 1.0 to 1.5 changes the threshold
from 0.49418 to 0.52340 to 0.56455, in the same late-time length unit. At `a_i=1`,
varying Omega_m from 0.20 to 0.40 moves it from 0.54593 to 0.50776. These are
model sensitivities, not confidence intervals. A launch family and background
history must be specified before interpreting a limiting radius.

## 5. Attempts to disprove the interpretation

| Possible explanation | Test and result |
|---|---|
| Coordinate artifact | Physical/comoving radii agree within `4.1e-14 R` over selected six-unit tests. |
| Centrifugal-equation error | Independent Cartesian phase-pair trajectories agree within `4.8e-13 R`; angular momentum errors are below `8e-15`. |
| Spurious energy loss | Integrated work reproduces E changes within `5.7e-16` in the selected high-accuracy runs. |
| Solver dependence | DOP853/Radau threshold agreement, full tight-tolerance grid audit, and Kepler/epicycle benchmarks. |
| Dominant GR correction | Exact McVittie trajectories converge to the weak-field result with compactness; recorded normalization errors are below `1.7e-15`. |
| Physical overinterpretation | Fixed spherical embedding and specified future LCDM only; no fit to real populations. |
| Rediscovery | Circular-launch mechanism recognized as prior work; phase dependence is consistent with known nonautonomous mechanics. |

There are **15 passing numerical tests**, plus symbolic checks of energy work,
epicycle frequency, and mass-shell propagation. Small residuals are internal
checks, not universal bounds on model error.

The GR comparison uses `x0=0.52`, six time units, and separately imposed
momentary circularity. At galaxy/cluster mass scales, maximum radius differences
are about `1.09e-6 R` / `1.09e-4 R`. These are small on those trajectories.
They do **not** establish the quoted transition bracket to the same precision
in GR: near a separatrix, even a small correction can change fate. A separate
GR boundary computation is needed.

## 6. Unresolved benchmark discrepancy

For the older published setup (`10^15 M_sun`, `H0=70`, `Omega_Lambda=0.7`), our
threshold is **5.67427 Mpc**, versus the reported **approximately 5.575 Mpc**,
a 1.78% difference. Its 5.58 Mpc trajectory escapes; ours is confined.
An independent Mpc/Gyr integration, with the age determined by its scale
factor, also keeps 5.58 Mpc finite through 700 Gyr. Our 5.68 Mpc trajectory
reaches 25 Mpc after 154.2 Gyr.

The pinned v3 PDF request returned the same hash as the unversioned download.
Publisher-indexed text also reports 5.575 Mpc; direct publisher retrieval was
blocked. Constants and the independent age calculation are recorded in
`results/audit.json`. The mismatch is **unresolved**: undocumented conventions
or an implementation error remain possible. It is neither evidence of new
physics nor a claimed correction of the paper.

## 7. Next direction and publication assessment

Prioritize **classification robustness under extended halo structure and
environmental tides**. These are more likely to change astrophysical conclusions
than further decimal refinement of the point-mass threshold. First extend
the proof to fixed spherical potentials, then add controlled trace-free tides
and mass growth, tracking both changed classifications and unresolved states.
Only then select a public halo catalog or simulation archive.

This priority has an independent motivation: [Korkidis, Pavlidou & Tassis (2023)](https://arxiv.org/abs/2304.14434)
link turnaround-density offsets to departures from spherical surroundings.

The result is a useful repository and plausible methods project, **not yet an
original-physics paper**. A methods publication needs broader prior-art review,
an advantage in a realistic use case, and stronger numerical error enclosures.
The benchmark discrepancy deserves a focused reproducibility audit. Detailed
milestones and stopping criteria are in [opportunities.md](opportunities.md).
