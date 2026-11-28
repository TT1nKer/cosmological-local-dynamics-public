# Self-consistent kinetic validation: evidence record

Started 2026-11-06; numerical audit completed 2026-11-07. The integrated
report is `output/pdf/confinement_kinetic_report.pdf`; the Chinese review
guide is `docs/review_summary_zh.md`. This is not an original-physics claim.

## Question and acceptance gates

Can a confinement diagnostic that retains a collective scale and particle
phase remain useful when an initially coherent, finite-energy distribution
evolves under its own nonuniform gravity? Before evaluating the diagnostic,
the kinetic experiment must reproduce an analytic benchmark, survive spatial
and temporal refinement, and agree with an independently implemented source
solver. Finite-time particle simulations cannot alone establish an infinite
future force budget or nonlinear stability.

The initial experiment uses the exact reduced Kurth probability measure,
sampled by a scrambled three-dimensional Sobol sequence. The variables are
radius, conditional velocity magnitude, and velocity polar angle. The
nonhomologous perturbation is the canonical velocity translation

\[
 \Delta v_r=\epsilon\frac{\sqrt C}{R_0}
 X\left(X^2-\frac57\right),\qquad X=r/R_0.
\]

It preserves density, mass, angular momentum and the continuum Casimirs.
Its first-order contribution to the bulk radial moment vanishes:
E[X⁴]−(5/7)E[X²]=3/7−(5/7)(3/5)=0. It therefore probes a departure from
uniform scale motion, rather than merely changing the scale velocity.

## Independent solver and its initial controls

`spherical_vlasov.py` evolves planar representatives of angularly uniform
mass shells. A positive radial mass deposition creates constant-density
cells; enclosed mass is integrated analytically within each cell. Fresh
self-gravity is computed at each kick in a kick-drift-kick integrator.
No analytic Kurth density enters the evolved force. A separate rank-based
shell force is available for diagnostics and controlled comparisons.

Each particle's angular momentum is conserved by the central kicks and
straight drifts, up to floating-point rounding. Deposition preserves total
mass exactly to summation accuracy. The field energy is independently
checked by radial quadrature. This is not an interval-validated continuum
Vlasov solver. Space/time/sample refinement, force reconstruction, and the
singular edge of the Kurth distribution remain relevant error sources.

The first unperturbed constant-Λ pilot has R₀=.4, C=.3744,
Ṙ₀²=719/15000 and ends at time 4. At 8,192 particles, dr=.004 and dt=.002,
the largest moment-scale error is 1.82e-4. At 32,768 particles, dr=.002 and
dt=.001, it is 3.74e-5; maximum energy/work error is 5.22e-6. The perturbed
ε=.05 case at the latter resolution has maximum CDF error .0143 against
the unperturbed scale family. This exceeds the corresponding unperturbed
CDF error .00160, but does not by itself establish converged perturbation
dynamics. The combined refinement changes three parameters; their errors
have not yet been separated.

The first unit-test run failed because a quadrature check supplied 54 break
points to QUADPACK's default 50-subinterval limit. Raising the verification
integral's limit to 400 resolves that test-setup issue; all four new tests
then pass. No physical equation was changed to obtain the pass.

## External implementation and the observed discrepancy

The external implementation is Christopher Straub's
[radVP](https://github.com/c-straub/radVP), pinned at
`d748d5c74b0cba221768214a794ba1b9fc18629d` (2024-10-26).
It underlies his thesis and
[Physica D article](https://doi.org/10.1016/j.physd.2024.134351).
The local build uses the author's density deposition, mass quadrature and
RK4 scheme. A small adapter supplies exactly the same initial particles,
sets one thread, adds a declared constant external tide to the two force
entry points, and records read-only moments. Alpha=0 removes that added
force. The upstream source is kept in ignored tmp/, with file hashes and
the adapter patch saved in results; it is not republished in this repository.

The zero-tide R₀=1, Ṙ₀=.2 benchmark has moment-scale error 7.56e-4 at 8,192
particles. However, the constant-Λ R₀=.4 benchmark shows errors .0230 and
.0297 at the two resolutions above, and loses respectively 7 and 13
particles through the external code's outer deletion boundary. The known
continuum solution remains below .48. This discrepancy is **not** evidence
of physical escape. The original outputs and endpoint particles are retained
before any correction. The low particle counts also differ substantially
from the author's published high-resolution runs.

## Minimal origin-quadrature probe

The C++ reproducer and the downstream convergence tests are available in [radVP issue 1](https://github.com/c-straub/radVP/issues/1).

The unmodified upstream `Fields::compmass()` initializes its first radial
mass value with terms proportional to h r₁ ρ₁ and h r₂ ρ₂. The subsequent
increments instead integrate r²ρ. `radvp_mass_probe.cpp` calls the actual
unmodified routine with a prescribed constant density near the origin,
without particles, a time integrator, a cosmological force, or our adapter.
The exact source location is
[PIC_general.cpp, line 272](https://github.com/c-straub/radVP/blob/d748d5c74b0cba221768214a794ba1b9fc18629d/PIC_general.cpp#L272).

For r₁=h, r₂=2h and constant density ρ, the returned first-cell mass is

\[
 m^{\rm code}_1=\frac{5\pi}{3}\rho h^2,
 \qquad m^{\rm exact}_1=\frac{4\pi}{3}\rho h^3.
\]

Thus the computed first-node acceleration is 5πρ/3, independent of h,
whereas the exact value is 4πρh/3 and tends to zero. For h=.04, .02, .01,
.005, the mass ratios are respectively 31.25, 62.5, 125, 250. Both tested
density amplitudes give the same ratios. This local inconsistency is
established by an analytic expression and direct execution of the upstream
routine; it cannot originate from our constant-tide modification.

The proposed minimal correction supplies the missing radius factor to each
term. It gives

\[
 m_1=2\pi h r_1^2\rho_1-\frac{\pi h}{6}r_2^2\rho_2,
\]

which is exact for constant central density. It also restores the boundary
weights required for the downstream quadrature to sum to
4πh Σ r_j²ρ_j. That latter grid sum need not equal the original particle
mass exactly under the author's density-deposition rule; correcting this
origin line is not a proof that every remaining discretization is mass
conservative or positivity preserving.

## Controlled correction and scale covariance

The actual corrected C++ routine recovers the exact constant-density mass to
2.22e-16 relative error across all eight probe cases. The complete trajectories
have also been rerun, changing only the two missing radius factors in that
single mass-initialization line. The tide, adapter, samples, time steps and
density reconstruction are identical between paired runs.

| Case | Particles | Original maximum scale error | Corrected error | Independent mesh error |
|---|---:|---:|---:|---:|
| Zero tide, R₀=1 | 8,192 | 7.56e-4 | 2.46e-4 | 1.15e-4 |
| Constant Λ, coarse | 8,192 | .022997 | 3.60e-4 | 1.82e-4 |
| Constant Λ, fine | 32,768 | .029705 | 8.12e-5 | 3.74e-5 |
| Constant Λ, nonhomologous kick | 32,768 | 4.07e-4 | 4.51e-4 | 4.07e-4 |

The last row measures deviation from the **unperturbed** scale, not numerical
error in the perturbed solution. A small moment deviation alone does not
establish accurate particle support: the original perturbed run reaches
radius .5251, while the corrected and independent codes give .49497 and
.49496. Corrected constant-Λ baseline runs delete no particles; the original
coarse and fine runs delete 7 and 13. Corrected-versus-independent maximum
moment-scale discrepancy decreases from 1.78e-4 to 4.39e-5 under combined
refinement. These are finite-time checks, not continuum error enclosures.

A separate zero-tide similarity test rescales the same 8,192-particle state:
r→λr, v→λ^(-1/2)v, t→λ^(3/2)t, h→λh, dt→λ^(3/2)dt and C→λC, with
λ=.4 and fixed M=1. The 104 observation times match under this transformation.
Original normalized scale histories disagree by .0228080. The corrected
ones agree to 6.88e-15. This is the expected Newtonian scaling symmetry;
it is independent of the cosmological adapter. The wrong boundary term
scales as h²ρ→λ^(-1)h²ρ rather than as an invariant enclosed mass.

`analyze_kinetic_controls.py` reproduces the similarity comparison from the
saved raw observations. Five original external runs and five corrected runs
are compared with five independently evolved cases. The latter are reused
in the corrected summaries and explicitly marked as reused; they are not
counted twice as independently generated evidence.

The independent external comparison checks trajectory moments and support.
It does not independently reproduce the entire sampled source-budget history;
that diagnostic is implemented on the positive constant-density mesh.

## Why this does not invalidate every high-resolution result

For a fixed smooth central density, the erroneous mass offset is O(h²).
Away from the origin, at any fixed r>0, the resulting force error is
O(h²/r²) and tends to zero. The inconsistency is nonuniform: at the first
grid node r=h the force error remains O(1). Under a regular interpolation
inside the first cell, its volume-weighted Lᵖ norm on a fixed ball scales as
O(h²) for p<3/2, O(h² log(1/h)^(2/3)) for p=3/2, and O(h^(3/p)) for
finite p>3/2. This follows directly by integrating h^(2p)r^(2−2p) from
h to a fixed radius, together with the O(h³) inner-cell volume. The sup
norm need not vanish. This calculation concerns the isolated boundary
offset, not the full particle deposition error.

Thus an origin-force defect and convergence of some bulk observables can
coexist. Under equal particle weights, central occupancy scales roughly as
N(h/R)³; halving h while merely quadrupling N reduces that occupancy. This
is a warning about interpreting a combined refinement, not a demonstrated
explanation of each observed outlier. The published studies use weighted
phase-space sampling and roughly 10⁷–10⁸ particles, unlike these modest
Sobol tests. Their scientific conclusions have not been reproduced or
disproved here. No author contact, issue filing or submission has occurred.

## Separated resolution and nonhomologous response

All seven planned diagnostic runs completed with exit code 0 in 667.68 seconds
under the recorded wrapper. The earlier 8,192-particle pilot is preserved
separately. Base and kick trajectories repeat the corresponding earlier
independent cases with an observer added at every step; those repetitions
provide source-budget data, not an additional independent solver.

| Run | N | dr | dt | Max CDF distance | Coherent candidates at T=4 | Variation candidates |
|---|---:|---:|---:|---:|---:|---:|
| Base | 32768 | .002 | .001 | .001600 | .455139 | 0 |
| Half dt | 32768 | .002 | .0005 | .001585 | .455292 | 0 |
| Half dr | 32768 | .001 | .001 | .001521 | .483917 | 0 |
| Double N | 65536 | .002 | .001 | .001104 | .497986 | 0 |
| Kick .05 | 32768 | .002 | .001 | .014313 | .209351 | 0 |
| Kick, refined | 65536 | .001 | .0005 | .013870 | .227310 | 0 |
| Kick, second seed | 65536 | .001 | .0005 | .013883 | .229813 | 0 |

All candidates satisfy their predicted radius or amplitude constraints at
all observed steps. The source residual is bounded exactly in radius for
the chosen cell field but integrated in time by trapezoids. These are
**sampled candidates**, not continuum or between-step certificates. The
candidate fractions retain visible particle and mesh dependence. Their
qualitative persistence in the kick cases is supported; a precise continuum
fraction is not established. The perturbed CDF histories closely agree under
refinement and the second scrambling seed, and exceed unperturbed error by
about an order of magnitude. No long-time stability or physical escape
classification follows from two breathing periods.

The canonical kick has continuum kinetic increment
ΔK=2Cε²/(147R₀²)=7.95918e-5, using
E[X²(X²−5/7)²]=4/147. This is 5.30612e-5 of |Wg(0)|=1.5. It gives a
defined perturbation magnitude without inferring that small energy change
implies stability. Fraction arithmetic records the identity independently
of the particle sample.

## Noise-free and unfavorable controls

The exact uniform-ball source is a crucial control: summing analytic depth
changes over expansion intervals gives W(0,.6)=2.53985368 at T=4, with no
particle-deposition or temporal-variation sampling. Its old-condition
candidate fraction on the same 80 barriers falls from 1 to .032623 at T=2
and zero at T=4; coherent candidates stay at 1. Thus loss of the old label
is not solely a numerical-noise artifact.

Nevertheless, the noisy budget is quantitatively unreliable as a physical
estimate: base W=4.57711, half dt gives 4.65327, half dr gives 5.17734, and
doubling N gives 4.08544. Finer radial resolution can resolve more particle
fluctuations and increase accumulated negative variation. These observations
do not establish convergence of path variation or justify subtracting a
noise floor from a rigorous bound.

A prescribed static Plummer source (M=1, scale=.2, α=1, b=.6) provides an
unfavorable control. On the same 32,768 initial states, the exact static
energy condition selects .973846 for all-future confinement within b.
The chosen constant uniform reference has zero coherent candidates by
T=.25 because its nonzero force residual is accumulated even in a static
source. This is not a self-consistent Plummer evolution. It rules out a
claim of universal dominance for the coherent method.

## Closed conclusions and remaining research scope

The origin correction passes direct quadrature, known-solution and similarity
controls. The conditional phase-amplitude theorem is proved in
`coherent_bound.md`, using established mathematical tools. The kinetic
experiments demonstrate a finite-time, resolution-qualified advantage in a
near-coherent source and the static control demonstrates its limitation.
All 93 tests pass, including force/energy identities, angular-momentum and
mass checks, independent quadrature, and the amplitude growth comparison.

These results form a complete, reviewable numerical-methods investigation.
They do not establish priority for the comparison theorem, nonlinear Kurth
stability, a novel cosmological mechanism or observational applicability.
The most concrete externally reviewable contribution is the pinned-source
quadrature defect and its isolated correction. A broader methods paper
would still need either a new error-enclosure result or a consequential
application, rather than further repetitions of the same mocks.
