# Cosmological expansion and local dynamics

Autonomous research, recorded through **2026-12-07**. The project studies
local orbital confinement in an expanding background: weak-field McVittie and
exact geodesic comparisons, extended profiles, uncertain evolving masses and
tides, full differential companion forces, and all-future retention under
integrable recession envelopes. Earlier scalar sufficient conditions have
independent Arb arithmetic checks. The earlier general interacting-particle
experiments remain unvalidated. Restricted cold and velocity-broadened
continua now have Arb-enclosed finite-time sources and nonempty confinement
certificates; the warm result now exceeds one cold reference oscillation period.
The observational follow-up uses measured velocities around the Local Group
and Centaurus A/M83 to test the sensitivity to a past change in expansion.

[Public edition and source revisions](PUBLICATION.md)

## Read first

- **[Does the comet result hold on new comets? 登记复现的结果](docs/comet_weighting_replication_results.md)** reruns the unchanged rule on 143 comets that were registered before any of their observations was requested. In 37 comets from 2018–2024 the rule improved 11 forecasts and worsened six; in 106 comets from 2010–2017 it improved 32 and worsened 24. By the registered criteria the earlier 40-to-nine incidence is undetermined in the first sample and failed in the second, and the claim that short arcs are harmed more often failed in both. The finding that the same records move a short-arc forecast farther held in 222 of 225 comets. Against 1,000 noise-only twins per comet, the gains in both new samples still exceed what the rule produces when no record is wrong. Reassigning each comet's own residuals to random nights gives as many gains as the real comets, so the earlier hint that the timing of large residuals matters did not replicate.
- **[How much of that is noise? 纯噪声孪生对照](docs/comet_noise_twins.md)** redraws each comet's early arc 1,000 times with ordinary measurement noise and no wrong record. The same down-weighting then gives about 13 practical gains and 15 practical harms in 96 comets. The real comets had 40 and nine. Short-arc harms match the noise level. A post hoc analysis, with its predictions [registered for unused comets](results/comet_weighting_extension/protocol.json).
- **[When do a few comet observations spoil a forecast? 96 颗彗星的实测检验](docs/comet_weighting_cohort.md)** follows 21,926 early positions with 49,575 later measurements. Giving two to five records a tenth of their original weight improved 40 forecasts, worsened nine and changed 47 by less than the practical threshold. In a matched comparison, the same early records moved the shorter-arc forecast farther in 87 of 88 comets. [Individual comets](results/comet_weighting/by_comet.md)
- **[Where did the Saturn-ejected comet actually appear? 观测报告](docs/atlas_l5_observed_escape.md)** compares archived ephemerides to 1,052 later MPC positions. An 82-day refit puts all 219 measured 2026 positions inside 5 arcsec. Five early measurements account for most of the ordinary fit's later miss. An LCO image and 16 nights of reported tail angles test how the comet's light distribution affects the inferred Saturn flyby.
- **[The minimum tide that can eject a circular orbit](docs/tidal_escape_threshold.md)** gives the exact threshold for a static spherical mass profile. The same pre-specified perturbation ejects a tracer from a point mass and retains it in an extended cluster. Applied to the last 7.95 Gyr of fiducial cosmic expansion, the theorem excludes escape for an initially circular 10-Gyr orbit by a factor of 41 in integrated tidal strength.
- **[When would a Tucana encounter need extra gravity?](docs/tucana_force_timing.md)** gives time- and mass-dependent necessary bounds with feasible trajectories. The [M33 astrometric test](docs/tucana_m33_proximity.md) and [independent FIRE stellar check](docs/thelma_force_balance.md) compare those conditions against published measurements and simulations.
- **[Three tests of an ancient Tucana encounter, with a Chinese summary](docs/tucana_followup.md)** reports a full-vector impulse enclosure, a pre-specified proper-motion prediction, an independently selected third-host counterpart and direct particle forces in three simulated Local Groups.
- **[How much extra gravity would an encounter require?](docs/tucana_forcing.md)** derives a force bound for arbitrary tidal histories, brackets the cost of a Tucana passage, and tests two frozen forecasts on previously unopened FIRE-2 simulations.
- **[Could Tucana have passed close to Andromeda?](docs/tucana_passage.md)** uses Hubble measurements to test the published near-rest forecast, derive a lower bound on the relative speed and constrain a past passage in spherical and moving-host models.
- **[Physical and observational audit of Andromeda XVIII](docs/physical_history_audit.md)** withdraws the astrophysical interpretation of the tuned fate switch. It reconstructs the required dark energy, tests the early orbit, fits DESI DR2 and Pantheon+, and checks transverse-velocity predictions against nine measured galaxies.
- **[Galaxies near the escape boundary](docs/observed_escape_edge.md)** examines Andromeda XVIII and Aquarius with observed distances, spectroscopy, proper motions where available and nearby gravitational forces.
- **[Past expansion and the observed local galaxy flow](docs/observed_group_flow.md)** compares the velocity response to a temporary change in expansion with the effects of nearby groups, using real distances, radial velocities and sky directions.
- **[Uniform-phase escape populations and a falsifiable scaling law](docs/escape_population.md)**:
  a phase-dependent first-pass prediction, fixed incoming energy distributions,
  numerical convergence tests, and an external-data/physical robustness plan.
  This is a test-particle launch ensemble, not observed galactic mass loss.
- **[Periodic self-consistent source ejects frozen-bound tracers](docs/periodic_escape.md)**:
  an entire-box escape proof and an analytical arbitrarily-small-amplitude
  construction near the escape boundary. This challenges a long-time shortcut;
  it does not establish escape of the separate warm source or new physics.
- **[Localized work extends the physical warm-source proof to T=4.2](docs/local_work.md)**:
  unchanged widths, label-dependent barriers, angular centering, 1196 tracer
  certificates, and a successful 4% width increase. Folding remains permitted.
- **[Full-reference-period physical warm-source enclosure](docs/energy_bootstrap.md)**:
  unchanged widths, an energy/current first-exit proof through T=2.6, and
  1241 certified tracer states; radial stream folds are permitted.
- **[Phase modes, sharp edges and a reference retaining mass rearrangement](docs/phase_response.md)**:
  an exact obstruction to a uniform bulk approximation, a reference energy
  bound, and full-period numerical controls, preceding the new physical proof.
- **[A stronger classical comparison](docs/classical_comparison.md)**:
  matched source information gives 1307 versus 1254 certificates at T=1;
  the old classifier's coverage advantage does not survive this comparison.
- **[Signed-force enclosure at fixed warm widths](docs/warm_volterra.md)**:
  the same warm source now verified to T=1, with 1254 tracer certificates;
  net-current reconstruction, adverse horizons and complete error accounting.
- **[radVP central mass quadrature](https://github.com/c-straub/radVP/issues/1)** documents the missing radius factor, its mesh dependence and the reproducer.
- **[Velocity dispersion, multistream current and the short-time limit](docs/warm_shell_enclosure.md)**:
  two nonzero velocity widths, pair-energy bound, source enclosure and rejected long horizons.
- **[Verified evolving cold source and finite-time confinement](docs/cold_shell_enclosure.md)**:
  self-consistency proof, nonlinear error enclosure, positive and failed cases.
- **[Particle crossings and noncommuting variation limits](docs/variation_sampling.md)**:
  exact stationary-source counterexample, joint-limit law, and mesh controls.
- **[中文验收说明](docs/review_summary_zh.md)** and the
  **[8-page technical report](output/pdf/confinement_kinetic_report.pdf)**.
- [Kinetic evidence, external-code correction and resolution tables](docs/kinetic_validation.md).
- [Conditional phase-amplitude theorem and complete proof](docs/coherent_bound.md).
- [Finite transport energy and self-consistent dynamics](docs/finite_profiles.md),
  including finite-cutoff tests and a known kinetic solution that defeats the finite-variation premise.
- [Internal structure evolution and timing](docs/profile_evolution.md),
  including a mass-preserving counterexample, enclosed-mass budgets, and matched timing tests.
- [Established comparison mathematics](docs/comparison_followup.md),
  including the proof mapping, a stronger scalar estimate and a matched comparison.
- [Originality assessment and classical-method benchmark](docs/novelty_assessment.md),
  including a Chinese assessment of publication readiness.
- [Exact curvature across the cosmological horizon](docs/kottler_report.md).
- [All-future retention under recession](docs/recession_report.md).
- [Evolving uncertainty and companion-force report](docs/uncertainty_report.md).
- [Latest derivations](docs/uncertainty_derivations.md): relative energy, uncertain
  state/mass, full companion force and joint work/torque bounds.
- [Second-cycle report](docs/environment_report.md): mass profiles and tidal symmetry.
- [Second-cycle derivations](docs/environment_derivations.md).
- [First-cycle report](docs/report.md): spherical model, GR comparison, and benchmark audit.
- [Derivations](docs/derivations.md): model, sufficient conditions, and proof assumptions.
- [Research log](docs/research_log.md): hypotheses, falsifications, and pivots.
- [Opportunities and publication assessment](docs/opportunities.md).
- [Verified related work](references/related_work.md).

## Latest result

If Tucana entered 300 kpc of M31 in the last 11 Gyr, **at least 92.7 km/s of extra differential impulse must have been delivered while the separation was at least 1 Mpc** under the nominal HST data, adopted halo and flat Planck background. Independent quoted errors give a one-sided 95% lower value of 31.3 km/s for this exterior contribution. An arbitrarily strong kick confined to the inner halo cannot supply it. [Distance-resolved bound and verification](docs/tucana_forcing.md#where-the-extra-acceleration-must-act)

For the full orbit, the nominal HST astrometry and adopted expanding NFW model require **at least 127.8 km/s** of directionally helpful impulse per unit mass. A three-dimensional orbit compatible with an unconstrained host transverse motion makes the passage with **158.1 km/s**. Requiring the most recent 4 Gyr to be free of extra force raises the floor to **260.8 km/s**. Independent quoted errors give a one-sided 95% lower value of 80.3 km/s for the unrestricted timing.

Across all three FIRE-2 paired volumes we followed **327 distinct dwarf halos**. Of 75 assignments with approximately Tucana's projected and host distances, three exceed its lower velocity reference and three enter 300 kpc. The two sets do not overlap. The fastest example reaches 213 km/s and stays at least 674 kpc from the primary at stored epochs. Both empirical extrapolations registered for the two held-out volumes failed. [Mathematical result, HST data, blind forecasts and independent orbit histories](docs/tucana_forcing.md)

## Earlier Tucana passage test

The measured Tucana–M31 relative velocity has a **181.65 km/s component** along our sightline to M31. Unknown M31 transverse motion and the common solar velocity cancel. Independent quoted errors give a one-sided 95% lower bound of **134.4 km/s**. At the measured central geometry the extended halos in the 2023 ejection forecast allow at most **43.6 km/s** on this component after an outward crossing of 300 kpc in the last 11 Gyr, including a possible return. Past 6 Gyr moving-host integrations across 72 settings give a minimum sampled M31 separation of 772 kpc. Older multiple-host encounters and the cause of star-formation shutdown remain open. [Derivation, HST sources, uncertainty tests and reproducible results](docs/tucana_passage.md)

## Kinetic confinement result

An exact periodic Kurth source now provides a **validated escape counterexample**:
the same initial tracer is confined in every frozen source snapshot, but a
single actual passage transfers enough energy for permanent escape. An entire
initial parameter box is checked. A separate analytic argument shows that
arbitrarily small source oscillations can eject suitably phased, sufficiently
near-barrier tracers. See [the proof and its scope](docs/periodic_escape.md).
Time-dependent gravitational energy transfer is established physics; this is
a model-specific construction and verification, with originality unestablished.

The original physical warm source is now enclosed through **T=4.2**, using
localized signed-current work and a centered energy inequality. Every source
label stays inside its checked band; the union is **.246<R<.767**. This is
about 1.76–1.87 cold reference periods, not two complete reference periods
or an all-future guarantee. No numerical trajectory enters the proof.

The classical tracer test certifies **1196 of 2907** states through T=4.2.
At matched T=2.6 it certifies 1255 versus the previous 1241, retaining every
old certificate. Both warm widths can increase by 4% while the T=4.2 source
proof still closes. T=4.5, T=4.8 and a larger initial kick fail the tested
barriers; no physical escape is inferred from these failures.

All **152 tests** pass. Independent coefficient integrals and polynomial
maxima, byte-identical reruns, four completed numerical controls and hash
receipts are saved. See [the derivation and limitations](docs/local_work.md).
Historical originality, external review and long-time support remain open.

## Previous physical energy bootstrap

The physical warm source is now enclosed through **T=2.6** at the original
radial and angular widths. Every outer characteristic stays in **.25<R<.75**.
This exceeds all cold small-amplitude reference periods (below 2.381),
without assuming that warm streams remain ordered or that the warm source
is periodic. The classical tracer test certifies **1241 of 2907** initial
states inside .9 through T=2.6; at T=2.4 the count is 1248.

The proof uses inverse-radius displacement to couple kinetic and potential
energy, bounds the field's cumulative work, and excludes a first exit
through either annular boundary. No numerical trajectory is a proof input.
At the matched T=1, the classical count improves from 1307 to 1342 with
all prior certificates retained. The new work bound is worse at T=.25;
T=2.7 still fails this sufficient test.

The suite passes **141 tests**. Independent high-precision/algebraic checks,
byte-identical source/classifier repeats, and six numerical adverse controls
are saved. See [the complete derivation and limitations](docs/energy_bootstrap.md).
This completes the restricted full-period target, not permanent confinement,
generic galaxy stability, external peer review or historical-originality assessment.

## Previous phase and edge result

Preserving the interior oscillation phases is insufficient at a sharp spatial
edge: an exact shifted-slab calculation leaves a first-order mass discrepancy
even with zero mean displacement and no folded streams. A new reference keeps
the full mass rearrangement and has a convex crossing potential and a conserved
weighted energy. Arb bounds its RMS displacement by .005343509 for regular,
energy-conserving reference solutions; this is not a pointwise physical-source
bound.

Nine physical numerical controls reach T=2.4. In four amplitude tests, the
new reference's final-time global position difference scales approximately
quadratically, versus the bulk formula's first-order global discrepancy.
At the main widths on the edge-refined grid it is about 17 times smaller.
Seven reference runs, refinement, repeated arrays, exact identities and
independent numerical checks are saved. The complete suite has **134 passing
tests**. See [the derivations, results and limits](docs/phase_response.md).
At that stage the physical horizon was T=1; the subsequent energy bootstrap
above supplies full-period support/current control. Historical originality
remains unresolved.

## Previous classical comparison

At the same horizon and with the same verified source work budget, a classical
energy barrier plus a rigorous lower travel-time bound certifies **1307 of
2907** tracer states at T=1, versus the previous fixed-boundary test's 1254.
At T=.25 the counts are **2417 versus 1320**. All prior certificates are
retained. This rejects a classification coverage advantage over the stronger
classical comparison; the continuous-source proof is still shared and needed.
The new calculation costs more, about 25 seconds versus .03 seconds for
the refined main classification, excluding the shared source proof.

The full suite has **124 passing tests**; independent saved-data checks,
high-precision integrals and byte-identical reproduction of both headline
tables are recorded. See [the proof, comparison and limits](docs/classical_comparison.md).
The full-period source enclosure remains open.

## Previous source extension

Keeping both warm widths fixed, a signed CDF-mass rewriting and an oscillator
integral supersolution extend the demonstrated guarantee from **T=.25 to T=1**.
The main run certifies **1254 of 2907** tracer states; a finer enclosure gives
1255. At the same old T=.25 horizon the counts are 1320 versus 1319, so the
main advance is duration. Four reordered numerical controls show zero
certified crossings. The full suite has **119 passing tests**.

The net-current reconstruction reduces the numerical gross work by about
5.5% in this case and cancels stationary counterstreams, but has no proved
continuum error bound and is not used as a certificate input. T=1.05 and a
full-period test still fail. See the [proof, results and limits](docs/warm_volterra.md).

## Earlier warm result

Broadening both radial velocity and squared angular momentum removes the
outer source's velocity delta distributions. A transport tube coupled to
the ordered cold reference permits warm streams to cross. A spherical
pair-energy identity further reduces the gross-current upper bound by
about 21% in the main case. At T=.25, radial half-width .005 and angular
half-width .0005, **1319 of 2907** specified tracer states receive finite-time
confinement certificates. Independent reordered quadrature controls agree
with the inequalities and show no certified crossings.

This is a bounded waterbag outer density with sharp edges, not a smooth
general galaxy model. The time is about one tenth of a radial period.
The tested main-width T=4 case fails because the transport comparison grows
exponentially; apparently stable numerical trajectories do not repair that
failure. See the [complete proof and limitations](docs/warm_shell_enclosure.md).

## Cold reference result

A continuum of rotating shells around a finite stationary core supplies a
self-consistent nonhomologous test with explicit errors. An energy tube and
parameter-sensitivity estimate prove that shells remain ordered; an analytic
defect estimate encloses the evolving mass-current work. For the main T=4
case, the error-inclusive bound certifies 1271 of 2907 specified tracer states
inside radius .9. The source itself stays inside .45. Independent trajectory
checks, refinement, precision comparison and failed stronger kicks are saved.

The source is a cold Vlasov **measure**, not a smooth distribution or a new
physical model. Rotating-shell dynamics and Einstein clusters are established.
The result is finite-time and does not validate general interacting particles
or evolution past shell crossing. See the [proof, evidence and reproduction
commands](docs/cold_shell_enclosure.md).
The complete suite passes **113 tests** with the existing optional Arb
dependency loaded. Code, cell bounds, raw trajectories, figures, failed
cases and source/output hashes are retained.

## Sampling-limit result

A perfectly stationary continuum source can acquire a nonzero apparent
enclosed-mass erosion budget when individual particle crossings are resolved.
An exact Kurth calculation proves that refining time before particle number
gives the gross outward flux; the reversed limits give zero. The derived
IID joint-limit curve is verified without fitting, and a separate CIC-current
calculation connects the issue to this repository's actual deposition scheme.
The origin-integrated event work has finite mean but infinite IID variance.
Ordinary density convergence is therefore insufficient evidence that these
nonlinear budgets have converged. See the [proof and experiments](docs/variation_sampling.md).

This is a quantitative diagnosis of our method, with explicit prior-art and
IID/continuum limits. It does not establish a new gravitational effect or a
continuum error enclosure for the earlier interacting-particle runs.

Six exact stationary-source controls also exercise the existing diagnostic:
halving radial spacing improves density error but reduces variation labels
from 81.56% to 55.06%, with no physical escape. The coherent diagnostic is
less informative than the variation diagnostic in all six controls. The
sampling-audit suite passed **99 tests** with the optional Arb dependency loaded.
Raw observations, proof, source/data hashes and scientific figures are saved.

## Previous external-code and kinetic result

An isolated defect in the pinned public radVP implementation omits two radius
factors from the first radial mass value. Actual-source probes establish the
wrong h² rather than h³ mass scaling. A one-line correction restores the
constant-density mass to 2.22e-16 relative accuracy and Newtonian similarity
of full trajectories from a discrepancy .022808 to 6.88e-15. It also resolves
the observed large known-solution errors in the modest-resolution benchmark.
This does not invalidate the author's published high-resolution conclusions.

A conditional bound retaining collective scale/phase is proved and tested
against self-consistent nonhomologous evolution. Separate time, radial-grid,
particle-count and scrambling-seed controls resolve a density departure of
about 1.4% against baseline numerical error about 0.1%. Sampled coherent
candidates at T=4 cover 20.9%-23.0% in the three main perturbed runs, while
the sampled variation comparison has none. These are finite-time diagnostics,
not validated continuum or all-future survival fractions. A static Plummer
countercontrol demonstrates that the selected coherent reference can also
be much less informative than the established static energy condition.

That audit passed **93 tests**. All paired original/corrected outputs,
source hashes, patches, perturbation samples, budget histories and execution
receipts are retained. See the report for the prior-art boundary and candid
publication assessment.

## Previous finite-energy result

Continuity exposes a physical limitation of globally rescaling an untruncated
Plummer halo: any nonzero scale rate requires infinite bulk kinetic energy.
A finite cutoff removes that divergence without removing all of the escape
witnesses. On 24 previously selected states, a ramp limited to a peak minimum
bulk kinetic energy of 1% of the initial gravitational self-energy magnitude
gives nine escapes when individually timed near pericentre and zero with
common early timing. This is a necessary energy condition, not a complete
self-consistent source model or a bound on total feedback energy.

A separate known Kurth Vlasov–Poisson family supplies genuinely self-consistent,
compact, finite-energy dynamics. Its periodic breathing has an **infinite
cumulative enclosed-mass erosion budget despite permanent confinement**.
Exact phase invariants and a rational energy-barrier calculation establish
all-future confinement in both constant-Λ and the project's LCDM backgrounds.
This exposes a limitation of the variation-only uncertainty description,
not a contradiction of the earlier sufficient theorem or a new kinetic
solution. See the [derivation, 240 matched trajectories and validation](docs/finite_profiles.md).

## Previous profile-evolution result

The fixed-shape assumption materially limits the earlier mass-evolution
guarantees. A deliberately near-barrier orbit escapes after a 5% core-scale
excursion even when its total mass and final profile are unchanged.
An enclosed-mass erosion bound extends the sufficient condition to declared
internal redistribution histories. On the same 1,024 mocks, allowing one 20%
core expansion reduces all-future positive labels from 874 to 374.

The reduction is not simply escape, nor simply a loose inequality: among 24
selected lost-label states, rapid expansion at a common early time retains
all 24, while the same expansion timed near each orbit's pericentre produces
20 escape witnesses. These are individually targeted histories, not a
single population history or an astrophysical fraction. The mechanism has
direct prior art; the useful result is the scope diagnosis and conditional
extension. See the [derivation, controls and limitations](docs/profile_evolution.md).

## Previous comparison result

The integrated-force proof can be written as a standard barrier on an augmented
state containing the remaining uncertainty budgets. A classical nonlinear
scalar comparison improves the previous linear threshold under **identical
assumptions**: 32 additional scenario-state labels across 13 scenarios, with
no lost positives. The longer near-companion case improves from 658 to 676.
All 10,057 positive nonlinear candidates pass independent Arb checks. This
is a modest tool refinement within established mathematics, not a new physical
principle or an established priority claim. See the [proof and evidence](docs/comparison_followup.md).

## Static originality audit

For exact initial states, the static zero-forcing joint barrier is **algebraically identical
to the classical effective-potential criterion**. It cannot support a new
confinement-principle claim. The latest experiment benchmarks that equivalence
on the earlier mock population and challenges frozen-time labels in the
evolving background. The prospective contribution is now limited to the
specific nonautonomous uncertainty guarantee; priority and practical advantage
remain unestablished. See the [originality assessment](docs/novelty_assessment.md).

## Previous exact-curvature result

An exact single-centre GR check shows that the external mass's local Weyl tide
remains finite through the cosmological horizon and decays as R^-3 along an
outgoing radial Kottler geodesic. Its all-future integral can be bounded.
Independent metric differentiation verifies the curvature and freely falling
tetrad; four regular-coordinate trajectories cross the horizon successfully.
This supports the decaying-tide mechanism but does **not** turn the previous
finite-size Newtonian classifications into a complete GR theorem.
See the [precise distinction and results](docs/kottler_report.md).

## All-future result in the Newtonian model

An integrable external-force budget gives an **all-future** retention condition
in the declared Newtonian cosmological model. A reciprocal softened two-centre
comparison establishes sufficient initial conditions for the required recession.
It certifies **858 of 1,024** mock states, or **768** with specified state and
mass errors. This conclusion comes from inequalities that include the entire
future tail; finite integrations are only attempts to falsify the implementation.
The model does not supply a global GR treatment of a distant receding companion.

The earlier recession audit validates **52,756 positive candidate inequalities** and the
three pair-recession premises. **86 tests pass** after the finite-profile and kinetic additions.
Across cycles 3–5, there are
1,962 challenge trajectories without certificate violations and 29 additional
independent Radau integrations, including eight actual exit events. These are
conditional model results, not observed galaxy fractions or an originality claim.

![All-future retention and the decaying force budget](figures/recession_coverage.png)

## Previous finite-time result

On a fixed 1,024-state mock, a combined uncertainty case improves from 73
certified states under a simple separate-energy baseline to 266 using relative
energy and bounded tidal variation. For a full companion-force model, retaining
correlations between energy, angular momentum and radius gives a larger gain:
**33 to 658** certified states in a long-horizon comparison with identical inputs.

The preceding three experiment batches contained **47,722 positive candidate
inequalities** and **1,842 challenge trajectories**. These counts are
finite-horizon conditional model guarantees. The comparator is our simpler sufficient bound,
not a benchmark against an external halo finder.

![Companion-force coverage](figures/companion_coverage.png)

## First-cycle explanatory example

In the evolving model, equal initial radius, angular momentum, and instantaneous
energy do **not** determine the same fate. For the explicit example
`x0=0.49, J=0.46, v0=±0.05`, the initially outward trajectory stays confined and
the initially inward trajectory escapes. The difference is explained by the
path-dependent work of the changing tidal potential. This is a controlled
numerical example of nonautonomous mechanics, not evidence of new physics.
The latest cycle measures its sensitivity to mass normalization and environment.

![Equal-energy trajectories with different futures](figures/phase_memory.png)

The code provides analytically sufficient confinement and escape conditions;
states not meeting either condition remain **unresolved**. Conditions in
the first two cycles use ordinary floating-point evaluation. The latest
uncertainty certificates additionally enclose their scalar inequalities with
Arb; the trajectory integrations themselves are not interval validated.

## Reproduce

From this directory, with Python 3.11 or newer:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test,validation]'
python -m pytest -q
python scripts/check_symbolic.py
python scripts/run_research.py > results/run.log
python scripts/audit_results.py > results/audit.log
python scripts/run_environment.py > results/environment_run.log 2>&1
python scripts/run_robust_horizon.py > results/environment/robust_horizons.log 2>&1
python scripts/run_uncertainty.py > results/uncertainty_run.log 2>&1
python scripts/validate_uncertainty.py > results/uncertainty_validation.log 2>&1
python scripts/run_companion.py > results/companion_run.log 2>&1
python scripts/run_coupled.py > results/coupled_run.log 2>&1
python scripts/plot_uncertainty_comparison.py
python scripts/run_recession.py > results/recession_run.log 2>&1
python scripts/audit_new_results.py > results/final_audit.log 2>&1
python scripts/plot_recession.py
python scripts/check_kottler_curvature.py > results/kottler_symbolic.log 2>&1
python scripts/run_kottler.py > results/kottler_run.log 2>&1
python scripts/run_prior_art_benchmark.py > results/prior_art_run.log 2>&1
python scripts/run_nonlinear_comparison.py > results/nonlinear_comparison_run.log 2>&1
python scripts/run_profile_evolution.py
python scripts/run_profile_timing.py
python scripts/run_finite_profile_audit.py
python scripts/verify_finite_profile_analytics.py
python scripts/plot_finite_profiles.py
```

The new kinetic audit can be reproduced with:

```bash
python scripts/prepare_radvp.py
python scripts/prepare_radvp.py --origin-fix
python scripts/run_radvp_mass_probe.py
python scripts/audit_radvp_origin.py
python scripts/run_radvp_comparison.py
python scripts/run_radvp_comparison.py --origin-fix
OPENBLAS_NUM_THREADS=1 python scripts/run_kinetic_diagnostics.py
python scripts/analyze_kinetic_controls.py
python scripts/plot_kinetic_validation.py
python scripts/audit_kinetic_artifacts.py
python -m pytest -q
```

The subsequent exact-source sampling audit is reproduced with:

```bash
OPENBLAS_NUM_THREADS=1 python scripts/run_variation_sampling.py
OPENBLAS_NUM_THREADS=1 python scripts/run_stationary_mesh_control.py
python scripts/analyze_variation_sampling.py
python scripts/audit_variation_sampling.py
```

The sampling sweep and six stationary mesh controls took about 73 and 390
seconds respectively. They use analytic trajectories, not self-consistent
finite-particle force evolution. See their execution receipts for precise
sampling assumptions, seeds and source hashes.

The preparation script downloads a public external repository into ignored
`tmp/` if absent and checks its pinned revision. It requires GCC with C++17.
The seven diagnostic resolution runs took 667.68 seconds in the recorded run;
compilation and external trajectories take additional time. Corrected runs
reuse the explicitly identified independent outputs. The report builder
`scripts/build_kinetic_report.py` uses ReportLab, Noto fonts and a DejaVu Sans
math font (override with `COSMO_MATH_FONT` if needed); these are document-only
dependencies, available in the Codex bundled runtime on the task host.

No network access is used by the numerical integrations. The execution environment's exact
versions are recorded in `results/summary.json` and `requirements-lock.txt`.
The first main sweep took about 27 seconds and the second about 115 seconds
in the available environment; runtime varies.
The new uncertainty, companion and coupled sweeps took approximately 271,
136 and 86 seconds; scalar ball validation took a few seconds.
The recession experiment took 103 seconds, and the final scalar-plus-Radau
audit took 70 seconds.
Research scripts insert the local `src` directory, so an editable installation is
optional when the dependencies are already installed.

## Contents and units

| Path | Contents |
|---|---|
| `src/cosmolocal/model.py` | Physical-radius and comoving ODEs; cosmology; unit conversions |
| `src/cosmolocal/classify.py` | Sufficient conditions and explicit unresolved status |
| `src/cosmolocal/relativity.py` | Exact timelike McVittie equations and normalization |
| `src/cosmolocal/extended.py` | Fixed Plummer/Hernquist profiles and spherical sufficient conditions |
| `src/cosmolocal/tides.py` | 3D tides, invariant-dependent bounds, finite-horizon uncertainty budget |
| `src/cosmolocal/robust.py` | State/mass uncertainty; driven and nonlinear forcing; joint energy/torque bounds |
| `src/cosmolocal/validated.py` | Independent Arb arithmetic checks of fixed candidate inequalities |
| `src/cosmolocal/recession.py` | Integrated companion envelope and reciprocal pair recession comparison |
| `src/cosmolocal/kottler.py` | Exact outgoing radial geodesics and integrated local external curvature |
| `src/cosmolocal/static.py` | Classical effective-potential reference and independent polynomial roots |
| `src/cosmolocal/profile_evolution.py` | Enclosed-mass erosion budgets and prescribed-profile characteristics |
| `src/cosmolocal/finite_profiles.py` | Truncated Plummer transport-energy diagnostics and radial characteristics |
| `src/cosmolocal/kurth.py` | Known exact compact Vlasov scaling family and physical-characteristic checks |
| `src/cosmolocal/spherical_vlasov.py` | Independent positive radial mass mesh and self-consistent particle evolution |
| `src/cosmolocal/coherent_profiles.py` | Phase-amplitude residual and variation diagnostics, with explicit finite-step scope |
| `tests/test_physics.py` | Kepler, de Sitter, energy-work, coordinate, and GR benchmarks |
| `scripts/run_research.py` | Threshold, 3,135-state map, history, delays, and GR sweep |
| `scripts/audit_results.py` | Tight-tolerance full-map audit, Cartesian controls, dimensional audit |
| `scripts/run_environment.py` | Profile sensitivity, 288 tidal states, symmetry and convergence controls |
| `scripts/run_robust_horizon.py` | Conditional finite-horizon bounds and 12 perturbation challenges |
| `tests/test_extended.py` | Extended-profile, tidal, collision and uncertainty-bound checks |
| `results/*.csv`, `results/*.json` | Machine-readable results and execution metadata |
| `results/environment/` | Second-cycle machine-readable results and test record |
| `results/uncertainty/`, `results/companion/`, `results/coupled/` | New coverage, validation and challenge data |
| `results/recession/`, `results/final_audit/` | All-future candidates, premise checks and targeted exit audits |
| `results/kottler/` | Direct metric derivation and four horizon-crossing controls |
| `results/prior_art/` | Static equivalence benchmark and evolving-background challenges |
| `results/nonlinear_comparison/` | Matched scalar-comparison benchmark, interval checks and gain-only challenges |
| `results/profile_evolution/`, `results/profile_timing/` | Profile budgets, prescribed shape histories and matched timing outcomes |
| `results/finite_profiles/` | Finite-energy cutoff scan, known kinetic benchmark and exact scale barriers |
| `results/kinetic_pilots/` | Original/corrected external runs, actual-source probes, similarity audit and provenance |
| `results/kinetic_diagnostics/` | Resolution study, sampled budget histories, particle endpoints and exact/unfavorable controls |
| `output/pdf/` | Reviewable integrated technical report |
| `figures/` | Standalone scientific figures |

Length is `R=(GM/H_Lambda²)^(1/3)`, time is `tau=H_Lambda Δt`, radial speed is
`dx/dtau`, and **J is squared specific angular momentum**, `L²/(GM R)`.
The fiducial parameters are `Omega_m=0.315`, `Omega_Lambda=0.685`; `H0=67.4`
km/s/Mpc is used only for physical conversions. These are an explicit historical
Planck-based benchmark, not a claim to the latest cosmological fit.

## Important qualification

The initially circular escape experiment has a direct literature precedent.
The present implementation qualitatively reproduces it, but gives **5.6743 Mpc**
for the stated older benchmark where the paper reports approximately
**5.575 Mpc**. Independent dimensional integration supports our implementation;
the source of the discrepancy remains unresolved. See the report before using
this result as a benchmark or describing it as a correction.
