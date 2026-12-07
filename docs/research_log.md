# Research log

Cycle date: **2026-11-06**. Experiments ran locally. No external submission,
messaging, paid compute, or observational fit was performed.

| Step | Hypothesis / question | Action and observation | Decision |
|---|---|---|---|
| Explore | Can local expansion reveal useful unexplored physics? | Reviewed curvature, embeddings, bound orbits and turnaround literature, including 2024-2026 work. | Avoid a Solar System detection premise or coordinate Hubble term interpreted as a force. |
| Prioritize | Instantaneous circular stability may fail to predict future confinement. | Selected flat dust+Lambda with a moving outer potential barrier. | Run a pilot before claiming a gap. |
| Pilot | Boundary is inside the frozen stability radius. | DOP853 integrations over x0=.48-.56 show a transition near .523. | Investigate mechanism and prior art. |
| Reject novelty | Is this transition new? | Read Nandra et al. §4.2.2; visually checked equations and Fig. 4. It already performs this experiment. | Retain as benchmark; reject discovery claim. |
| Reframe | Can finite integration give sufficient future-fate conditions? | Derived energy-work law, fixed-barrier confinement and moving-saddle escape arguments. | Implement explicit unresolved status; distinguish proof from floating-point validation. |
| Experiment | Does evidence survive implementation changes? | Ran threshold convergence, 9 history cases, 121 circular launches, 3,135 phase states, 16 delays, and 7 GR scales. | Retain model-specific transition and nontrivial basin. |
| Unexpected observation | Is radial-velocity reversal symmetric? | x0=.49, J=.46, v0=+.05 confines; v0=-.05 escapes at equal initial energy. | Test work history as the explanation. |
| Falsify alternatives | Could this be energy or centrifugal integration error? | Cartesian implementation agrees; work closes the energy budget. Static controls have equal fates for both signs. | Retain phase pair as the clearest explanatory example; novelty unestablished. |
| Numerical audit | Is the map tolerance-sensitive? | Tightened all 3,135 integrations: zero changes. DOP853 and Radau thresholds agree. | Accept finite-grid evidence, not an interval-rigorous universal claim. |
| Benchmark failure | Does the published radius reproduce? | 5.67427 Mpc here versus quoted 5.575. Pinned PDF and independent dimensional audit do not resolve it. | Record discrepancy; no parameter tuning or correction claim. |
| Approximation check | Is full GR the best next uncertainty? | Selected trajectory corrections shrink with compactness and are small at galaxy/cluster scales. | Keep near-boundary GR open; prioritize realistic halo/environment modeling. |
| Decide | Is a publication ready? | Known physics reproduced qualitatively; tested classifier exists; realism and novelty audit incomplete. | Complete initial cycle with reproducible artifacts and a defined next research question. |

## Engineering failures and corrections

- A draft symbolic normalization test was tautological: dividing by the
  constraint and multiplying it back would not verify propagation. Before
  delivery, it was replaced with an on-shell substitution that independently
  verifies the computed derivative vanishes.
- Optional publisher HTML inspection lacked BeautifulSoup. A standard-library
  fallback received HTTP 403. No access bypass was attempted.
- PDF extraction produced font warnings; central benchmark equations were
  inspected on rendered pages.

Repeated runs had explicit purposes: convergence, a complete map audit,
independent coordinates/forces, and the published discrepancy. Public-data work
was deferred because embedding and environmental assumptions need control,
not because a data fit failed to confirm an expected effect.

## Second cycle — 2026-11-06

| Question / hypothesis | Executed test and observation | Decision |
|---|---|---|
| Does the original phase pair survive extended mass? | 21 point/Plummer/Hernquist and mass-normalization configurations. Tiny changes can turn the fixed pair into two escapes or two bound states. | Reject robustness of the particular initial pair. |
| Is the mechanism a point-centre artifact? | Measured 42 J transitions; all 21 configurations retain a split. Independently checked both midpoint trajectories in Cartesian coordinates. | Retain the limited cross-profile mechanism; avoid universality or originality claims. |
| Can the radial classifier be reused with tides? | Derived 3D energy-work and torque identities, general forbidden spheres, an exact-Lz refinement, and outward radial comparison. | Require the correct invariants; do not silently conserve full L. |
| Is future confinement already treated in prior work? | Read relevant Boosted Potential sections; checked adiabatic stripping, future-structure and escape-basin literature. | Adding tides or saddle energies is not new. |
| Does the 3D certificate cover outer orbits well? | 288 grid states: 10 bound, 123 escape, 155 unresolved. All 32 longer continuations remain unresolved; 34 tighter checks agree. | Stop treating longer integration as the main remedy. |
| Does loss of a certificate indicate a sharp physical change? | Perturbed an exactly axial tensor by delta=1e-8. Certificate disappears although position difference through tau=60 stays below 8e-7 reference lengths. | Separate proof limitations from actual instability. |
| Can a finite-time torque budget handle small symmetry errors? | Derived a uniform bound for all constant symmetric perturbations in a norm ball; 35 horizon/error combinations evaluated. A positive epsilon=1e-4, T=60 case survives 12 different tensor challenges. | Retain as a concrete method lead, conditional on state and fixed-profile assumptions. |
| Is finite-time uncertainty certification itself new? | Inspected primary barrier-certificate papers, including 2026 revised finite-time converse work. | No general novelty claim; astrophysical usefulness remains to be demonstrated. |
| Are numerical controls adequate for this exploratory claim? | 31 tests pass, including independent Radau radial dynamics for an equatorial tidal case, direct energy/torque bounds, and collision handling. | Accept reproducible floating-point evidence; interval validation remains open. |

### Failures that changed the implementation

- A point-limit numerical root bracket failed because a rounded analytic
  endpoint fell just on the wrong side of zero. The exact point balance
  radius now bypasses that unnecessary root solve.
- A pilot transition search reached an unresolved midpoint inside the
  numerical guard. The final routine retains certified endpoints and records
  where refinement stops; it does not manufacture a label for that midpoint.
- An outer forbidden sphere alone does not exclude singular central
  collision. The 3D bound classifier now also requires a smooth core or an
  exactly conserved nonzero angular momentum component. A direct collapse
  control tests this restriction.

The final second-cycle sweep ran after these physics restrictions were added.
The earlier interrupted pilot log is retained as `results/environment_pilot.log`.
The successful main sweep took 115.4 seconds. The original spherical/GR
experiments were not rerun because this cycle did not change their code or
resolve the older paper's numerical discrepancy.

## Third cycle — evolving uncertainty, 2026-11-06

| Hypothesis | Executed evidence | Decision |
|---|---|---|
| Treating present and future mass independently wastes information | Relative-energy derivative cancels monotone mass growth; growth scenario coverage 588 to 837/1024 | Retain relative rather than absolute-energy comparison |
| Core mass-loss bound is overly pessimistic | Annular exclusion improves 10% loss coverage 47 to 92 | Preserve inner and outer constraints together |
| Bounded tensor variation is enough for all useful tides | Fast-variation case: variation route 715, amplitude route 755; slow case reverses ordering | Keep both, do not assume universal dominance |
| State/mass uncertainty destroys useful coverage | Moderate combined budget: simple baseline 73, refined union 266 | Useful on a designed mock, empirical usefulness unestablished |
| Positive floating margins might be artifacts | All 30,131 positives rechecked with 128-bit Arb; 640 rotating and 236 energy-pumping trajectories show no violations | Arithmetic validation added as an optional dependency |
| Current search grid gives optimal coverage | 48 near-margin denser checks gain 12 classifications | Reject optimality; report measured lower coverage |

The 1,024-state sampler uses the isolated Plummer DF conditional on a radial
shell, with independently checked radial and speed moments. It is not a
self-consistent equilibrium after adding external/cosmological forces. Eighteen
independent Radau integrations agree on exit outcomes and radial extrema.

## Fourth cycle — companion forces and correlated bounds, 2026-11-06

| Hypothesis | Executed evidence | Decision |
|---|---|---|
| A physical companion can replace an arbitrary tidal error knob | Derived the sharp uniform differential-force/r envelope from mass and minimum distance; tested equality on the companion axis | Use full force; explicitly retain future-distance assumption |
| An arbitrary Lz component discards information when K0=0 | Near-companion Hessian coverage 441 to 516 using full L | Restore rotation invariance in isotropic nominal models |
| Work and torque worst cases should be combined | SymPy verifies derivative of E-L²/(2b²); moderate gains, near case 608 to 638 | Correct but not the largest source of conservatism |
| Large core speed should not be paired with outer-edge force | Derived radial work bound; long case increases 33 to 658 | Main practical improvement; no novelty claim yet |
| Improvements survive deliberate stress | 9,038 companion and 8,553 new joint candidates ball-validated; 704 full companion trajectories and 262 targeted perturbations have no violations | Accept conditional proof and numerical evidence |
| This is a new Hill-stability principle | Read Petit et al. §2.1; energy/angular-momentum forbidden regions are established | Distinguish driven tracer retention from classical Hill stability |

The full companion trajectories were reused for new annulus checks, not
reintegrated or counted twice. All 52 tests pass after these changes, including
independent symbolic differentiation and maximal instantaneous joint-work
forcing. A remaining limitation is that a constant worst-case force budget
grows indefinitely with the requested duration. Next investigate integrable
force envelopes for genuinely receding environments; this can answer a new
all-future question rather than extending the same finite trajectories.

## Fifth cycle — integrable recession, 2026-11-06

| Hypothesis | Executed evidence | Decision |
|---|---|---|
| A decaying environment can give finite total work/torque | Derived positive-series and closed-form integrated companion envelopes; checked independent quadrature | Replace epsilon*T by an all-future integral when justified |
| Exact symmetry is necessary for an all-future guarantee | Joint-barrier proof with alpha_cap=1 and finite integrated forcing; 4,941 positive candidates in six scenarios | Reject necessity in this stated smooth Newtonian model |
| Recession must be imposed as a whole future path | Derived sufficient initial conditions for a reciprocal softened pair; all three premises ball-validated | A closed pair surrogate can supply the envelope, without predicting halo deformation |
| Uncertainty removes all useful all-future coverage | Pair case 858/1024; 1% state balls and ±10% mass give 768/1024 | Retain a conditional methods result |
| Numerical nonescape supplies the infinite-time claim | 120 deliberately weak-margin finite challenges survive, but proof includes the unevaluated tail analytically | Explicitly separate evidence and theorem |
| Cosmic isolation is original | Read Busha et al. §§II.2 and IV.1–IV.2 | Reject that interpretation; no originality established |
| Earlier independent checks covered both outcomes | The first 18 Radau samples all happened to stay inside; added 11 targeted checks including 8 exits | Close the sampling gap; no exit disagreements |

The tighter controls reduce the largest selected work residual to 1.91e-13.
The final arithmetic audit validates 52,756 positive candidates, including
12 dense-search gains and 81 additional baseline candidates that were not in
the earlier validation totals. All 58 tests pass. The checker now rejects an
unspecified custom force envelope rather than silently substituting a zero
budget, and explicitly verifies the exact threshold used in the first-crossing
comparison. Historical stored candidates were rechecked after those changes.

A plotting call initially passed a distance array to a scalar-distance helper;
the plotting code now evaluates each distance explicitly. No physical model
or numerical experiment was changed to obtain the figure.

The primary remaining physical limitation is now clear: a forever-receding
companion leaves the regime where instantaneous Newtonian interaction gives a
controlled global relativistic description. This model theorem does not settle
the GR remainder. Larger mock grids cannot fix that limitation. Next priority
is a justified local relativistic tidal envelope or a controlled late-time
remainder; a realistic environmental/mock-simulation comparison is also needed
before a methods-publication claim.

## Sixth cycle — exact curvature and the horizon, 2026-11-06

| Hypothesis / concern | Executed evidence | Decision |
|---|---|---|
| Recession beyond the cosmological horizon destroys the local tidal decay mechanism | Derived Kottler Riemann tensor in outgoing Eddington–Finkelstein coordinates; verified a parallel-propagated tetrad and tidal eigenvalues | Reject this stronger concern for the exact radial test-geodesic model |
| A regular coordinate result is only a cancellation artifact | Independent metric derivatives give Ricci=3H²g and Kretschmann=24H^4+48M²/R^6 | Curvature is regular at the cosmological horizon |
| The mass-related tide has a finite all-future proper-time integral | Comparison proof plus independent inverse-radius quadrature; four crossing examples respect the analytical upper bound | Retain a precise relativistic external-curvature example |
| The whole cosmological tide vanishes | Exact tensor contains persistent H²I plus decaying trace-free mass term | Reject; background expansion still matters for local confinement |
| This upgrades the earlier 858 tracer classifications to full GR | The calculation is single-centre and infinitesimal; finite-size self-gravity and remainders are absent | Explicitly reject that upgrade |
| Tidal formulas are new | Verified Vandeev & Semenova (2021), §§3–4 | Independent verification and application only |

The symbolic metric calculation passed in 4.7 seconds. Four exact radial
examples cross the horizon at proper times between .203 and 7.389 Hubble
units; the maximum scaled geodesic-energy residual is 9.02e-16. All 61 tests
pass. No additional mock population was needed to answer this geometric
question. The next theoretical uncertainty is now a finite-region remainder
and host self-gravity, rather than the existence of local decaying curvature
across the horizon.

## Seventh cycle — originality and classical equivalence, 2026-11-06

The user explicitly requested a candid assessment of paper readiness and
whether anything was previously unknown, and then emphasized preserving the
work record. The priority therefore shifted from more curvature calculations
to a direct prior-art equivalence check and an external-formula benchmark.

| Hypothesis / concern | Executed evidence | Decision |
|---|---|---|
| The joint energy/angular-momentum barrier might be a new static principle | Extended reading of Stücker et al. §2.3 and Appendix A; derived G_b = E - V_eff(b) for exact static states | Reject this originality claim |
| The static method gains coverage beyond the established E,L barrier | Both classify 921/1024 for the frozen initial tide and 895/1024 for fixed de Sitter; independent polynomial roots agree at all 2,048 points | No static coverage advantage; energy-only gains are already known |
| A currently frozen-bound orbit necessarily remains bound in the evolving model | Of 47 unresolved-by-certificate frozen-bound states, 26 escape and 21 are retained under analytical tail conditions | Do not apply a static label outside its model assumptions |
| Negative sufficient margin means physical escape | The same 21 retained cases have initially nonpositive margins | Explicitly preserve unresolved status |
| An equal final count means equal dynamics | Known evolving-retained and fixed-de-Sitter sets each have 895 entries but differ in six IDs | Record membership as well as aggregate counts; 103 other states are not dynamically classified here |
| More validated inequalities establish publication-level novelty | Barrier verification, cosmic isolation, Kottler tides and joint invariants have prior art | Retain only a specialized nonautonomous methods candidate |

All 47 selected orbits were run with both DOP853 and tighter Radau tolerances,
for 94 new integrations and zero outcome disagreements. The largest work
residuals are 4.71e-10 and 2.45e-13, respectively. The maximum exit-time
difference is 2.64e-9. The static identity error is at most 1.78e-15. The main
run took 362.69 seconds; all 64 tests pass in 6.87 seconds. These integrations
are not interval propagation and are not counted as additional Arb candidates.

New source scopes are recorded in `references/source_manifest.json` and
`references/related_work.md`: the adiabatic-stripping paper's relevant full-text
sections, Peñarrubia (2019) metadata/abstract, and Scheeres & Brown (2023)
abstract/introduction. A failed full-HTML fetch is explicitly recorded; no
unread equations are treated as verified. Search misses do not prove novelty.

The old `opportunities.md` opening was stale (it still described cycle two and
unimplemented mass growth). It now points to the current assessment while
preserving the older decisions as history. The overlap comparison was computed
from the saved CSVs after the expensive run and added to the summary and script;
no orbit was rerun or changed to obtain that comparison. The original run log
is retained. Source, raw CSVs, numerical controls, derivation, figure, references
and interpretation are linked from `docs/novelty_assessment.md`.

Decision: not yet an established original discovery or a submission-ready
original paper. The next discriminating comparison should use equal-assumptions
nonautonomous reachability/barrier methods; realistic budgets are needed for
an applied use case. Full finite-size GR is a separate possible contribution,
not a requirement for a properly scoped Newtonian methods paper. Avoid further
population expansion that does not distinguish these possibilities.

Final staged-diff inspection flagged CRLF endings from Python's default CSV
writer. The three new CSVs were normalized to LF and the writer now requests
LF explicitly. Parsed field values were checked unchanged; artifact hashes
were refreshed. This formatting fix does not change any numerical result.

## Continuous follow-up — established comparison mathematics, 2026-11-06

The user questioned the round-by-round delivery. The numbering is only an
internal record; the existing authorization covers autonomous continuation.
The preceding originality question was therefore followed directly into an
equal-assumptions nonautonomous comparison, without requesting another decision.
The README now describes ongoing research rather than using a cycle count as
its headline. Historical checkpoints remain intact for traceability.

The key new source inspection was Prajna & Jadbabaie §3.3 and Theorem 3,
which explicitly treats integral constraints. A locally downloaded author PDF
resolved web-viewer timeouts. Bihari's publisher metadata was verified but its
subscription text was not read. An incorrect search-supplied DML handle was
rejected. Source scope, hash and failed retrieval details are preserved.

We constructed the explicit remaining-budget barrier
`Z=G+R_mass+C(B)*R_force`, mapping the previous proof into established barrier
mathematics. Retaining the state-dependent scalar comparison gives
`X'<=epsilon*M/sqrt(2*(A-X))` and the integrated power condition in
`docs/comparison_followup.md`. The mass-loss timing is handled through a
remaining allowance, not assumed instantaneous or monotone in mass itself.
The new condition provably contains every old positive candidate with identical
inputs. This is an application/refinement of known mathematics, not a new
general uncertainty-verification principle.

The executed comparison reused the same 1,024 states in 13 scenarios and the
same annulus grids. Every historical linear label was reproduced. The nonlinear
route adds 32 scenario-state labels, including 658 to 676 in the longer
near-companion case, and loses none. All 10,057 new-route positive candidates
pass 128-bit Arb checks. Twenty-two selected gain cases were challenged by
instantaneously maximal joint-work forcing; none violated the annulus and the
largest work residual was 5.60e-10. A state may appear in several scenarios;
these are not 32 newly observed objects. No extra independent trajectory solver
or interval trajectory propagation is claimed for this batch.

The first run emitted all artifacts but its tool session later reported exit
143 for an unknown reason. It was preserved and the entire experiment was
repeated under a subprocess wrapper: clean exit 0 and identical numerical
summary fields. The second run took 55.48 seconds, including 13.05 seconds of
linear and 17.20 seconds of nonlinear candidate evaluation. Timings vary with
local execution and are not a robust speed benchmark. The duplicate run is
not added to scientific sample totals. All 71 tests pass in 9.07 seconds.

Decision: the generic proof framework now has an explicit prior-art mapping,
and the stronger standard scalar estimate provides only modest coverage gains.
Further small scalar refinements and larger idealized samples are deprioritized.
A useful next contribution needs defensible physical input budgets/application,
or a precisely stronger theoretical statement. The report, code, numerical
evidence, rejected interpretations and this decision form one continuing chain
of work, rather than approval-gated research rounds.
## Continuous follow-up — internal redistribution and timing, 2026-11-06

The user reiterated autonomous continuation without repeated questions.
Ordinary research choices, local calculations and documentation proceeded
under the existing project authorization. No external submission, messaging,
paid compute or additional agent was used. The scientific choice was to test
the physical fixed-shape assumption identified as the principal limitation
in the preceding comparison audit, rather than enlarge an unchanged sample.

| Hypothesis or decision point | Discriminating evidence | Decision |
|---|---|---|
| Total mass history suffices after relaxing fixed halo shape | A smooth constant-mass expansion can remove the attractive well; a nonzero-L radial inequality proves eventual departure in that unrestricted class | Reject the extension; keep the old theorem's fixed-shape scope |
| Identical endpoint profiles restore the same orbital outcome | A near-barrier de Sitter orbit escapes after a 5% core excursion and return, with two independent solvers agreeing | Endpoint changes are inadequate; count cumulative harmful variation |
| The correct spatial input is total mass lost | Exterior shells cancel in relative potential, while internal dilution changes enclosed mass | Derive a profile-independent enclosed-mass erosion budget |
| A useful sufficient guarantee survives some profile variation | Independent Arb checks confirm 2,614 positive initial candidates over eight declared scenarios | Retain the conditional extension, with explicit profile assumptions |
| Loss of a sufficient label means escape | Of 72 selected fixed-time history challenges, 71 have positive terminal retention checks and one escapes | Preserve unresolved initial labels |
| The coverage loss is only a loose proof | Holding duration and amplitude fixed, early rapid expansion retains all 24 selected states while pericentre-timed expansion escapes in 20 | Timing uncertainty has real reachable consequences in the allowed model class |
| Closed-cycle heating is original physics | Pontzen & Governato §3 explicitly treats this mechanism and phase dependence | Reject mechanism novelty; keep the specific scope/implementation result |

The general identity is `D_b(r,t)=integral_r^b M_enc(u,t)/u^2 du` and
`G_b'=-partial_t D_b-alpha'*r^2/2+f.w`. Integrating the negative enclosed-mass
variation gives a profile-work allowance. The previous remaining-budget
comparison extends with `A=M/b`; the Plummer specialization includes every
upward traversal of the core scale, with exact repeated-expansion accounting.
Spherical redistribution does not incur fictitious torque. The derivation,
assumptions and an unrestricted-shape impossibility construction are in
`docs/profile_evolution.md`.

We reused the original 1,024 mock initial states. Allowing one expansion from
scale .05 to .0525/.06/.075/.1/.15 gives 766/374/119/6/0 positive candidates,
against 874 for a fixed core. Two .05-to-.06 traversals give 175; one traversal
with mass-loss allowance .01 and external impulse .01 gives 300. All 2,614
positive scalar inequalities pass independent 128-bit Arb calculations.
Twenty-four positive-candidate orbit challenges find no annulus violation.

From the 500 states losing their initial guarantee at .06, a recorded
rank-based rule selects 24. Early/late/closed-excursion histories give 72
challenges: 71 analytically certified tails and one escape (state 142, late
expansion). This motivated an immediate timing experiment, without asking
the user to select another step. The first pericentre of each unchanged
orbit is found independently. At duration .1, pericentre timing escapes in
10 cases versus zero for early expansion. At duration .002, it escapes in
20 cases versus zero. All remaining timed cases receive positive terminal
checks; the 24 previously computed early/slow controls are reused, not
counted again. These are per-tracer stress histories, not one common halo
history and not an astrophysical population fraction.

There are 171 distinct primary Cartesian challenges across the two new
experiments, 13 additional radial-Radau controls, and 24 baseline pericentre
location integrations, excluding exploratory runs, unit tests and the
reproduction below. The 71 initial-batch and 42 timing-batch retained tails
also pass Arb checks. Maximum work residuals are 1.81e-8 (initial profile
batch) and 4.53e-9 (timing batch). Radau agrees on the inspected exit events;
the earlier lone untimed exit is specifically rechecked in the follow-up.
No interval ODE propagation was performed. The full suite passes 78 tests
in 10.21 seconds.

Source audit: Du et al. 2024 supplies relevant profile-evolution modeling
context; its calibrated tracks were not treated as rigorous continuous-time
future bounds. Pontzen & Governato 2012 supplies direct mechanism prior art.
Van den Bosch et al. was inspected only at metadata/abstract level. Reading
scopes and local HTML snapshot hashes are in the source manifest. No public
simulation code or raw author dataset was run in this follow-up.

Execution anomaly: the first main profile script produced the final summary
and figures but its tool session reported exit 143. The cause is unknown.
We preserved `first_run.log` and `first_run_summary.json`, then reran the
entire calculation through a subprocess wrapper. It exited 0 with identical
data bytes and identical numerical summary apart from elapsed time. The
second run is not a new sample. One dead conditional in a summary expression
was simplified between runs without changing its value. The timing script
exited 0 and records that receipt separately. Figure layout was inspected.

Decision: the uncertainty interface now has a precise physical meaning,
but realistic constraints on enclosed mass and timing remain missing.
Replacing the prescribed halo by a defensible self-consistent history or
a rigorously bounded model is more valuable than further scalar tuning.
The work is reproducible and critically tested; no established original
physics discovery or submission-ready original paper is claimed.

## 2026-11-06 — Finite transport energy and a self-consistent counter-benchmark

User instruction remains autonomous continuation with an audit trail. The
selected uncertainty was physical realizability of the previously prescribed
profile histories, rather than expanding the same mock grid.

| Hypothesis | Test / finding | Decision |
|---|---|---|
| A global Plummer scale history can be read directly as finite-energy mass flow | Continuity fixes mean radial velocity to s_dot r/s; the second moment diverges logarithmically | Reject that interpretation without cutoff or localization; preserve the externally prescribed tracer calculations |
| Removing infinite transport cost removes the observed escape | Finite cutoff at κ=20 and a 1% peak bulk-kinetic floor leave 9/24 targeted escapes versus 0/24 early controls | Reject; this is still only a necessary source admissibility condition |
| Finite negative mass variation is a suitable premise for all bounded evolving systems | A known self-consistent periodic Kurth ball has bounded support but positive erosion on every cycle | Reject universal applicability of the premise; the sufficient theorem itself remains valid |
| Adding a positive cosmological tide to Kurth scaling is new | Fimin 2026 §3.5 explicitly gives the equation; 2021 beam work also has time-dependent focusing | Reject novelty of the kinetic construction |
| Retaining collective dynamics can certify the benchmark | Exact phase invariants plus rational scale-energy barriers prove .3<R<.6 in both constant-Λ and LCDM | Use as a benchmark, not a generic stability theorem |

The new derivation and all assumptions are in `docs/finite_profiles.md`.
For the truncated Plummer law, the physical mass is 1.0118622243254671 while
the unchanged interior amplitude is 1.0156590782315549. Matching interior
force, rather than silently renormalizing, preserves the intended comparison.
The 24 states and baseline pericentre times are reused from the previous
experiment. Five ramp durations and two timings give 240 new radial runs.
Pericentre escape counts are 20, 20, 17, 10, 9 as duration increases from
.002 through .0144219, .0456060, .1 to .1442189. Early controls retain all 24
at every duration. All 164 retained endpoints pass 128-bit Arb checks within
the final cutoff; no endpoint error tube is claimed. Four Radau controls
agree to 4.16e-10 in radius. Maximum primary work residual is 9.79e-9.
The bulk-floor ratios are relative to initial gravitational self-energy,
not bounds on total energy injection or proofs of collisionless evolution.

Two additional finite-cutoff trajectories revisit the deliberately selected
5% closed-excursion example: fixed stays retained, closed escapes at 4.3572954.
Its peak bulk floor is .13203 times the initial self-energy magnitude. These
two are separate from the 240 matched scan runs, and are not population data.

The independent physical model is the established Kurth weak Vlasov–Poisson
family. We derived its transport, Jacobian, Poisson, phase-support and energy
identities; tested its published zero-tide period; and sampled its exact
conditional velocity law. Two integrations use constant-Λ and LCDM tides,
each with 64 physical characteristics to time 20. The force comes from the
analytic self-consistent density, not a finite-particle force estimate.
Direct/scaled position discrepancy is at most 3.97e-14; total energy/work
residual is at most 2.00e-15. Two short Radau controls, with three particles
each, agree on the scale state to 6.42e-14. This is not a perturbation-stability
experiment or a validated nonlinear Vlasov solver.

For the exact rational initial parameters, an all-future scale annulus
(.3,.6) is checked with Fraction arithmetic, independent of numerical endpoint
roundoff. In constant Λ the scale oscillates between .345712960719717 and
.48; each complete expansion consumes 1.2138596044 units of the earlier
erosion allowance. Infinite repetition gives infinite allowance despite
permanent confinement. No asymptotic-oscillation theorem for LCDM is claimed.

The new experiment ran once under a subprocess wrapper and exited 0 in
135.61 seconds. There is no reproduction counted as new evidence. All 86
tests pass in 11.57 seconds; the scientific figure was visually inspected.
Raw trajectories, initial kinetic sample, scalar checks, exact margins and
execution receipt are saved. Three primary sources are hashed with reading
scopes; the conference PDF web timeout and gzip HTML decoding were retrieval
issues, not scientific failures.

Decision: stop tuning a variation-only all-future premise on additional
prescribed mocks. Test whether collective phase/scale information survives
controlled kinetic departures from the special exact family. A residual
force bound must be justified dynamically; extrapolating a finite simulation
forever would repeat the original gap. The present outcome is a useful model
correction and a reproducible methodological limitation, with no established
original-physics discovery or submission-ready original paper.

## 2026-11-07: self-consistent validation, source defect, and closed comparison

The user's instruction is to work autonomously until a reviewable result,
not to treat each experiment or commit as a stopping point. The acceptance
scope here was a complete numerical-methods investigation: a defined question,
proof and limitations, self-consistent perturbation experiment, external
implementation, independent controls, reproducible evidence and an honest
publication assessment. No external messages or submissions were authorized
or performed.

The experiment begins from exact reduced Kurth samples, using a canonical
nonhomologous radial velocity kick. It preserves continuum density, angular
momentum and Casimirs, and removes the first-order bulk radial moment. Its
exact kinetic increment at epsilon .05 is 2 C epsilon^2/(147 R0^2), or
7.95918e-5. The independent solver uses positive radial mass deposition and
fresh self-gravity at each kick. It does not evolve under an analytic Kurth
force. Four initial tests check sampling, radial force and energy, discrete
shell ties, mass and angular momentum. A QUADPACK subinterval-limit failure
was a test-setup issue and was corrected without changing a physical equation.

The pinned external radVP implementation initially disagreed badly with the
known compact solution. Original outputs were saved before alteration.
Inspection isolated missing radius factors in PIC_general.cpp line 272.
An eight-case minimal C++ probe invokes the unmodified routine without any
trajectory integrator or cosmological adapter. It returns 5 pi rho h^2/3
instead of 4 pi rho h^3/3 at the first node. Exact symbolic algebra verifies
the ratio and the downstream grid-mass offset. Adding the missing factors
restores the direct mass to 2.22e-16 relative precision. A scripted fresh build
reproduces both probe CSV files byte for byte.

Five original and five corrected external trajectories use matched initial
hashes. Five independent-mesh trajectories provide comparison, and are
explicitly reused in the corrected summaries rather than counted twice.
The fine known-solution scale error falls from .0297053 to 8.11674e-5; the
independent mesh gives 3.73911e-5. The original code deletes 13/32768 particles
in this case; the corrected code deletes none. A distinct zero-tide Newtonian
similarity experiment, lambda=.4 with 104 matched output times, improves from
.0228080 normalized disagreement to 6.88e-15. The first-node force defect is
nonuniform; finite-p bulk norms may still converge. Author experiments use
much larger, differently weighted samples. No claim about invalidity of their
published scientific conclusions is made.

A conditional phase-amplitude theorem is proved in coherent_bound.md.
It retains the collective scale, conserves normalized angular area, and uses
a standard logarithmic-norm growth bound with an annular first-exit argument.
This is an application of established Courant-Snyder and norm-comparison
mathematics. Three additional tests check mesh potential, exact-in-space
residual maxima, and the amplitude estimate against independent physical
ODE integration. All 93 repository tests pass (pytest reports 30.17 s;
wrapper wall time 35.08 s under concurrent computation).

The seven controlled diagnostic runs exit 0 in 667.68 s; the earlier pilot
is retained separately. Base and kick repeat earlier trajectories with
per-step source observers, not a second independent physical method. Separate
time, space and sample refinement expose residual numerical sensitivity.
The main perturbed CDF deviations are .014313, .013870 and .013883, against
unperturbed errors .001104-.001600. At T=4, coherent sampled candidate fractions
are .209351, .227310 and .229813; the variation comparison gives zero. No
candidate violates its amplitude/radius condition at observed steps. These
are finite-step diagnostics, not rigorous continuum or all-future labels.

A noise-free analytic-source control gives variation cost 2.53985368 at T=4
and zero old-condition candidates on the same 80 inner barriers, versus all
initial samples for the exact coherent invariant. Thus the qualitative
variation obstruction is physical information loss, not solely particle
noise. Quantitatively, particle noise increases the base variation cost to
4.57711, and halving radial spacing raises it to 5.17734. No noise-floor
subtraction or continuum variation-convergence claim is made. The unfavorable
static Plummer control retains .973846 under the static energy condition,
while the selected uniform-reference condition has no candidates by .25.
This rejects universal method superiority.

New primary-source reading includes Straub's numerical appendix, Ramming and
Rein's algorithm/Kurth benchmark, Kunze and Ortega's 2025 bifurcating periodic
family, Lund et al.'s Courant-Snyder appendix, and Söderlind's bibliographic
record. Reading limits and hashes are recorded. Targeted searches and the
empty public radVP issues listing do not establish historical priority.

Deliverables are an eight-page integrated PDF, complete proof, detailed
numerical evidence record, Chinese review guide, scientific PNG/SVG figures,
source/adapter scripts, raw results and execution receipts. The first PDF
render exposed missing mathematical glyphs; an explicit font fallback fixes
them. Figure tick overlaps and small legend text were corrected. All eight
final pages were inspected and the text layer retains the required symbols.
117 additional checks reconcile saved summaries, endpoints, source revision,
probe hashes and successful receipts. These are artifact consistency checks,
not additional physical experiments. The source checkout remains pristine.

Conclusion: the local source-code defect is a concrete, independently
reproducible finding suitable for external review. The conditional methods
comparison has a positive near-coherent case, an adverse static case, and an
explicit noise limit. This completes a reviewable investigation rather than
another isolated milestone. It does not establish new cosmological physics,
generic nonlinear Kurth stability, or a submission-ready original-physics
paper. A broader methods paper needs a new rigorous source/error enclosure or
a consequential application; more copies of these mocks would add little.

## 2026-11-07: continued research — a particle-crossing obstruction

After the private author contact, the project resumes with the unresolved
source-error question. Rather than repeat self-consistent trajectory mocks,
the selected falsifiable hypothesis is that negative time variation of an
empirical enclosed-mass field has a nonvanishing fine-sampling bias even in
an exactly stationary continuum equilibrium. Individual outward and inward
crossings cancel in the continuum current but need not cancel after taking
the positive part of each finite-particle mass decrement.

The planned control uses exact harmonic characteristics of the stationary
Kurth distribution, eliminating force, time-integration, and cosmological
adapter errors. It compares an analytic gross-crossing flux, event-resolved
counts, binned mass snapshots, and independent particle-number refinements.
An additional CIC-current calculation tests whether the issue extends to the
actual mesh estimator used in this repository. IID and Sobol samples must be
distinguished; a Poisson/Skellam prediction is an IID asymptotic expectation,
not a deterministic correction for the earlier interacting Sobol runs.

The potential result is a quantitative obstruction and a joint-resolution
condition, not a new gravitational force. Known particle noise, level-crossing
theory and Poisson-difference statistics are prior art. Historical priority
for the specific confinement-budget application is not assumed.

### Completed evidence and decision

The hypothesis survives analytic and numerical falsification. For the exact
stationary Kurth source, normalized outward flux is
j(x)=2*x^2*sqrt(1-x^2)/pi per unit oscillator phase. Over one radial period,
event-first empirical negative variation tends to pi*j, while taking N to
infinity at fixed time bins first gives zero. At N*delta -> kappa, the IID
expected rate is j*exp(-2*kappa*j)*(I0+I1)(2*kappa*j). A multinomial bound
proves consistency when N*delta -> infinity. These are calculations of a
specific nonlinear estimator, not a claim that particle noise is new.

At x=.5 and N=262144, 24 IID seeds give apparent losses .016419, .304259 and
.432688 for sqrt(N), N and N^2 time bins, against zero true loss and the
analytic event-first limit .433013. Eighty-four eligible IID groups agree
with the no-fit Poisson prediction at RMS .001476 of gross loss. Sobol
samples improve the nine-phase CDF error substantially but retain the gross
crossing limit. The suite has 288 particle samples; its 11520 diagnostic rows
reuse those samples and are not independent physical simulations.

An exact variance identity for the repository's CIC current identifies the
separate Nh dependence. There are 512 independent IID ensembles per N,
with reused radius/width measurements explicitly identified. Differentiating
the actual RadialMassMesh implementation confirms the analytic current.
The combined exact-source sweep completed in 72.55 seconds.

The inverse-radius integrated event work has mean pi/2 per period despite
zero continuum erosion. Its single-particle second moment diverges. Ordinary
SEM reporting for the origin integral was therefore removed during analysis;
only empirical replicate spread is retained. The annulus starting at .1 has
finite variance. A direct phase-space argument establishes the tail issue;
it is not asserted from a tail fit. This is a limitation of the proposed
diagnostic's uncertainty, not evidence for singular physical evolution.

Six additional controls feed exact stationary trajectories (R=.4, C=.3744,
alpha=1, T=4) into the pre-existing diagnostic. They take 390.03 seconds.
Halving only h improves maximum sampled CDF error from .001917 to .001213,
yet raises inferred work from 2.86342 to 3.68776 and reduces variation labels
from .815552 to .550568. Doubling only N increases coverage to .937164.
The fine and second-seed variation coverages are .766586 and .773468.
Every exact continuum trajectory remains inside .4, and all sampled
candidate-violation counts are zero. Missing sufficient labels do not mean
escape. The coherent criterion retains .490753-.573761 and is worse than
the variation criterion in all six stationary controls. This adverse result
is retained alongside the earlier favorable breathing case.

A conditional continuum upper bound now states the missing information:
endpoint mass-error bounds plus a Lipschitz time-derivative remainder, or a
bounded-variation derivative remainder that can include moving-edge jumps.
No input enclosure for the interacting runs has been established. Subtracting
an expected noise floor or slowing output is explicitly rejected as a
deterministic certification procedure. Finite snapshots without temporal
regularity can hide arbitrarily many excursions.

Prior-art review read the overlap/noise discussion in Campos Pinto et al.,
the interpolation viewpoint of Wilhelm and Kirchhart, and the IID stochastic
framework of Deluzet et al. Skellam metadata was verified; its moment formula
was rederived and checked by a direct two-Poisson sum. Direct local PubMed
retrieval returned a challenge page, recorded as such rather than passed off
as an article snapshot. No challenge bypass or new external communication
was performed. Source reading scopes and hashes are retained.

Six new tests check independent physical crossing positions, direct snapshot
counts, conditional velocity quadrature, Poisson moments, radial integration,
hidden oscillations with endpoint errors, and the existing CIC mesh derivative.
The default environment initially reported 88 passed and 8 skipped because
the previously installed optional flint package was outside the import path.
Loading the existing tmp/validation dependency restores the complete result:
99 passed in 11.87 seconds. No package upgrade was needed. Separate artifact
checks reconcile all raw results and execution hashes; they are not additional
physical tests. Final PNG/SVG plots were visually checked after correcting a
title overlap introduced while adding explanatory footers.

The result changes the interpretation of the project's own candidate counts:
density convergence alone cannot validate a variation-based budget, and a
matched coherent reference still needs source-error control. The existing
noise-free breathing obstruction remains valid. The next scientifically useful
step is a justified source/temporal enclosure outside the exact family, or a
consequential application with an independently controlled field. More copies
of the stationary benchmark would add little. Publication potential is a
focused methods investigation, with novelty and practical usefulness still
to be established; it is not a new-physics paper.

## 2026-11-07 — Constructive continuum enclosure outside homologous motion

Continued at the user's request. The next test is a finite stationary Kurth
core plus a cold, rotating, spherical continuum of shells with a nonhomologous
radial kick. Before shell crossing, shell theorem reduces each shell to an
autonomous radial equation with its enclosed mass as a label. This is a
measure-valued Vlasov source, not a smooth distribution and not a prescribed
time-dependent potential. It is related to established Einstein-cluster and
cold-stream models; neither the source class nor shell theorem is a novelty
claim.

The decisive uncertainty is whether shell ordering and the positive-current
work can both be enclosed on a useful time interval. The planned proof uses
an energy tube, a sensitivity bound for the continuum shell Jacobian, and a
logarithmic-norm defect estimate around a second-order analytic approximation.
Arb checks the explicit inequalities for every label/time cell. Independent
ODE trajectories will be diagnostics rather than premises of that proof.
The variation work is evaluated through the continuity equation's positive
current, avoiding finite-particle crossing counts. Failed horizons/amplitudes
will be retained. This does not resolve general interacting-particle errors
or establish all-future confinement after a possible shell crossing.

### Completed enclosure and decision

The construction succeeds on a finite interval. For the main kick .015 and
T=4, 256 label cells and 512 time cells give r_s >= .04216489464 and
W in [.03374999482,.04173360247]. All label and time values are covered,
not only nodes. A local energy barrier keeps each independent shell ODE in
a compact tube; the strictly positive parameter Jacobian then establishes
that this ODE family reconstructs a self-consistent Vlasov measure. The
stationary finite Kurth core remains dynamically unaffected by exterior
shells. No point-mass energy singularity was introduced.

The first-order approximation's work enclosure is much wider. Including
the analytic second-order term and enclosing the remaining nonlinear defect
raises labelled tracer count from 1249 to 1271 on the same 2907-state grid.
Increasing arithmetic precision to 192 bits preserves those 1271 labels.
Label/time refinements from 32x64 to 512x1024 increase labels from 1250 to
1272 and tighten the upper work bound from .05509294 to .04090769. The
explicit defect estimate remains conservative under mesh refinement.

Independent nonlinear ODE/quadrature controls at 128, 256 and 512 source
labels approach work .03778416, within the proved interval. The main
second-order position error bound is .00102715 versus a sampled discrepancy
3.42e-5. The observed spread of fractional shell radii is 2.732%, confirming
that the evolved source does not share one scale factor. Energy drifts are
at floating rounding scale, but energy conservation alone is not used as
an error estimate.

Both tracer controls (257/513 source labels and dt .002/.001) show zero
boundary crossings among certified states. The full grid contains 1564
crossing states in both controls. The largest certified sampled radius is
.815426, below the .9 boundary. Of the certified grid states, 275 begin in
the evolving shell region and 239 start below it and traverse it in the
numerical control; the result includes exposure to the changing interior
field. Grid counts are not probabilities or source mass fractions, and
crossing this finite radius is not an all-future escape classification.

The method also proves the weaker kick .01 source to T=12 (about five
small-amplitude radial periods), with r_s >= .00818565 and W <= .09176649.
It fails to prove ordering at T=20. Kick .02 at T=4 also fails the ordering
bound despite positive sampled Jacobian .0524149; kick .03 fails the
implemented energy-tube search. Neither failure is labelled as physical
crossing or escape. Rejected sources cannot authorize tracer certificates.

The suite executes 16 interval configurations, five source controls and two
tracer controls in 46.54 seconds. Seven new tests independently exercise
the physical identities, nonlinear approximation, interval containment and
rejection path. Full tests: 106 passed in 12.53 seconds. The separate
artifact audit passes 181 consistency checks. PNG/SVG figures were inspected
and a colorbar/axis overlap was corrected before completion. Code, per-cell
bounds, raw reference and tracer outputs, hash receipts, failures and full
proof are saved in the repository.

Primary-source review identifies Gair (2001) and Böhmer–Harko (2007) as clear
prior art for rotating-shell dynamics, Lambda circular balance, oscillation
and crossing restrictions. Their accessible arXiv HTML snapshots are hashed;
the publisher route for the latter failed and was not bypassed. Szybka–
Rutkowski (2020) introduction/model was also checked through the web tool.
The new source class, flux identity and logarithmic-norm principle are not
claimed as discoveries.

This establishes a constructive, nonvacuous finite-time error-controlled
benchmark beyond a homologously breathing source. It does not solve the
general smooth or multistream Vlasov error problem. The source is cold in
radial velocity and angular-momentum magnitude, and the proof ends before
unverified shell crossing. The worthwhile next uncertainty is extending
the enclosed current/force representation to nonzero velocity dispersion;
more copies of the same cold benchmark would add little. No external
messages, publication or submission occurred in this continuation.

The complete reproduction was subsequently run again in 40.51 seconds.
Scientific values and tracer masks reproduced. The runner's hash receipt now
includes only outputs it owns, so re-running analysis cannot invalidate an
execution receipt by changing a previously present derived file. SVG IDs and
date metadata are fixed for reproducible figure hashing. The original and
repeat execution logs are both retained. This packaging correction changed
no source model, proof inequality or test expectation.

The staged-file whitespace check then found that Python's CSV default had
written CRLF line endings. The runner now explicitly writes LF, and the
complete suite was regenerated from that final runner so receipt hashes
refer to the actual executing code and exact stored bytes. This is a file
format correction; no scientific data were hand-edited. The final execution
log is retained separately from the first two runs.
The final generation took 41.52 seconds and the 181-check artifact audit
passed again after regeneration and analysis.

## 2026-11-07 — nonzero velocity dispersion, pair energy, and a short horizon

Continued autonomously after the user's request; no approval question or
external communication was needed. The pre-experiment hypotheses and failure
criteria are saved in `docs/warm_shell_plan.md`. The intended uncertainty was
whether the cold continuum result survives broadening velocity, rather than
whether another cold run reproduces the same result.

The outer source now has independent uniform half-widths in radial velocity
and squared angular momentum. Broadening both makes its initial phase density
an ordinary bounded waterbag with sharp edges. One width alone would leave
a singular family not covered by the implemented existence argument, so
that case is explicitly rejected. The both-zero case remains the established
cold limit. The core remains the separately known finite stationary Kurth
source; its unbounded phase density is not inserted into a bounded-data
existence theorem.

Derived a coupling bound using the ordered cold mass CDF. Warm trajectories
are not assigned a fixed enclosed mass, and may cross. A first-exit transport
tube bounds their force and support. A short-time sensitivity improvement
uses the zero initial position derivative error. The current formula changes
from cold equality to a warm inequality: gross outward current bounds positive
net current. A zero-mean warm initial-velocity control confirms why these
quantities cannot be identified.

Derived and independently checked an exact spherical pair-energy rearrangement.
For initially ordered labels, reversing radial order contributes a nonnegative
crossing penalty to the labelled potential energy. Within the independently
proved convex tube, energy conservation bounds radial kinetic energy and
therefore gross current. The energy argument is not used to prove its own
support assumption: an L2 displacement bound alone cannot exclude low-mass
escaping particles. This avoids a circular confinement argument.

Main parameters: cold kick .015, radial half-width .005, squared-angular-
momentum half-width .0005, T=.25, trial tube .005. With 128 label/time cells,
the cold Jacobian bound is .0763872123 and the warm displacement bound is
.0042187837. The direct work upper bound .0152466319 is improved by energy
to .0119996621 (about 21.3%). Strict relative-energy checks certify 1319 of
2907 specified tracers. Increasing to 256 cells gives work .0119925873 and
the same labels; 192-bit arithmetic also preserves the main values/labels.

Three joint quadrature refinements use 1152, 6400 and 25088 interacting
spherical particles, re-sorted at every kick with symmetric treatment of
equal-radius ties. Their gross work approaches .0039315533, below the
certificate's upper bound; the finest sampled source displacement .0013071402
lies inside the tube. None of the 1319 certified tracer states crosses .9;
483 states in the full grid do. The largest certified sampled radius is
.7929726746. A fixed-6400-particle halved-time-step run changes the gross
work by about 5.83e-9. These controls are not continuum error estimates.

Because T=.25 is only about 0.10–0.12 of a radial period, added an elementary
comparison on exactly the same grid and source enclosure. The global local
acceleration bound A=12.5 gives |q(t)|<=|q0+t v0|+A t^2/2; strict Arb endpoint
checks certify 371 states, all included in the 1319 energy labels. This
demonstrates nonvacuous improvement over that simple comparator, not optimality
against a full reachable-set method. Comparing this warm count directly to
the cold T=4 count would confound unequal horizons and is explicitly avoided.

The negative result is material. With widths .001 and .0001, the selected
T=.35 and .4 tests pass but T=.5 with tube .02 fails. A T=1 positive example
uses widths as small as 1e-7 and 1e-8. At the main widths and T=4, the
comparison candidate/tube ratio reaches roughly 2.5e24. Since the bootstrap
fails, this is a failed-comparison diagnostic, not a gigantic valid orbit
error bound. Long numerical controls remain near the cold source and show
mass reordering, but do not validate a continuum long-time conclusion.

Recorded 12 full interval configurations, 44 horizon/width scan points and
six numerical controls. The initial exploratory run took 37.40 seconds; the
final runner with an extra fixed-quadrature time-step control took 87.01
seconds while sharing CPU with the test suite. Scientific values reproduce.
Full tests: 113 passed in 68.49 seconds. The separate artifact audit passes
138 checks, including independent initial-energy labels, numerical containment,
failed-source rejection, the elementary comparator and source/output hashes.
The four-panel PNG/SVG figure was visually inspected and has no clipped labels.
Both execution logs, raw trajectories, source retrieval receipts, proofs and
code are retained. The old cold-source code was not changed.

Primary-source review covered Körner–Rein (2021), theorem 2.2 and sections
3.1–3.5, and Iacobelli (2022), introduction, section 2.2 and section 3 through
theorem 3.1. Article bodies were archived and checked against their titles
and scientific content. Hauray's lecture abstract/introduction was read;
subsequent requests returned 403, so its later theorems are not used. The
report distinguishes the known bounded-data theory from the local prescribed-
field adaptation needed here. No priority or new-physics claim is made.

This extension removes the cold outer velocity deltas but exposes a severe
time-horizon limitation. The next worthwhile uncertainty is whether a
comparison preserving restoring-force signs, or a suitable relative-energy
control of the actual current, avoids exponential loss. Merely refining
the same quadrature will not resolve that issue. A support/energy bootstrap
must remain noncircular, and general smooth interacting simulations remain
unvalidated. No mail, publication or submission occurred in this continuation.

## 2026-11-08 — Public radVP report

The formula, mesh tests and reproducer are available in [radVP issue 1](https://github.com/c-straub/radVP/issues/1).

## 2026-11-08 — remaining directions and acceptance criteria

In response to the user's question about directions still worth pursuing,
reviewed the warm proof's time limitation, the particle-variation obstruction,
and the completed radVP outreach. Updated docs/opportunities.md with a current
priority section and explicitly marked its older decisions as historical.

The main target is a fixed-width warm continuum guarantee beyond T=.25:
first T=1, then at least one reference radial period if attainable. The
candidate approaches retain restoring-force signs or use relative energy,
without treating an L2 energy estimate as an independent support proof.
A complementary target is a net-current enclosure that recovers zero erosion
in stationary controls rather than charging gross particle traffic. A stronger
same-horizon, same-assumption baseline is an acceptance gate for methods claims.
The radVP branch is scoped to paired reproductions of a selected set of
published configurations, with independent discretization controls; its
possible outcomes include negligible effects on the selected observables.

Rechecked the primary article pages for Iacobelli (2022), especially the
introduction's adapted-distance and bounded-density statements, and Straub
(2024), abstract/introduction. These support the prior-art and proposed
reproduction context, not a claim that a new stability theorem or published
parameter reproduction has been completed. Links and explicit decision tests
are retained in the roadmap. No scientific code or data changed, and no
additional external communication occurred. This is a planning/documentation
update; it does not increment the project's experimental evidence.

## 2026-11-08 — fixed-width warm guarantee extended to T=1

The user authorized execution of the remaining directions. Prioritized the
warm continuum horizon and net-current uncertainty, preserving the original
model and both widths dv=.005, dj=.0005. No additional permission was needed.

Derived a recentered CDF bracket: if delta=R-rc and e=sup|delta|, then
Mw(R)-m(s)=L delta+q with |q|<=L e. Unlike the earlier 2L e absolute bound,
this retains an artificial restoring term without assuming a warm density
or warm stream ordering. An oscillator integral formula also retains the
signed constant angular forcing. Implemented a strict piecewise-constant
Volterra supersolution on complete label/time cells, including its implicit
same-cell contribution. Arb encloses all coefficients and strict conditions;
nonnegative binary64 history sums have a proved rounding allowance tested
against high-precision Arb. A support gap and finite velocity bound close
the continuation argument before energy is used.

The wider support tube invalidated a convenient global convexity premise,
so derived and independently checked the exact labelled-potential secant
identity. A positive secant lower bound suffices for the pair-energy estimate.
An inverse-radius endpoint-moment refinement was also derived and evaluated;
it is weaker than the absolute-current energy estimate in the main case.
That negative result is retained rather than attributed to the improvement.

The main 256-label-cell, 1024-time-cell configuration proves T=1, with
radius error upper .11983572000633815, whole-source support inside
[.23016427999366182,.5698357200063383], and work upper
.05275540170978295. Exactly 1254 of the established 2907 tracer initial
states satisfy the strict finite-time test. Refining to 2048 time cells
gives .05231599083572715 and 1255 states. The 128-by-1024 configuration
and its 192-bit repeat both give 1252 states; work endpoints agree within
1e-10. A coarse 128-by-512 enclosure fails near the final time.

This is a fourfold extension of the demonstrated warm guarantee, with no
reduction of velocity widths. A matched old-horizon T=.25 comparison gives
1320 versus 1319 states, work .0115702315 versus .0119996621. Thus the main
advance is duration, not a large matched-horizon coverage advantage. The
same-width earlier transport estimate fails at T=1. The new tested T=1.05,
1.25 and 2.4 configurations also fail; failed comparisons issue no work or
tracer certificate. The first full reference radial period remains open.

Four independently evolved particle/quadrature controls at T=1 give zero
crossings among the 1254 certified states and 1499 crossings in the full
grid. The finest control's gross work is .0097400937, maximum sampled
source deviation .0031711912, and maximum certified radius .79210171.
Energy drift is below 2.5e-9 across controls. Support extrema remain
quadrature-sensitive; none of these numerical trajectories supplies a proof
input. The source enclosure is deliberately conservative.

Implemented a separate affine-stream reconstruction that sums signed radial
current before taking its positive part. The net/gross integrals at the
finest tested reconstruction are .00920295845/.00973968849, a 5.51%
reduction. Fixed-quadrature time-step halving changes net work by 2.4e-9;
halving the output interval changes it by 4.1e-8. Paired stationary Kurth
streams cancel net current to below 2e-16, with nonzero gross traffic.
The finest warm numerical stream has a negative slope near -.001744.
An initial artifact-audit assertion requiring all these streams to remain
ordered was inapplicable: the reconstruction explicitly permits folds and
the theorem imposes ordering only on its cold reference. Corrected that
audit assumption and preserved the numerical observation. This is not a
continuum-caustic claim. Reconstructed currents lack a continuum error
enclosure and were never substituted into the rigorous work budget.

Identified an analytic obstruction to indefinite refinement of this scalar
method. For a frozen stable oscillator with omega^2=omega_c^2+B, replacing
sin by |sin| gives a positive-kernel transform
coth(pi lambda/(2 omega))/(lambda^2+omega^2). For every B>0 its renewal
denominator has a positive real pole, whereas the signed-kernel solution
is bounded. At r0=.4 the representative poles are enclosed near 3.05844
and 3.97768 for the initial and main-proof CDF slopes. Independently
checked the brackets and half-period integral at 80 decimal digits.
These are comparison artifacts, not physical instability exponents.
The result identifies lost phase correlation as a structural limitation;
it does not prove failure of every possible full-period argument.

The runner records eleven interval configurations, four particle/tracer
controls, five reconstructed-current controls and four stationary-current
controls; elapsed time 149.91 seconds. Full tests: 119 passed in 17.45
seconds. Independent symbolic/artifact audit: 1746 checks, including
pointwise numerical containment and saved hashes. PNG/SVG figures were
generated and the PNG visually inspected. Derivations, exploratory source
snapshots, failed cases, execution/test logs and validation notes are saved
under docs/warm_volterra.md and results/warm_volterra/.

Primary-source context was rechecked for Iacobelli (2022); the 2014
waterbag paper's abstract/method excerpt was available through search but
direct page retrieval failed, so no unseen result is relied upon. The
comparison and reconstruction are not claimed historically novel. The
strong external baseline and selected published radVP impact reproduction
remain separate unfinished directions. No new email, public post, PR,
source push or paper submission was made.

Final repeatability check for the warm Volterra extension: restricted the
runner's receipt to files it actually generates, avoiding accidental inclusion
of pre-existing downstream analysis/audit files on a rerun. Repeated the full
runner in 142.13 seconds; all eighteen scientific output hashes are identical
to the first execution. Retained the first receipt, log and exact runner
snapshot alongside the final ones. The final independent artifact audit has
1749 checks. No scientific coefficient or result changed in this correction.

Also pinned the upstream Parameters/2 input set while reviewing the bounded
radVP impact branch. The README associates it with thesis section 8.4:
nonlinear isotropic k=1, amplitude 1.01, dr=.001, dt=.002, T=200, and a
minimum of 40 million particles. This is at least four trillion particle-time
steps. The cached preprint v1 section 4.4 uses amplitude 1.001 in figure 4.7;
sections A.3/A.5 describe 10–100 million particles. The journal appendix
could not be re-fetched, so its complete per-figure settings are not assumed
identical. Saved exact input files, source hashes and provenance under
results/radvp_impact_inputs/ and docs/outreach/radvp_impact_inputs.md. No
large published-configuration run was launched, and no impact conclusion
is inferred from this input audit.

## 2026-11-14 — Stronger classical comparison and revised assessment

Resumed the accepted roadmap by testing the most immediate uncertainty:
whether the fixed-boundary classifier adds value over a stronger classical
method at identical source information and guarantee level. No widths,
initial distribution, tracer grid or horizons were changed. Derived a
uniform energy upper bound H(t)<=H(0)+W from the existing positive-current
work budget, and used Phi(t,r)>=-M/r to bound outward speed on complete
radial intervals. A barrier at any intermediate radius or a rigorously
lower-bounded travel time greater than T proves finite-time non-crossing.
The proof covers inward turns and uses no sampled trajectory as an input.

The old fixed-boundary criterion is algebraically the classical energy
barrier evaluated at b=.9. Searching interior radii alone adds only two
states in the main T=1 case. Combining it with travel time yields 1307
versus 1254 certificates. At T=.25,.5,.75 the corresponding counts are
2417 versus 1320, 1710 versus 1298, and 1432 versus 1287. Every prior
certificate is retained. Counts improve under 128/512/2048 radial-cell
refinement; the matched 192-bit check preserves membership. The previously
saved finer source also gives the same 1307 final states at T=1.

The full 14-case calculation took 161.39 seconds. In the main case the old
classifier costs .0318 seconds; the new 128/512/2048-cell versions cost
1.74/6.31/24.83 seconds. Shared source proof generation is excluded from
both timings. The gain is coverage at greater cost, not dominance in both.
The shortest positive time margin among the refined reported cases is
2.24074e-5, at T=.5. Both headline 2048-cell CSVs were independently rerun
and reproduced byte for byte.

Validation: 124 full-suite tests passed in 16.39 seconds. The final artifact
audit has 145010 checks, including independent potential/energy formulas,
all saved decisions, 52 flight integrals at 80 decimal digits, refinement
and horizon membership, precision checks, source/input/output hashes and
reproduction receipts. Four saved particle controls have zero crossings
among the 1307 states, with maximum observed radius .824427. The finest
short-time control has zero crossings among 2417 states, maximum .897075.
These are numerical adverse checks, not independent continuum proofs.
The two-panel figure was rendered and visually inspected.

One initial test fixture put its energy above the intended interior
barrier, so the implementation correctly returned no barrier and the test
failed. Corrected the fixture from -1.285 to -1.299; no production inequality
was relaxed. The exploratory floating calculation and this correction are
recorded under results/classical_comparison/. No scientific source-proof
code or previous result file was edited.

Scientific decision: reject a coverage-superiority claim for the old
classifier against this stronger classical comparator. Adopt the available
classical time/barrier test for subsequent tracer comparisons. The shared
source enclosure remains the substantive unresolved task at long times;
no full-period or permanent-confinement result is claimed. Read Tong's
primary central-force notes to verify the classical provenance. No new
cosmological law or historical priority is asserted.

Updated the README, Chinese review, opportunities and originality assessment
to reflect this finding, while retaining the old reports as dated records.
The radVP published-case impact branch was not advanced in this calculation.
No external message or publication was made. The repository is on main but
has no configured remote; a connected GitHub name search returned no matching
repository. Requested the destination URL while continuing local work.
The verified changes are to be committed locally; push requires that missing
destination, not another authorization for an already configured remote.

## 2026-11-14 — Bulk phase modes, sharp edges and full mass rearrangement

Resumed the fixed-width full-period source target after the classical
comparison. The user subsequently authorized repository creation with gh;
origin is now the private GitHub repository TT1nKer/cosmological-local-dynamics,
and the earlier verified work is on main at e3a2e9c. This supersedes the
missing-remote condition recorded above. Routine verified work remains
authorized for direct main commits and pushes.

Derived an interior linear source equation with a stream-mean projection.
Its coherent and relative modes have positive squared frequencies. Arb
encloses the all-time amplitude of this explicit reference by .006744688821.
This avoids the artificial instability from taking the absolute sine kernel,
but does not supply a uniform nonlinear remainder at the spatial boundary.

Falsified that hoped-for global quadratic remainder with an exact shifted
uniform slab. Independent symmetric shifts of size e have zero mean and
preserve each stream's positive label slope, yet put M_s e/(4b)=1.25e
mass inside the original inner edge. Thus bulk linearization misses a
first-order edge term even without folds. Recorded the example as a
kinematic configuration, not a self-consistent evolving solution.

Implemented a continuous affine-label mass reconstruction allowing radial
folds, replacing the earlier staircase particle force for these diagnostics.
Nine physical runs reach T=2.4, including stationary, mesh, time-step,
edge-grid and amplitude controls. Their bulk-reference errors scale nearly
quadratically in the interior but linearly globally. Negative radial slopes
persist among positive-weight streams near the two sharp edges. Their
extrema are mesh-sensitive; no continuum folding theorem or caustic time
is inferred. Position/energy diagnostics are better resolved than slopes.

Constructed a reference retaining the exact CDF rank force while freezing
smooth radial coefficients. Its nonnegative convex crossing potential is
the ordered positive pair-distance integral. Derived its weighted energy,
gradient and completed-square identity. For regular energy-conserving
reference solutions, Arb gives all-time mass-normalized RMS displacement
<=.005343509 and RMS speed <=.012832783. These are L2 statements about a
different model, not uniform support or an existence theorem for either
continuum. Derived and interval-enclosed the same-configuration physical
force defect, quadratic when displacement and angular width scale together.
The defect assumes the very tube still needed for the physical proof.

Seven paired reference runs support the construction. At scale one on the
cosine label grid, final-time global position difference from the numerical
physical model is .000193289 versus .003329695 for the bulk formula.
Halving the kick and both widths gives observed orders 2.052,2.034,2.048
for the new reference. Uniform 256/5 and 512/7 grids give .000168552 and
.000181725, so the precise coefficient is not mesh-converged. Halving dt
changes physical and reference final positions by at most 5.30e-8 and
6.21e-8. Do not compare final-time reference errors to max-time bulk errors
as though the two statistics were identical; both are retained separately.

Validation: 134 full-suite tests passed. The independent artifact audit
records 7238 checks, including exact rational pair identities/gradients,
symbolic force expansion, direct segment integration, alternative physical
self-energy quadrature and 80-digit checks of the Arb enclosures. Repeated
the medium physical run and its reference: all saved arrays match bit for
bit and their CSVs are byte-identical. Recorded separate source/input/output
receipts. The four-panel scientific figure was rendered and inspected.

Read Colombi and Touma's primary 2014 waterbag paper for relevant numerical
prior art. The diagnostic here is not their full adaptive waterbag algorithm,
and no historical originality is established for the reference or energy.
Updated the research report, Chinese review, roadmap, originality assessment
and references. Earlier source certificates and comparison data are unchanged.

Decision: retain the full-rank reference as a candidate, reject a globally
quadratic bulk-CDF approximation at sharp edges, and stop treating extra
scalar mesh refinement as the route to a full-period proof. Next investigate
transport stability permitting folds and the density/full-phase-space
regularity needed to turn average energy into uniform physical control.
The accepted main-width physical source guarantee remains T=1. No new
outreach, public issue, PR or paper submission was made.

## 2026-11-14 — Physical energy/current bootstrap closes a full reference period

The user authorized continued autonomous investigation. Initially examined
whether full-phase-space regularity could replace ordered radial streams
in a transport proof. This led to a more direct possibility: use physical
energy to bound the field's cumulative work and exclude a first annular
exit, without first proving a close reference trajectory. No new density
theorem was assumed or derived. The probability-distance search was not
used in the successful proof.

The decisive algebraic choice is x=1-r0/R. The exact physical labelled
potential difference becomes a quadratic in x with a radius-dependent
coefficient. On a trial annulus A<R<B, a label-dependent positive lower
coefficient gives K+Q²/2-DQ<=Eexc. A fourth inverse-radius moment estimate
then controls integral |V|/R². Keeping K and Q coupled avoids independently
maximizing two incompatible energy budgets. Splitting positive and negative
velocity and retaining the inverse-radius endpoint moment bounds both
directions of current work.

For each source characteristic, its energy relative to either fixed annular
boundary changes by an oriented current integral. Before the first exit,
the conditional work bound applies; strict initial gaps exclude the hit.
Finite radius and conserved angular momentum also bound full velocity and
supply continuation. This closes the assumed annulus instead of assuming it
for the final result. The average-energy inequality alone still does not
control individual support; the characteristic barriers supply that step.

A floating search over trial annuli suggested a conditional time cap near
2.632, with B=.75 and several adequate inner radii. Retained A=.25 for a
clear core gap. The search uses floating optimization and is explicitly
not a proof input. Implemented a separate Arb calculation over complete
label cells and the full feasible Q interval. This proves the physical
source remains in .25<R<.75 at unchanged dv=.005,dj=.0005 through T=2.4
and T=2.6. No cold ordering, uniform reference-trajectory error or numerical
mass profile is used. The cold linear reference periods are enclosed in
[2.2409787,2.3801689]; the warm source is not asserted to be periodic.

At 1024 label/1024 norm cells, T=2.4 gives work upper .057553734243 and
outward margin .003078751787. At 4096/2048, T=2.6 gives .061204401041
and margin .0002851094737. The 8192/4096 refinement retains T=2.6 with
margin .0004359241111. The 128/128 calculation does not resolve T=2.4;
192-bit arithmetic preserves the main positive decision. T=2.7, B=.9,
and a doubled coherent kick are rejected by the stated sufficient criteria.
Failed cases do not export work certificates and do not imply escape.

The classical tracer calculation certifies 1248/2907 states at T=2.4
and 1241/2907 at T=2.6 inside radius .9. At the matched T=1, the new source
work .031780534937 improves the prior .052755401710, raising classical
membership from 1307 to 1342 with no lost certificate. At T=.25 the new
work bound is worse (.017973463880 versus .011570231466). Recorded this
adverse comparison rather than claiming uniform improvement.

Validation: 141 full-suite tests pass. An independent symbolic/high-precision
audit has 353711 checks, including 80-digit coefficient integrations,
cell challenges, a separate cubic-root maximization of the quartic current
bound and 59 flight integrals. Two whole-source JSONs and the T=2.6
classical classification CSV reproduce byte for byte. Four reordered
particle and two continuous affine-mass controls reach T=2.6; none of
the 1241 certified tracers crosses .9 (largest observed radius <.78251).
Fine affine outward work is .028001302 against the certified .061204402.
Source extrema remain representation-sensitive; these trajectories are
adverse checks, never proof inputs. Saved all raw data, failures and receipts.

Rechecked the bounded-data Lagrangian continuation/energy arguments in
Körner–Rein, keeping the fixed-field adaptation and singular-core separation
explicit. The diagram was rendered and visually inspected. Updated the
main report, Chinese review, opportunities, references and originality
assessment; earlier reports remain historical records with a forward link.

Decision: the restricted fixed-width full-reference-period target is met.
The active mathematical limitation is now accumulation of the gross-work
budget over several periods and robustness beyond the specified initial
family. More refinement of this same bound cannot reach T=4. Historical
originality, external mathematical review, a separately sourced solver and
the radVP published-case impact question remain open. No new external
message, issue, PR or submission was made. Verified work is to be committed
and pushed directly to the configured main branch under standing authorization.

Final packaging check: all 699 manifest entries match their SHA-256 hashes
and byte sizes; all 62 source/input/output receipt hashes match. Edited
report links resolve, the SVG parses, and the final figure was visually
checked. Git whitespace checks pass.

## 2026-11-14 — localized work and centered angular energy, physical T=4.2

Question: can the cumulative-work obstruction be reduced by recovering
information discarded by the T=2.6 global first-exit proof, without shrinking
the warm widths or assuming ordering, damping, or a computed density?

Exploration first retained a label-dependent upper barrier in the energy
coefficient and restricted each characteristic's work to radii above its
lower barrier. A mass-only tail bound suggested a floating horizon around
3.55. A quadratic-cost dual for the localized inverse fourth moment raised
the fixed proportional-band candidate to about 4.17. Adaptive floating bands
gave a T=4.2 candidate. Completing the angular square, instead of taking
the absolute angular linear term, recovered the initial zero-mean symmetry
without assuming radius/angular independence during evolution.

One preliminary branch was wrong: below a spatial cut, maximizing over the
angular shift by choosing its upper endpoint requires xmin>d(s). When
xmin<=d(s), that shortcut can underestimate the dual intercept. Corrected
the exploratory implementation and used the universal cut^-4 intercept
in the production proof from its first run. The superseded exploration log
is retained and labeled; its values are not proof inputs. The final fixed
32-band input is explicitly saved and checked independently of its search.

Derived the centered conserved-energy bound, the localized fourth-moment
dual, the clipped inverse-radius signed-current identity, an exact uniform
hinge average for the outward endpoint moment, and a centered inward
moment bound. Whole-label and whole-norm Arb checks close both boundaries
of every band, with radial folds permitted. No numerical trajectory enters
this proof. Source continuation and the stationary-core consistency use
the restricted arguments already stated in the preceding report.

Main result: unchanged dv=.005,dj=.0005 and kick=.015, T=4.2,
global support union .246<R<.767, inward margin .00757378457869,
outward margin .000678490323472. The 192-bit run preserves the decisions;
doubling the label and norm cells raises the margins to .00787528828770
and .00101134519672. The coarse 16-cells-per-band run fails. Both widths
increased by 4% still pass T=4.2 (outward margin .000373477289658).
The tested kick=.0155, T=4.5 and T=4.8 cases fail; this is not evidence of
physical escape. T=4.2 is 1.76–1.87 cold reference periods, not two complete
periods for the whole reference and not a warm-periodicity claim.

Ablation: global work .0821888932249 exceeds the weakest source outward
barrier .0619045052730 by .0202843879519. Global charging still fails for
these bands; localization is essential to the demonstrated closure. A
separate global centered-work estimate is exported for generic tracers,
without silently applying source-local work to arbitrary tracer paths.

The same 2907-state classical test certifies 1196 states through T=4.2.
1024 and 2048 radial cells give identical membership. At matched T=2.6,
the new global work .0535638505894 gives 1255 versus 1241 certificates,
retaining all old states. T=4.2 membership is a subset of the matched
T=2.6 membership. These counts are not physical mass or survival fractions.

Validation: all 152 tests pass. The independent audit passes 52,717 checks,
including 80-digit coefficients and initial barriers, exact piecewise-
quadratic optimization of the saved dual envelope in q^2, independent
clipped-moment integration, and direct quartic stationary-point challenges.
An initially over-tight floating quadrature tolerance emitted a warning
while its estimated error was below 4e-12 and the enclosure slack exceeded
1e-4. Rewrote the canceling branch algebraically, split at the spatial cut,
used a still much tighter-than-slack tolerance and made warnings fatal.
The final audit passes without warnings and requires slack >10 times the
independent quadrature error estimate. Main source JSON and tracer CSV
reproduce byte for byte. These are internal independent paths, not external
mathematical peer review or formal verification in a proof assistant.

Four adverse numerical runs complete T=4.2: particle and continuous affine
mass, each at 256/5/dt=.0005 and 512/7/dt=.00025. All 1196 certified tracers
stay below .9, with maxima below .762105. The fine particle and affine gross
outward work are .0412173396919 and .0412189477075. Energy drifts are
3.3063e-10 and 1.3074e-8. Affine sampled label-band margins remain above
.055726. Support extrema still depend on representation; these are not
validated continuum support measurements. An initial combined numerical
job exited 143 after the medium cases; its partial log is saved, and all
four cases were regenerated as separate completed jobs before aggregation.

Literature recheck: the 2025 Hadžić–Rein–Schrecker–Straub paper has different
linear equilibrium and angular-momentum assumptions; it cannot justify
assuming damping here. Rein's energy-Casimir abstract supplies established
context only. No novelty or external-review conclusion follows from this
limited check. Full derivation, inputs, failed cases, receipts, tests,
analysis and rendered scientific figure are saved; older reports are kept
as historical records with a forward link.

Decision: the old T=4 warm target is surpassed without narrowing the
initial data. The next important gap is temporal work cancellation or a
different long-time invariant. The current method still grows linearly in
time; two complete cold reference periods, broad-profile robustness,
external mathematical review and the radVP published-case impact study
remain open. No new external message, issue, PR or submission was made.
Verified work proceeds directly to main and the configured remote under
the user's standing authorization.

Final packaging: verified all 780 artifact hashes and byte sizes, all 99
receipt hashes, edited report links and SVG syntax. The scientific figure
was rendered and visually inspected. Git whitespace checks pass.

## Aggressive pivot: periodic source scattering — 2026-11-14

User steering: stop treating small horizon increments as the principal goal;
invest effort in uncertainty that can change the conclusion. Selected a
direct test of a potential long-time shortcut: permanent source confinement
and periodic cancellation at fixed radius might suffice for permanent tracer
confinement. This is distinct from assuming the specific warm waterbag escapes.

Initial searches reused the exact Kurth source's fixed energy, first at the
old R=.4 rising phase and then at minimum, maximum and both .4 crossings.
Several old-phase cases escaped after two encounters. Starting the source
at its minimum gives a clearer one-pass witness for r0=.6,v0=-.1,J=.1.
In every frozen source snapshot this same launch is permanently bound with
energy margin .2545895856. The evolving source adds .3252921877 in one
passage, leaving .0707026021 above the exterior saddle. Decision: build a
trajectory-independent proof, not a larger numerical fate grid.

Derived a regular source-phase quadrature, the unique inward first-contact
equation, the exact interior harmonic return map and an explicit
no-recapture speed condition. Arb verifies the singleton and the entire
box r0=[.599,.601],v0=[-.101,-.099],J=[.099,.101]. The box retains at least
.0337231 excess escape energy. Certificate arithmetic uses 128 and 192 bits,
which agree; the independent ODE controls use ordinary floating arithmetic.
An independent real interval quadrature agrees with the singleton analytic
quadrature; doubling the box quadrature to 8192 cells passes. A 16-cell box
and a five-times-wider unsplit box fail and remain marked failed. Failure
of those enclosures is not evidence of retained orbits.

Second hypothesis: perhaps the effect requires substantial source pulsation.
Derived a general small-amplitude proposition for M/R_*^3>4 alpha and
0<J<M R_*-alpha R_*^4. The critical orbit crosses the static core in a finite
time; its source-frequency phase span is less than pi/2. Consequently a
properly timed source expansion has strictly positive first-order work A.
Choosing initial energy B-epsilon A/2 gives escape for all sufficiently
small epsilon>0 while every frozen launch stays bound. No explicit epsilon
threshold is claimed. The coefficient for the selected equilibrium is
A=6.8745232155810666. Five decreasing amplitudes and their reversed phases
approach +A and -A respectively. Reversed-phase cooling on the first pass
is not reported as permanent retention. The proof uses finite-window
continuous dependence, not an assumed generic damping or a chaos theorem.

Independent checks: radial DOP853, tighter DOP853, implicit Radau and
Cartesian force integration match the rigorous crossing; 27 box samples
escape and three frozen controls remain inside the static saddle. Direct
55-digit integration of the interior work gives the independently checked
energy gain. A separate time integral verifies the first-order coefficient.
All 222 audit checks pass, including input/output hashes. All 159 tests pass.
The scientific figure was rendered and visually inspected.

Failures preserved: an un-factored parameter-box expression lost cancellation
at the initial radius; it was replaced by an exact factored energy-difference
identity. One initial test demanded an edge kinetic-energy margin >1,
although its actual value is about .81931. Corrected the asserted lower
threshold to .8, retained the failed log and reran the complete suite; the
certificate and mathematical claim did not change.

Literature check found direct earlier accounts of energy gain from a
re-expanding gravitational core (Joyce–Marcos–Sylos Labini) and established
particle-wave/core-halo mechanisms (Levin et al.). Their abstracts and
metadata were checked; no quantitative result was imported. The Kurth
source is explicitly prior art. Decision: reject a new-physical-mechanism
claim. The report is a concrete counterexample and analytical/validated
scattering result whose historical priority remains unverified.

The useful follow-up is a phase-dependent map with controlled finite-amplitude
error and persistence under a nonhomologous source perturbation or tracer
backreaction. Original warm source confinement still stops at T=4.2. No
email, public issue, external submission or claim about the radVP paper's
conclusions was added. Code, proof, failures, outputs, references and receipts
are retained for direct main commit and push under standing authorization.

Packaging check: all 813 then-existing artifact hashes and sizes matched;
the packaging receipt is added afterward. Of 415 historical/current receipt
hashes compared to current files, 414 match. The one exception is the
preserved warm_volterra first-run runner hash, before its already documented
output-ownership fix; that study's current receipt matches and its validation
notes document identical scientific outputs after rerun. No file from that
study was modified here. The three main new proof outputs regenerate byte
for byte. New report links, SVG syntax and Git whitespace checks pass.


## 2026-11-17 — A population-level conjecture, executed prediction, and data plan

User asked for strong hypotheses, validation/experiment plans, or use of
existing data. Chose a quantitative extension of the periodic-source
counterexample rather than another selected escaping trajectory. Derived
a uniform-phase first-pass map Delta E=epsilon A cos(phi)+o(epsilon), using
the earlier independently checked A=6.8745232155810666 without fitting.
For delta=q A epsilon the phase fraction tends to acos(q)/pi. For a fixed
incoming density h(delta) proportional to delta^beta, the first-pass
fraction scales as epsilon^(beta+1), with an explicit cosine-moment
coefficient. The incoming launch measure is explicitly distinguished from
a galaxy's phase-space distribution or a mass-loss rate.

Executed five amplitudes and 128 phases on exactly one periodic source
orbit per amplitude, not different energies per phase. Seven near-boundary
scaled deficits and the remainder of a fixed [0,.2] deficit interval are
sampled, with extra threshold/phase root solves. A total of 10,674 numerical
passages and 24 tighter/implicit/Cartesian controls were saved. The q=.5
fractions converge from .3266422982 to .3329264629 toward 1/3. The final
halving exponents for beta=0,1,2 are .9973670,1.9951744,2.9930339 versus
predictions 1,2,3. The full-phase mean first-pass work at q=.5 is negative
in these finite cases but its first-order coefficient tends to zero.
Neither the finite cooling sign nor eventual retention of the other
particles is claimed as a theorem.

An unsplit integrator showed maximum energy/work discrepancies of about
1.76e-6. Interrupted it after two amplitude summaries; retained code and
log snapshots. Splitting at the inward/outward source surface events
resolves the force-derivative kink. Restarted the full experiment; maximum
energy/work discrepancy is 1.815e-11 and independent tracer-method gain
disagreement is 1.197e-11. Independent 55-digit turning-point quadrature
verifies all five source periods to 4.74e-14. All 10,825 audit assertions
and the full 164-test suite pass. Most audit assertions check saved
individual passages; this is not 10,825 independent experiments. The new
phase/population map has no interval certificate or explicit finite-
amplitude remainder, though its restricted asymptotic argument is given.

Literature/data feasibility: checked Meiss 2015 transport-review metadata
and abstract, rechecked Joyce et al.'s established re-expanding-core
mechanism, and read IllustrisTNG public high-cadence subbox/particle/centre
documentation. Checked the Gaia DR3 hypervelocity analysis abstract.
No external particle data or observations were downloaded/analyzed.
The report specifies a TNG-style force-history/frozen-replay experiment,
unit/frame/barrier-gauge checks and held-out prediction requirements.
Present stellar states alone do not identify a unique past potential
history; a phase shuffle tests conditional correlation, not disappearance
of all marginal escape.

Decision: prioritize a smooth self-consistent source with velocity spread
and nonzero incoming mass. Control source perturbation eta, amplitude
epsilon and incoming mass mu separately; do not silently exchange limits
or impose an unaffected periodic source once backreaction is included.
Finite-margin perturbation persistence alone follows from continuous
dependence and would not be a major discovery. The difficult target is a
controlled population law across physically broader source families.
Historical novelty and external mathematical review remain unresolved.
Original warm-source guarantee remains T=4.2. No outreach/submission.

Final packaging: PNG visually inspected; SVG parses, new local report links
resolve, and Git whitespace checks pass. Code, interrupted-run record,
outputs, figure and report are included in the updated artifact manifest.

The first staged whitespace check exposed Matplotlib SVG path-line trailing
spaces (untracked files were absent from the earlier unstaged check).
Normalized the SVG and its generator, then repeated the staged check.
This packaging correction does not change scientific data or figure geometry.

## 2026-11-19 — Inverting first-pass escape counts and losing relative phase

Asked whether aggregated first-pass outcomes can recover an interior potential
oscillation. With a known spherical background and one weak periodic component,
uniform launch phases give the magnitude of a weighted radial Abel integral.
Its signed data determine the profile. Constructed two distinct smooth
prescribed profiles with identical magnitude for every penetrating angular
momentum. The construction uses flat zeros in the signed response. Real
analytic responses agree up to a global sign when their exact magnitudes agree.

The local finite-amplitude solver passed only binary-outcome count brackets
to the inverse. With 32 bins and 512 clock phases the positive test profile
was recovered to 2.00% relative error, versus 1.87% with exact amplitudes.
For the ambiguous pair a separate solver found 37/96 escapes on an inner
orbit and 31/96 on an outer orbit for each profile. Synchronizing the clock
gave identical inner outcomes and opposite outer outcomes. Direct mechanical
energy checked the work-based classifications. The independent off-grid
absolute-amplitude discrepancy fell from 0.00143 to 0.000151 under refinement.

The follow-up is to test phase discrimination on modes supported by an
evolving collisionless distribution. These are synthetic potential and tracer
experiments, with no observational fit or claim of priority. Derivation,
prior work and reproduction instructions are in
[the inverse note](first_pass/escape_inverse.md). The repository regression
suite reported 118 passed and 34 skipped in this environment.

## 2026-11-19 — Self-gravity realizes and then separates two escape-count responses

Derived the initial radial velocity required to realize each smooth inverse
profile in a uniform circular-orbit sphere. Evolving the ordered shells under
their own mass gives the same common frequency at linear order. A small
density gradient spreads the frequencies. Integrating the predicted shell
contributions over an unperturbed transit yields an explicit time-dependent
response, with a relative phase shift of order gradient times elapsed time.

Two nonlinear source preparations reproduced the uniform count ambiguity in
eight sampled angular-momentum groups. In the 5% central-density enhancement,
the focal depth gave 35/96 for both early and 18/96 versus 39/96 later.
After this exploratory comparison we recorded a prospective 2.5% forecast.
Independent time integration reproduced all 48 integer counts, including
20/96 versus 38/96 at window 24. A second prospective 5% test selected two
windows from the linear curve. At the same depth the first preparation went
from 0/384 to 101/384 while the second gave 159/384 and 164/384.

The work integral and mechanical surface energy agree in every production
classification. A first attempt stepping directly across the force-derivative
kink gave spurious disagreements. Smoothly continuing the static interior
energy to the end of the first exiting substep resolved them. A continuous
outer-slope correction was used in the final initial velocity field.
All sources here are cold, spherical and deliberately prepared. The next
physical uncertainty is persistence with finite velocity dispersion.
[Derivation, related work and reproduction](first_pass/live_escape_modes.md)

## 2026-11-19 — Velocity dispersion and the fixed escape windows

Committed the protocol before the warm runs (d48ab65). Preserved the 5%
density gradient, the original coherent impulse, reference pericentre, fixed
deficit, windows 17 and 25, and 384 launch clocks. Added a uniform radial
velocity distribution to the gravitating source and recomputed enclosed
mass over intersecting velocity streams at every source step.

For preparation A with unchanged angular momentum the fine results at 0,
0.03%, 0.10%, 0.30% and 1.00% local radial dispersion were respectively
0/101, 0/101, 0/102, 65/106 and 179/179 (two counts out of 384).
Extra widths gave 0/100 at 0.22% and 7/91 at 0.24%. The unforced 0.30%
source alone gave 145/79. The primary window change is sensitive to the
collective adjustment caused by adding the spread. Fourfold coherent
amplitude with twice the widths transferred the closure distinction but
missed individual template counts by up to 16.

A Jeans mean adjustment alone did not suppress the transient. A subsequent
forecast balancing the mixed velocity/angular-momentum moment restored the
0.30% window in direct-force integrations (0/105). The balanced 1% source
gave 0/122 while its unforced control gave 0/0. These are specially prepared
sources with the same radial marginal, not stationary stellar distributions.
Initial interpolation failed a cold control; a corrected method recovered
the archived counts. Some supplementary force-mesh runs compressed a sheet
or folded, so the balanced and stronger-impulse claims use direct inter-stream
forces, with resolution checks and threshold margins. The repository test
suite reported 118 passed and 34 skipped. The [research note](first_pass/warm_escape_windows.md)
contains the definitions, primary protocol, forecasts, run data and reproduction.

## 2026-11-19 — Equilibrium with radial dispersion before the impulse

Registered fixed epochs, initial velocity widths, unforced tolerances and
refinement criteria in 696baaf. Constructed a stationary collisionless orbit
superposition with the original density, tide and exterior barrier. Seventy
percent of the mass occupies time-mixed eccentric orbits; the remaining
positive density occupies circular orbits. Independent anomaly quadrature
checks the target density and true local velocity dispersion. The radial
motion formula also agrees with direct single-orbit integrations.

Unforced fine controls at 0.3%, 1% and 3% radial dispersion produced no
escapes in windows 17 and 25. With the original A impulse they gave 0/105,
0/122 and 144/160 respectively (two counts out of 384). At 3% count
ranges across resolutions were 144–148 and 159–162. A supplementary
1–28 scan found zero-count windows 11–20 at 1% and 6–13 at 3%. At 2%,
the prospective variance interpolation in bbf3c67 correctly predicted the
start at window 9, missed the reopening by one window, and underestimated
the two reference counts by 20 and 22. Actual quiet windows were 9–16.
Waiting 5.375 reference periods in the live, unforced source before adding
the kick preserved the binary outcomes at 1% and 3%.

Two monotone-source calculations at 3% stopped when a phase sheet folded.
Implemented signed inverse-branch accumulation for every mass cell and
verified it against a positive integral in a 42-folded-cell test. Reported
post-fold results use that route, with radial, temporal, phase and combined
refinements. This demonstrates the timing effect in a tangentially supported
equilibrium family; the high-dispersion count is resolution dependent.
[Derivation, numerical evidence, forecasts and reproduction](first_pass/equilibrium_escape_windows.md).

## 2026-11-19 — A dynamics-based forecast of the warm escape clock

Registered the new 2.5% equilibrium in `3e93b95`. Differentiated the spherical
mass and orbit equations about the stationary distribution and integrated the
resulting time-dependent force on the unperturbed tracer transit. Froze the
10,752 signed predictions, threshold, resolution sweep and a separate variance
interpolation in `d6524b3` before running the finite-impulse source.

Forecast quiet 7–14, reopening at 15, and counts 102/157 at windows 17/25.
Four nonlinear grids all closed at 7. The two jointly refined grids reopened
at 15; the lower two reopened at 16. Finest counts were 106/161. Window 15
has predicted peak 0.376756 against threshold 0.375; the nonlinear range was
0.369874–0.380886. Across 28 windows the dynamics model had mean absolute
count error 2.71 on the finest grid versus 4.93 for variance interpolation.
Two matched unforced controls had no escapes.

Locking each orbit's deposition and sampling of perturbed gravity to its
initial radius nearly erased the shift between 1% and 3%. In the full
nonlinear 2.5% model the net first harmonic retained 17.8%, 0.92% and 37.9%
of the summed local amplitudes at windows 1, 11 and 25. Passive binning
recovered each tracer's work to 7e-15. The micro-orbit frequency change at
fixed guiding radius stayed below 7.25 ppm. The mechanism is established
for this impulse and stationary family; the direction for other distribution
functions or kicks remains open. Full regression suite: 118 passed, 34 skipped.
[Derivation, held-out result, competing explanations and reproducibility](first_pass/escape_response_dynamics.md).

## 2026-11-20 — Reversing both escape-window edges with an equal-energy kick

Registered the endpoint criterion in `0f3480c`. A coarse tangent candidate
predicted a long gap at 3%, but two finer tangent grids predicted no gap.
Retained it in `a7a3ed3`. Its nonlinear control later kept all 28 windows open.

With the cluster density and tracer clocks fixed, used signed tangent work
columns on two finer grids to choose an equal-energy five-ring radial impulse
using only 1% and 3% equilibria. Committed the coefficients in `d75ba79` and
pushed all five phase-resolved forecasts in `7b49d5c` before the first live
run of either new kick. The endpoint forecast was closure/reopening 6/19
at 1%, and 18/27 at 3%. Live integrations on the combined and finest grids
gave 6/19 and 18/26. The fine grid gave 6/19 and 18/27. At 1.5%, 2% and
2.5% both edges moved successively later. Across all five widths the trend
was nonmonotonic. The finest endpoint counts were 0 versus 125 at clock 12,
then 123 versus 0 at clock 23. The common linear first-harmonic minimum
in the fixed-deposition intervention was clock 14 at both endpoints.

A 40-window forecast for the two intermediate cases near the scanning limit
was recorded in `cc6e865` before the extended live runs. The fine 2.5% run
reopened at 29. Four completed force histories from an interrupted batch were
checked by size, hashed and replayed through the tracer solver. Incomplete
force tables were excluded. Raw signed data, independent surface-energy
checks, competing resolutions and all deviations are retained. Regression
suite reported 118 passing and 34 skipped tests.
[Derivation, timing comparisons and reproduction](first_pass/escape_reversal.md).

## 2026-11-20 — Comparing the frozen escape histories with Palomar 5

Recorded the observational protocol in `c544f90` before measuring the CFHT
profile. Retrieved three original CDS tables and their metadata, verified all
six hashes and recovered the 27 published RR Lyrae candidates. Used 53
velocity-selected giant candidates to locate the stream and 638,649 CFHT
catalog rows to measure the trailing-arm excess with adjacent field controls.

At the fixed model dispersion of 2.5%, the early and late windows fit the
seven primary sky bins with χ² 1.10 and 2.69. Conditional on smooth release,
140 of 1,200 counting simulations matched or exceeded the observed gain over
smooth. Moving the background strips closer admitted seventeen bins and
increased the in-sample difference to 16.98 in favor of the early template.
On those bins, three contiguous held-out predictions favored a simple spatial
overdensity over either escape history. Circular-orbit epicyclic mappings
also favored the early template in sample. A single present-day density
profile does not establish the sign of the change with dispersion. Kinematic
calibration of the transport and independent sky predictions are the next test.
[Observation, sources, figure and reproduction](first_pass/pal5_observations.md).

## 2026-11-20 — Transferring the Pal 5 predictions and testing Gaia escape times

Pushed the independent DECaLS and Pleiades tests in `5bf0c8a` before scoring
the catalogs. The unchanged CFHT late template had 37.79% fractional RMS
on the sixteen external longitudes reserved for prediction, against 41.07%
for early, 40.71% for smooth and 28.46% for a single angular overdensity.
The late template led early in only five individual bins and lost on mean
absolute error. Its squared-error lead came from the inner stream. These
data support that specific transfer score and leave the escape mechanism open.

For 276 Pleiades candidates the strongest interior trough had counts 24/16/23
and calibrated scan p = 0.695. Thirteen candidates also passed the DR3
radial-velocity traceback selection. After locating four further cluster files,
registered the common 40-Myr test in `809eec4`. Three provided 839 usable
candidate times. All three primary scan p-values were at least 0.30. The
released IC 2391 file contained 310 current members and zero usable times.
Re-downloaded all thirteen pinned files to an empty directory and verified
the hashes. [Scores, limitations and reproduction](first_pass/escape_observational_followup.md).

## 2026-11-20 — Matched cosmic expansion histories

Pushed the seven-background protocol in `6e8f266` before running the trajectories.
Preserved the old phase pair and made each expansion history coincide with the
reference before launch and after 17.53 Gyr. Six of seven histories left the
weak-field outward case bound. With a temporary −0.300% scale-factor excursion,
the same tracer escaped. On rejoining the standard background it already had a
0.151 km/s outward speed advantage at the trillion-solar-mass scale. Two
McVittie geodesic formulations tracked the reference and modified orbits;
the modified low-mass orbit crossed 2R at τ=10.555 and the high-mass one
crossed at 12.024 in a supplementary extension. The simulations use chosen
future expansion histories and do not measure the background in a real system.
[Controls, figure, prior art and reproducibility](matched_cosmological_histories.md).

## 2026-11-20 — Past expansion and the observed local galaxy flow

Registered the Local Group sky selection, matched past histories, nuisance fits
and validation criteria in `5b56302` before fitting the measured velocities.
Recovered all 33 published field entries (32 sightlines) and the 14-group
environment from primary catalogs. At a peak scale-factor offset of 0.3%,
full three-dimensional orbit shooting with three external masses yields a
0.033–0.035 km/s RMS difference at the observed positions. Holding the history
fixed and adding those masses yields 23.5–24.7 km/s. The fitted residual
scatter is 32.4 km/s. A freely fitted catalog multiplier gives no improvement
in sky holdout prediction. An additional radial response-kernel calculation
bounds the linear RMS response to any matched shape in the same window by
0.027 km/s at the fitted mass. In the disjoint Centaurus A/M83 group sample
the published radial projections differ by 15.5 km/s in median absolute value,
compared with a nominal modeled radial response of 0.016 km/s. The 2026 TRGB
catalog gives 50 unique flow tracers in the same group after resolving a
repeated measurement. Twelve match the 2018 sample and seven match Local Group
sightlines within two arcminutes. Its RMS response is 0.0074–0.0113 km/s. The data
support no attribution of orbital memory to this particular transient. The
general weak sensitivity to cosmology and evidence for environmental structure
have precedents. Verified the two catalog extractions and the newer TRGB
calculation against archived inputs. All 174 tests passed with the optional
Arb dependency enabled. [Data, model comparisons, scope and reproduction](observed_group_flow.md).

## 2026-11-20 — Observed galaxies near the future escape boundary

Registered the catalog search, common-state control, unresolved outcome and
90%/90% criterion in `b6a64de` before ranking. Searched all 32 Local Group
field directions (nine with systemic proper motions) and the overlapping
50-object Cen A/M83 catalog. Retrieved revised spectroscopy and multiple
distance determinations for the two leading Local Group targets. At the same
present state all futures agree. Aquarius admits two observationally allowed
inferred states only 0.05018 km/s apart with opposite fates. A 10% shift in
the assumed future group mass removes that contrast.

A stronger Andromeda XVIII experiment reuses precisely the same past position
and velocity. A first pair missed the observed sky by 20 arcmin, despite
fitting distance and spectroscopy. Imposing the measured sky direction in
both histories and varying the unconstrained transverse velocity and common
past/future mass produced a negative-history retention and positive-history
escape at 1.3644 trillion solar masses. Both present distances are within
0.18 sigma of the short INT measurement and both velocities within 0.51 sigma
of the Keck measurement. The tuned family spans roughly 0.37% in mass.
Continuing the same model back to a=0.1 requires 557 km/s of peculiar speed.
The data allow a conditional witness, with no evidence for such an early
velocity or for the physical attribution. Independently reconstructed the
branches in physical coordinates. A second common-past witness with separate
MW and M31 plus three external groups survives at 1.45 trillion solar masses.
With initially cold velocities, all 64 sampled orbit pairs agree in fate.
The baseline Local Group bound on
any one object's fate-probability change is below 0.12 percentage points;
the maximum across the five Cen A models is 2.78 points. Retain this as
a falsifiable sensitivity example, alongside the negative population result.
Independent physical-coordinate integration verified the single and split
host examples. Astrometry source regeneration and all 179 tests passed.
[Measurements, model choices, controls and reproduction](observed_escape_edge.md).

## 2026-11-28 — Reassessing the Andromeda XVIII escape interpretation

Registered the decision rules in 3ed8e22 before the new fits. The original
±0.003 pulses need a negative dark enthalpy for part of their history at the
assumed 30% dust abundance. The two saved orbits cannot satisfy regular early
momentum under the archived softened forces. The upper bound on all earlier
impulse already excludes this at a=0.02. A positive-kinetic-energy matched
control loses the original flip in both geometries without refitting. A
separate 600-point regular-branch scan missed the two observed centroids
even when the mean endpoint was fitted. The early radial-bracket initialization
replaced a failed direct shooting attempt, and the split-host grid was refined
until an independent adaptive integration satisfied the accuracy test.

The joint DESI DR2 BAO and Pantheon+ fit gives a one-parameter 95% profile
interval of [−0.00579, +0.00090] for the original signed pulse. The negative
branch and zero lie inside. The positive branch is outside. Both public
input revisions and the four SHA-256 hashes are saved.

In 2ca1788 we registered a new check with transverse velocities before
calculating them. At fixed observed positions the maximum history-dependent
motion on the admitted regular grid is 0.00413 µas/yr. Against nine published
proper motions the gravitational model improves the individual score in only
two cases and does not improve the aggregate. The largest standardized miss
is Tucana, about 219 to 227 km/s. A free observer correction estimated from the
other eight systems does not resolve it. Retire the claim of astrophysical
support for the fate switch. Keep the sensitivity limit and actual velocity
residuals as tests for future mass assembly models.
[Derivation, data, numerical results and reproduction](physical_history_audit.md).

## 2026-11-28 — A direct orbital test for Tucana

Public main recorded the projection, error treatment and primary passage test in
10dcdae before calculating them. The 72 moving-host configurations and paired
expansion-history tests were specified in 27bbd46 before the integrations.
The HST measurement and the 2023 forecast were already known.

The present Tucana–M31 relative velocity projects to 181.65 km/s along the
M31 sightline. The projection removes both the solar velocity and M31's
transverse velocity. At the central observables a spherical flight emerging
from 300 kpc needs an enclosed-mass ceiling of at least 18.7 trillion solar
masses over 13.8 Gyr. A finite-time returning-orbit bound and independent
integrations of its limiting trajectories strengthened the registered
radial-time comparison. The two untruncated NFW profiles of the historical
forecast also fail for an 11 Gyr passage in each registered measurement box.
Using an older, higher spectroscopic speed and a long distance breaks the
energy-only error-box exclusion. Bounding the outgoing travel time directly
recovers the 11 Gyr conclusion. Parts of the extended-halo 13.8 Gyr
measurement boxes remain unresolved.

Across 72 moving-host settings no sampled orbit entered 300 kpc of M31 in
6 Gyr. Some high-MW-mass four-host realizations did enter the same aperture
around the Milky Way. The earlier two physical expansion histories moved the
predicted M31 separation 6 Gyr ago by about 1 kpc with unchanged encounter
classification. The 2025 HST study already found no recent M31 passage.
Our direct observation test, mass and timing dependence and source-table
checks quantify what can be concluded across these additional model choices.
[Measurements, proofs, limitations and reproduction](tucana_passage.md).

## 2026-11-28 — A force bound, two constructive costs and two failed forecasts

The existing near-rest and spherical-passage constraints motivated an inverse question. Given Tucana's measured motion, how much differential acceleration would any passage require? The protocol at `96f36f4` preceded the computation. We bounded the signed chronological contribution for arbitrary directions, radial phases and times, and constructed smooth 3D orbits. The free-host 11 Gyr bracket is 127.8–158.1 km/s. The quiet last 4 Gyr raises the lower bound to 260.8 km/s. The delayed projected transition at `e2b7f9b` preceded separate Cartesian shooting. Fixing the complete 2025 M31 velocity gives an 11 Gyr bracket of 140.3–194.7 km/s. Direct source forces and a position-only reconstruction agree in six moving-host settings. Two conventional flat matter–Λ controls independently yield brackets of 127.60–157.91 and 128.35–158.62 km/s.

We registered FIRE cuts at `9ae8c79` before opening halo values and traced the Romeo–Juliet sample. We then froze two forecasts at `3c979f1` before opening Thelma–Louise and Romulus–Remus. Both failed. The registered endpoint deficit occurred zero times across 23 held-out encounters. Three fast objects exceeded the predicted maximum count of one among 62 geometry matches. The 213 km/s example remained at least 674 kpc from its primary. A post-hoc observer-distance cut removes all three fast examples. This merits a prospectively fully distance-matched luminous-halo test on independently generated volumes. Our usable result is an orbit-level conditional bound. The current samples do not identify a cosmological deviation or the origin of Tucana. [Proof, numerical tests and public acquisition trail](tucana_forcing.md)

The intermediate-plane argument localizes the required impulse outside any separation below the observed sightline distance. At `32e533d` we predicted an exterior requirement above 50 km/s at 1 Mpc in both standard expanding backgrounds before evaluating it. The outcomes were 92.71 and 93.29 km/s. Independent physical-coordinate shooting agreed. The independent-measurement 5th percentiles are 31.29 and 31.87 km/s. This rules out an arbitrary change confined to the inner interaction region under the stated data and exterior halo assumptions. [Evolving threshold with distance](tucana_forcing.md#where-the-extra-acceleration-must-act)

The full public-checkout test suite passed all 209 tests. The final release includes the per-orbit extracts, both unsuccessful held-out scores, hashes, and a reproducible 1 Mpc mass-sensitivity check.

### 2026-11-28 — Feasibility of assigning Tucana's forcing to visible groups

The 14-group and 16-group point-mass assignments both give an adverse present-day differential acceleration along the measured host direction. Removing Centaurus A nearly cancels the updated result. This is an exploratory sign check. We retained unequal accelerations on the dwarf and M31, verified the result by a potential derivative, and kept the present units of acceleration separate from the integrated orbit requirement. The open test is to recover the contribution of the named galaxies and diffuse mass through time in an independent realization. [Calculation, sources and alternative research questions](opportunities.md#which-matter-could-supply-the-exterior-impulse)

### 2026-11-29 — Three tests of ancient dwarf encounters

Registered all three questions at `0b1fe04` and the independent FIREbox halo selection at `7afaf9e` before calculating outcomes. The new full-vector interval excludes a total impulse at or below 144 km/s for every nominal admissible orbit and contains a smooth 157.31-km/s witness. A broad Gaussian measurement enclosure retains a 60-km/s floor. Searching one, two, four and eight impulses failed to save the predicted 2 km/s. The bounded numerical result uses unbounded transverse velocities, a fixed reference halo and a finite time horizon. [Proof and numerical scope](tucana_vector_bound.md)

Combined published stellar-age endpoints and HST astrometry with 24 four-body-plus-tracer scenarios. New Tucana tail draws generated a directional hypothesis. Frozen at `fa5537b`, it passed in 49 of 49 eligible fresh draws. Cetus remains much more compatible with an older encounter in the same nominal-mass grid. The simulations do not date the last star or establish a gas-loss cause. [Clocks and proper-motion test](tucana_quenching_clocks.md)

In a separate hydrodynamical volume, the sole nominal-speed FIREbox match with the heavier primary is catalogued as a satellite of a third, more massive halo. Its present velocity can be decomposed directly. The fast match disappears when the stellar resolution floor is raised. The closest of the sixteen catalogued external groups to real Tucana is 3.14 Mpc away. [Object ID, resolution controls and observed catalogue](tucana_analogues.md)

The first three-volume particle pass independently reconstructed five populated species at 36 snapshots and 5,401,293 sampled rows. The prospective force-source ranking at `f7ef824` failed, passing two of four eligible held-out orbits. The original score and input hashes were published at `2bc720a`. The supplemental protocol at `92fb0d3` preserved that score and registered eleven intermediate particle epochs in each held-out volume to check temporal sampling. [Matter masks, full-velocity diagnostics and independent source test](tucana_particle_sources.md)

The interleaved follow-up sampled another 3,233,309 rows and retained all original measurements. The dense-grid ranking was three of four. The Thelma–Louise track's outside-halo excess over the companion was +236 ± 46 km/s at baseline and exceeded two sampling standard errors at all four spatial settings. A species-level replay places +278 ± 39 km/s of its +321 km/s outside-mask signal in high-resolution dark matter. The reconstructed total nevertheless exceeds the catalogue velocity change by 149 km/s. We therefore retain a measured force-mask contrast and withhold full historical attribution. The public release includes the failed forecast, exact sampling and catalogue hashes, a full test suite, and the range of model-dependent results. [Supplemental score](../results/tucana_followup/cadence_score.json) · [Resolution check](../results/tucana_followup/thelma_resolution.json) · [Chinese overview and figure](tucana_followup.md)

### 2026-11-29 — Historical force timing, M33 astrometry and tracked FIRE stars

The public hypotheses at `9881e32` and `2a57ee7` specify the mass ceilings, observed input coverage, time bins, independent stellar host reference and local potential measurements. The previous 144-km/s floor survives an envelope that contains both the earlier extended NFW force and a four-trillion-solar-mass spherical family at every radius. A fixed recent quiet interval yields a much larger requirement. For the four-trillion family the nominal 8-Gyr-delay floor is 760 km/s at an 11-Gyr deadline, with a verified 807.26-km/s upper example. The simultaneous measurement region still excludes 403 km/s. Extending the deadline to 13 Gyr lowers those floors to 459 and 203 km/s. A static-background control also exhibits the delay penalty. These controls separate travel-time leverage from a claim about detecting past expansion. [Derivation, counterexamples and controls](tucana_force_timing.md)

Bounding a single perturber's differential acceleration throughout the trajectory gives a necessary approach distance. An old perturber capped at 300 billion solar masses must approach either object within 63 kpc under nominal inputs if the recent impulse is at most 50 km/s. The astrometric screen at `80ba74f` evaluated paired M31/M33 Gaia supergiant measurements, the HST M33 Cepheid distance, and an older proper-motion alternative. The growing-halo cross-check identified a missing mass factor in the first version of the force evaluator. After correction the 24 independent DOP853 checks agree within 0.066 kpc. A second prediction at `256b777` tested the two surviving heavy-static legacy paths. Both lost their passage when the Milky Way was removed. The prediction that direct removal of M33 would preserve at least one failed on the fixed massive-galaxy paths. Removing M33 from all the coupled equations preserved both passages. [Observation-anchored counts and force interventions](tucana_m33_proximity.md)

The 149-km/s FIRE force discrepancy survives changing the primary kinematic reference to the independent stellar centre. The oldest band contributed half of the discrepancy in the point estimate, with a margin of only 0.15 ± 22.62 km/s. The stored GIZMO potentials added a genuinely independent field, but none of the 23 snapshots had angular support at both centres. Scanning 32.73 million particles in the selected dark-matter blocks did not remedy their angular gaps. A separate matched-star forecast at `cb7f0f6` passed on all 22 intervals. The 542 distinct stars gave 275.63 km/s versus 265.50 from halo velocities and 414.37 from the mass sum. This validates the approximate motion over this simulated history and leaves 138.74 km/s to explain against the stellar reference. [Independent checks and downloadable star extract](thelma_force_balance.md)

A separate registration at `a056a4e` fixed thresholds for direct and re-integrated source-removal effects in 8,192 new heavy-static error draws for each astrometric calibration. In the legacy set, 18 new qualifying passages all required the Milky Way under both interventions. None survived with M33 as the sole external force on the given massive-galaxy paths. Eleven of the 18 changed from loss of the passage on direct-only M33 removal to retention on full re-integration, with one switching the other way. Both prospective checks met their thresholds. The finite draw counts refer to the declared conditional model. [Registered predictions](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/a056a4e) · [Replicated source interventions](tucana_m33_proximity.md)


The expanded Gaia sample supplied one ancient M31 proximity in 8,192 draws. Its input north motion was 4.34 quoted HST errors south of the central value. The expanded legacy set supplied one simultaneous compact configuration absent from its initial screen. M33 approached M31 to 40 kpc while its closest distance to Tucana over that interval was 200 kpc. None of the 19 independently selected M31 passages across the two motion sets brought M33 within 63 kpc of the dwarf. [Source-resolved reconstructions and numerical checks](../results/tucana_followup/m33_replication.json)

## 2026-11-29 — Closed the Tucana attribution and solved a tidal escape problem

Present measurements cannot establish a real past Tucana–Andromeda encounter. Stopped reconstructing alternative histories from that sample. For a separate question, derived the infimum of the integrated absolute radial tidal gradient for escape from a fixed spherical potential. The mass exterior to the launch orbit gives an exact increase over the point-mass limit. A prescribed tide equal to half the local squared epicyclic frequency along the outward reference trajectory reaches the bound in the limit. [Theorem, proof and physical application](tidal_escape_threshold.md)

Published predictions at `3ab7182` and `9e74315` before running the integrations. The same 0.80 history gave energies +0.019850 in the point mass and −1.382890 in a cored isochrone. The eccentric holdout changed sign between 0.22 and 0.23. At a budget of 0.786716, both the 64-pulse compressive and zero-signed-gradient histories escaped in the finite-width Cartesian replays. All 14 registered numerical checks passed. The single-pulse control at 0.80 stayed bound. Independent energy maximization, enclosed-mass quadrature, analytic special cases and directed interval bounds cross-check the thresholds. The subsequent Planck application gives a 0.019221 all-time eccentricity ceiling during the interval from redshift one for a circular 10-Gyr point-mass orbit. [Pulse histories and outcome checks](../results/kepler_tidal_escape/verification.json) · [Strict numerical enclosures](../results/kepler_tidal_escape/enclosures.json)

## 2026-11-29 — A documented ejection tested against later telescope positions

Switched to C/2024 L5 because direct measurements could adjudicate a historical forecast. Registered the later-position test at `f318038` and committed its scores before fitting the complete 1,302-position arc at `a6bf043`. The early 82-day refit missed the 2026 data by 1.04 arcsec, the through-2025 refit by 0.77. The predicted factor of two failed. The September 2024 circular missed the same 70 observatory-nights by 63.21 arcsec. Its 5-arcsec-radius search recovered zero of 219 individual 2026 positions. The early refit recovered all 219. [Original and refit forecasts](../results/atlas_l5/pointing.json)

The controlled weighting test at `f1afc3f` passed at three of four arc lengths. At the fourth, the robust method worsened the later forecast. An influence test registered at `654f480` identified five observations on two early station-nights. Removing those from ordinary least squares reduced the 2026 error from 63.26 to 13.35 arcsec. It beat all 99 random deletions of five. The data establish an influence on the fit and leave the instrumental origin of individual residuals undetermined. [All refits and deletion controls](../results/atlas_l5/influence.json)

The all-data gravity orbit reproduces the previously published Saturn ejection and independent JPL close approach. A radial photocentre term shifts the reconstructed planet-centre distance from 412,101 to 371,710 km. A registered pixel test at `9a1d2d5` could not be scored on ZTF because the archive returned database errors. A separate public LCO frame gives a control-corrected 0.628-arcsec outward aperture shift on one night. The COBS forecast at `87dd676` passed on 13/16 nights. The negative-velocity direction describes the outer tail better overall. The follow-up at `a6edd90` predicted that this geometry would also improve the inferred astrometric photocentre. It failed on the 2026 positions. JPL reproduces both sky directions to within 0.001 degree. The registered thresholds, including misses, and the raw images or access links are in the [Chinese report and reproduction record](atlas_l5_observed_escape.md).

The April 8 COBS measurement was closest to the 90-degree boundary. Before opening the British Astronomical Association photographs we registered a check at `4834fcd`. The direction of excess light on the April 8 image depended on radius. Two Gaia star-mask widths gave 104–111 degrees in the 10–20 arcsec inner region. The outer annuli disagreed even after registration on seven Gaia stars with 0.32 pixel RMS residual. The independent image cannot certify the outer-tail direction. On March 23 an initial image-only mask returned an angle toward a saturated neighbour. A wider Gaia-based mask removed the apparent detection. We rejected the blended March 27 frame as well. [Attribution, hashes, cuts and separate annular measurements](../results/atlas_l5/baa_tail_test.json)

A fresh fit from the printed 2024 seed reproduced the 1.03720-arcsec 2026 median. Independently downloaded JPL orbit and close-approach responses matched both stored JSON snapshots. All 249 repository tests passed with the comet and validation dependencies installed. Image hashes, local report links and the product manifest were also checked.

## 2026-11-29 | A new sample of comet pointing forecasts

The selection, weighting, 39 random controls per object, forecast horizon and two-sided decision thresholds were pushed to public main at `617924a` before requesting the new sample. A separate direction-agreement prediction was registered at `6a1cd09` before computing cohort outcomes. The JPL nonfragment catalogue yielded 201 metadata candidates. Screening in the pre-specified hash order selected 48 objects in each discovery era. The separated files contain 21,926 early and 49,575 later measurements. Some feeds contained separately designated fragments. Matching the packed identity excluded those rows. The orbit initializers read only early directions and the DE440s planetary ephemeris. The original L5 pilot verifies the new variational sky derivatives and reproduces the previous robust early orbit. [Sampling and frozen rules](../results/comet_weighting/protocol.json)

All 96 independent primary fits and all 88 eligible short fits converged. There are 3,744 random-subset refits. The internal 55-day replay could be scored for 72 comets and chose downweighting for six. The one-year geocentric direction-agreement rule chose it for 51. These decisions, the exact MPC line numbers and all Cartesian forecasts are frozen before accessing any cohort pointing loss. Coverage, packed identities, control draws, the six sky derivatives, scalar versus batched propagation and the two-sided decision thresholds were checked. [Early-only fitted states and decisions](../results/comet_weighting/fits)

The later positions gave 40 practical improvements, nine practical harms and 47 smaller changes. The strong two-sided criterion with random controls gave 11 improvements and one harm. The two records in C/2021 S4 moved its median error from 36.01 to 1.84 arcsec. Five records in C/2018 R3 moved it from 22.58 to 105.99. The pre-registered 34-day fits produced more backfires than 82-day fits in the paired 88 objects (22 versus nine). The geocentric agreement gate failed its newer-era harm-avoidance requirement. The training-only internal replay chose downweighting for six, all six gained, and it missed 34 other gains. The three-arcsecond threshold proposed between eras gave eight gains and one harm in 13 high-residual newer discoveries, with wide uncertainty. [All cases and registered successes and failures](comet_weighting_cohort.md)

After the primary readout, the same 34-day target measurements were frozen for the 82-day comparison at `4378dfa`. Their reweighting moved the short forecast farther in 87 of 88 objects, with a median paired displacement ratio of 12.93. A second explanatory control at `76859cb` kept the target measurements and number of exposures per observatory fixed while exchanging earlier observations for later ones at the same observatories. All 488 pairs of states for the 61 eligible comets were published at `ca4fe8b` before scoring. The typical displacement fell in 57/61, with a median paired ratio of 5.69 (bootstrap interval 4.08–8.25). Both eras give the same direction. New information from later observing dates explains part of the reduced sensitivity at fixed exposure counts, with changes in observing conditions and independent nights still possible. [Fixed-count replication and individual trials](../results/comet_weighting/fixed_count_summary.json)

All 257 repository tests passed with the comet and validation dependencies. The tests reconstruct the practical and strong counts from the nightly sky vectors, check each same-station schedule and target identity, and verify that each comet contributes once to the 5.69-fold estimate. The four numerical cross-checks independently refitted the equal, targeted and first random orbit with scalar integration and numerical derivatives. The largest difference on the 12 later median sky errors was 0.000082 arcsec. [Numerical checks](../results/comet_weighting/numerical_audit.json)

## 2026-12-06 | Registering an independent comet replication

Registered a replication of the 96-comet down-weighting result before requesting any observation. The candidates are the 37 designations left unscreened by the first cohort's cap and the 35 comets with a 2024 discovery year in the catalogue response archived on 2026-11-29, excluding C/2024 L5. Only names, catalogue arc lengths and observation counts were read. Selection, weighting, thresholds and controls are unchanged. The cap is removed, the same-record comparison is registered in advance, and four tests with explicit success, failure and undetermined outcomes are fixed. At the first cohort's proportions the short-arc harm comparison has power near 0.4 on this sample, which the registration states. No data were fetched and no fit was run. The registration takes effect when pushed to public main. [Registered rules and rule-by-rule comparison](comet_weighting_replication_prereg.md) · [Machine-readable protocol and candidate list](../results/comet_weighting_replication/protocol.json)

## 2026-12-07 | What down-weighting does when no record is wrong

Asked how many of the first cohort's 40 practical gains and nine practical harms the weighting rule produces by itself. For each comet and arc the early-only robust orbit became the truth of an artificial world. Positions were redrawn at the real times and stations with Gaussian station-night and exposure errors sized from the comet's own early residuals, and the unchanged selection and 0.10 weighting were rerun on 1,000 draws. One draw index across all comets is one artificial cohort. At 82 days the artificial cohorts gave 13 gains (central 95% 7 to 19, maximum 26) and 15 harms (9 to 22); at 34 days 16 gains (9 to 23) and 19 harms (12 to 26); at 55 days 12 and 14. The real counts are 40 and 9, 32 and 22, 25 and 14. Gains exceed the noise range at every arc. Harms sit inside it, at its lower edge for 82 days. The larger number of short-arc harms reported earlier is the size that noise alone gives. In the artificial cohorts down-weighting raises the median forecast error by two to three percent; on the real comets it lowers it by 12 to 29 percent. [Report](comet_noise_twins.md) · [Counts and intervals](../results/comet_weighting_twins/gaussian/summary.json)

Two variants bound the result. Multiplying every drawn error by 1.6 matches the real equal-weight error scale and leaves the counts at 14 and 17 for 82 days. Reassigning each comet's own early residuals to random nights and exposures keeps their sizes and removes their timing. That world gives 29 gains (22 to 38) and 17 harms (10 to 25) at 82 days, and reproduces the real 34-day and 55-day counts. The real 82-day cohort has more gains (one-sided p 0.011) and fewer harms (0.017) than it. Whether the forecast shift exceeds its own noise range separates comets with a practical change from those without, 34 of 40 against 0 of 17 at 82 days, and does not separate gain from harm. This is a post hoc analysis of opened data. Its predictions are registered for 221 unused 2010-2017 candidates and for the 72 replication candidates. No new observation has been requested. The 55-day later scores were computed here for the first time. Calculations ran on the Queen's CAC Frontenac cluster. [Extension registration](../results/comet_weighting_extension/protocol.json)

## 2026-12-07 | The registered replication: the gain-over-harm excess does not carry over

Both registrations went to the public main branch at 18:34:01 UTC (5f83a2c). The first MPC request left ten seconds later. The registered order was kept with one push per stage: rosters, raw-response hashes and early/later splits (256e04a); every fitted orbit, selected record, control and same-row state (78098d5); then scores and verdicts (7bcd36b).

Replication sample: 72 candidates, 37 selected. Eleven practical gains, six practical harms, 20 smaller changes. R1 p = 0.17, both proportions compatible with the first cohort: incidence undetermined. Short-arc harms 2/35 against 6/35 on the long arc: short-arc harm failed. Same recorded positions moved the forecast farther on the short arc in 35/35, median ratio 9.0 (5.8 to 15.5): replicated.

Extension sample, 2010-2017: 221 candidates, 106 selected. Thirty-two gains, 24 harms, 50 smaller changes. The harm proportion differs from the first cohort (Fisher p = 0.013): incidence failed. Short-arc harms 24/102 against 24/102: failed. Same-row displacement larger on the short arc in 100/102, median ratio 14.0 (10.2 to 19.9): replicated. Eight strong harms against one in the first cohort.

The first cohort's 40 to 9 was the most extreme of three samples. Pooled, 83 gains and 39 harms in 239 comets at 82 days and 88 and 48 in 225 at 34 days. The earlier statement that short arcs are harmed more often is withdrawn; new comets show 56 gains and 26 harms at 34 days. The internal 55-day replay, six hits in six triggers before, gave three gains and two harms in nine triggers in the extension sample. Per-exposure soft-L1 fitting had 93 gains and 31 harms over the three samples; that comparison was seen after the fact.

Deviations: the audit-comet regression check missed its registered 0.0001 arcsec tolerance for C/2018 R3 by 0.0012 arcsec, with the frozen scripts of 781533a giving the identical number in this environment; comet_same_rows.py was changed to skip an empty descriptive group that crashed on the extension sample. The noise-twin jobs for N1-N4 were submitted to Frontenac after the scores were public and were still queued when this entry was written.

## 2026-12-07 | Registered noise twins on the 143 new comets

The four twin arrays (Gaussian and permutation, replication and extension samples, 1,000 draws each) ran on the Queen's CAC Frontenac cluster after the scores were public, 96 tasks and about 159 CPU hours with no failure. comet_twin.py had the same SHA-256 as at the registering commit 5f83a2c. Summaries and verdicts were computed locally from the returned files.

Gaussian twins, median and central 95% of twin cohorts. Replication, 82 days: 11 real gains against 5 (2 to 10), 6 real harms against 7 (2 to 11); 34 days: 13 against 6 (2 to 11), 2 against 8 (4 to 13). Extension, 82 days: 32 against 14 (7 to 21), 24 against 16 (9 to 24); 34 days: 43 against 18 (10 to 26), 24 against 21 (13 to 28). N1 and N2 held in both samples: noise_baseline_replicated in both. N3 held at both arcs in both samples; the real median forecast error fell with down-weighting (extension 18.00 to 16.88 arcsec at 82 days, 152.3 to 124.4 at 34 days) while the twin median rose slightly.

Permutation twins. Replication, 82 days: gains 11 (6 to 16), harms 7 (3 to 12) against real 11 and 6; 34 days: real harms 2 fell below the central 95% (3 to 12). Extension, 82 days: gains 33 (24 to 42), harms 19 (12 to 27) against real 32 and 24; 34 days: real gains 43 fell above the central 95% (23 to 41). N4 failed at both arcs in both samples. One-sided p for permutation gains at least the real count at 82 days: 0.59 in both samples.

The gains exceed what the weighting rule produces with ordinary noise alone, in both new samples. Moving each comet's own residuals to random nights produces as many gains as the real comets, so the first cohort's excess over the permutation world (40 against 29 gains, 9 against 17 harms at 82 days) did not replicate. The supported reading is that the gain comes from the heavy tail of the residual distribution, not from which nights went wrong. Deviation: the twins ran under Python 3.13.2, numpy 2.5.3 and scipy 1.18.1 on Frontenac. An earlier local start of the replication Gaussian twins was stopped before any comet finished and its output deleted. [Report](comet_weighting_replication_results.md) · [Replication verdicts](../results/comet_weighting_twins/replication_verdicts.json) · [Extension verdicts](../results/comet_weighting_twins/extension_verdicts.json)
