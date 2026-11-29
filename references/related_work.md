# Verified references and related work

## Comet astrometry, weighting and comparisons on later observations

The Minor Planet Center supplies the individual dated optical positions and observatory codes. JPL's small-body query provides names, observation counts and arc lengths for the sampling frame. In this experiment DE440s supplies the positions of the massive bodies for dynamical integration. [MPC observation service](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) · [JPL SBDB query](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html) · [JPL planetary ephemerides](https://ssd.jpl.nasa.gov/planets/eph_export.html)

Vereš et al. (2017) used asteroid observations to quantify station-dependent errors and to develop astrometric weights. Królikowska and Dybczyński (2020) describe selection and weighting for long-period comet orbits and compare gravitational and nongravitational solutions. The new experiment measures the frequency and sign of a specified change to at most five early records by predicting later measured positions. [Asteroid survey weighting](https://doi.org/10.1016/j.icarus.2017.05.021) · [CODE comet catalogue](https://doi.org/10.1051/0004-6361/202038451)

## Comet C/2024 L5 and tail-biased astrometry

The 2024 Saturn ejection, the 82-day input arc, the estimated 0.0027 au miss distance and the expected outbound speed of 2.836 km/s are published by de la Fuente Marcos, de la Fuente Marcos and Aarseth. The July and September MPC circulars supply independent contemporaneous orbital elements. [Original paper, §4](https://arxiv.org/html/2410.01975v1#S4) · [July circular](https://minorplanetcenter.net/mpec/K24/K24O15.html) · [September circular](https://minorplanetcenter.net/mpec/K24/K24RQ6.html)

Tailward astrometric bias was measured for C/2017 K2, and aperture dependence has been investigated against spacecraft ephemerides for 67P. JPL defines both the projected antisolar and negative-velocity position angles. COBS publishes the actual observer estimates of tail position angle and length. Our application combines these established methods with independently dated measurements of this object. [K2 study](https://doi.org/10.3847/PSJ/ac6d58) · [67P study](https://www.sciencedirect.com/science/article/pii/S0019103520305960) · [JPL observer-table quantities](https://ssd.jpl.nasa.gov/horizons/manual.html) · [COBS observation API](https://cobs.si/help/cobs_api/observation_list_api/)

## 2026-11-28 — Tucana's motion and the M31 passage prediction

- Watkins, Evans and van de Ven (§6) already minimized a Kepler timing mass over unobserved velocities of And XII and And XIV. McConnachie et al. scanned transverse velocities for past host encounters of isolated Local Group dwarfs. The mathematical and orbital precedents matter for any originality claim. The specific question here uses a measured M31-sightline velocity of Tucana, a finite aperture crossing and a comparison for bounded spherical force profiles. [Minimum-mass timing argument](https://arxiv.org/abs/1211.2638) · [Isolated-dwarf orbital scan](https://arxiv.org/abs/2012.01586)
- Santos-Santos, Navarro and McConnachie gave a quantitative proper-motion forecast before the HST measurement. Table 1 and §3.3 specify the sky data, two NFW masses and the approximately 11 Gyr flight time. We reconstructed the forecast and checked the printed Cartesian row against its sky coordinates. [Historical forecast](https://arxiv.org/html/2207.02229#S3.SS3)
- Bennet, Patel et al. measured Tucana's first systemic proper motion. Their Tables 2 and 3 give observational inputs and a separate Cartesian check. Their §III.4 describes fixed MW and M31 masses, and §IV.6 considers Tucana's encounter and quenching history. [HST study](https://arxiv.org/html/2509.11299v2) · [Checksum-verified input rows](../results/tucana_passage/measurements.json)
- The distance and spectroscopy variants draw on the compilations and reductions of Gregory et al. and Taibi et al. The moving-host integrations also use the M31 proper motion in the newer Gaia supergiant analysis. [Gregory et al.](https://arxiv.org/abs/1902.07228) · [Taibi et al.](https://arxiv.org/abs/2001.11410) · [M31 supergiant astrometry](https://arxiv.org/abs/2508.01127)

## 2026-11-17 population/transport and data feasibility check

- J. D. Meiss, *Thirty Years of Turnstiles and Transport*, Chaos 25, 097602
  (2015), [arXiv:1501.04364](https://arxiv.org/abs/1501.04364),
  [DOI](https://doi.org/10.1063/1.4915831). Abstract and metadata checked.
  Establishes extensive prior art for phase-space transport/flux. No theorem
  imported and no equivalence/priority claim for the present formulation.
- Joyce–Marcos–Sylos Labini's [core-ejection abstract](https://arxiv.org/abs/0811.2752)
  rechecked: re-expanding-core energy transfer is established. See the
  previously recorded bibliography entry; no new physical mechanism claimed.
- [IllustrisTNG background](https://www.tng-project.org/data/docs/background/)
  and [specifications](https://www.tng-project.org/data/docs/specifications/):
  inspected public-run description, high-cadence subbox table, particle
  fields and subbox subhalo-list/centre documentation. Suitable candidate
  simulation data; no download, authentication success or analysis claimed.
- Marchetti, Evans & Rossi, *Gaia DR3 in 6D: The search for fast hypervelocity
  stars and constraints on the Galactic Centre environment*,
  [arXiv:2206.06962](https://arxiv.org/abs/2206.06962). Abstract and metadata
  checked. Demonstrates an existing six-dimensional-data escape-candidate
  application. Our identifiability assessment is a project inference, not
  a result attributed to their paper. No Gaia sources were fitted here.

The original dated review below is preserved as history.

Checked **2026-11-06** against primary author/publisher sources or official
software documentation. Reading scope is stated explicitly. This is a targeted
review, not a proof that no earlier equivalent method exists. Search-result
snippets alone were not used to transcribe the central equations.

| Reference | Verified source and reading scope | Relevance / novelty implication |
|---|---|---|
| Carrera & Giulini, *Influence of global cosmological expansion on local dynamics and kinematics*, Rev. Mod. Phys. 82, 169-208 (2010) | [arXiv:0810.2712](https://arxiv.org/abs/0810.2712), [DOI](https://doi.org/10.1103/RevModPhys.82.169). Abstract, downloaded full text, relevant local-dynamics discussion. | Established framework; distinguish dynamics, coordinates and measurement. |
| Nandra, Lasenby & Hobson, *The effect of an expanding universe on massive objects*, MNRAS 422, 2945-2959 (2012) | [arXiv:1104.4458v3](https://arxiv.org/abs/1104.4458v3), [DOI](https://doi.org/10.1111/j.1365-2966.2012.20617.x). §4.2, Eqs. 55-61 and Fig. 4 read; PDF pages 11-12 visually checked. | Direct precedent for the circular-launch experiment. The numerical mismatch is an open audit item, not an originality claim. |
| Nesseris & Perivolaropoulos, *The Fate of Bound Systems in Phantom and Quintessence Cosmologies*, Phys. Rev. D 70, 123529 (2004) | [arXiv:astro-ph/0410309](https://arxiv.org/abs/astro-ph/0410309), [DOI](https://doi.org/10.1103/PhysRevD.70.123529). Abstract and relevant effective-potential discussion in downloaded text. | Time-dependent dissociation and centrifugal-barrier effects are established topics. Different background history from this experiment. |
| Nolan, *Particle and photon orbits in McVittie spacetimes*, Class. Quantum Grav. 31, 235008 (2014) | [arXiv:1408.0044](https://arxiv.org/abs/1408.0044), [DOI](https://doi.org/10.1088/0264-9381/31/23/235008). §II Eqs. 13-15 and relevant bound-orbit statements. | Source of exact geodesic equations. Existence of bound geodesics is not new; it is distinct from classifying arbitrary finite initial data. |
| Antoniou & Perivolaropoulos, *Geodesics of McVittie Spacetime with a Phantom Cosmological Background*, Phys. Rev. D 93, 123520 (2016) | [arXiv:1603.02569v2](https://arxiv.org/abs/1603.02569v2), [DOI](https://doi.org/10.1103/PhysRevD.93.123520). Abstract and §§II-III relevant equations/criteria. | Existing Newtonian-versus-GR dissociation study. Its numerical displacement criterion is not identical to future boundedness. |
| Pavlidou, Tetradis & Tomaras, *Constraining Dark Energy through the Stability of Cosmic Structures*, JCAP 05 (2014) 017 | [arXiv:1401.3742v2](https://arxiv.org/abs/1401.3742v2), [DOI](https://doi.org/10.1088/1475-7516/2014/05/017). Metadata and abstract checked. | Observational stability constraints already proposed; this project does not reproduce their data analysis. |
| Korkidis, Pavlidou & Tassis, *Turnaround density evolution encodes cosmology in simulations* (2023) | [arXiv:2304.14434](https://arxiv.org/abs/2304.14434), [publisher](https://doi.org/10.1051/0004-6361/202345886). Abstract and publisher discussion inspected. | Environmental departures from spherical symmetry affect turnaround statistics; motivates the next direction. |
| Jayswal & Kopeikin, *Local coordinates and motion of a test particle in the McVittie spacetime*, Class. Quantum Grav. 42 (2025) | [arXiv:2410.19968v3](https://arxiv.org/abs/2410.19968v3), [full HTML](https://arxiv.org/html/2410.19968v3), [DOI](https://doi.org/10.1088/1361-6382/adb7b4). Abstract, local-coordinate discussion and orbital-element sections, especially §6. | Recent prior art for coordinate removal and orbital effects. Short-period perturbative averaging should not be assumed valid at the outer escape boundary. |
| Benisty, *Multiscale Cosmic Curvature: from Local Structures to Cosmology* (2025) | [arXiv:2504.03009v2](https://arxiv.org/abs/2504.03009v2), [full HTML](https://arxiv.org/html/2504.03009v2). Abstract and introduction/model discussion. | Curvature-based multiscale comparisons already exist. Search results used an older title; bibliography uses the verified v2 title. |
| Villanueva & Vega, *Extreme-mass ratio inspirals in Schwarzschild - de Sitter spacetime I: Weak-field orbits*, Phys. Rev. D 114, 044059 (2026) | [arXiv:2602.17154v2](https://arxiv.org/abs/2602.17154v2), [DOI](https://doi.org/10.1103/npk4-61t8). Metadata and abstract checked, not a full technical review. | Recent orbital/environmental prior art. Its radiation-reaction problem differs from the nondissipative evolving tide studied here. |
| Planck Collaboration, *Planck 2018 results. VI. Cosmological parameters*, A&A 641, A6 (2020) | [arXiv:1807.06209v4](https://arxiv.org/abs/1807.06209v4). Abstract values explicitly checked. | Source of the fiducial 67.4, 0.315 benchmark, not a newly analyzed dataset. |

## Existing numerical tools considered

Physical conversion uses the [IAU 2015 B3 nominal solar mass parameter](https://iauarchive.eso.org/static/resolutions/IAU2015_English.pdf),
`GM_sun^N=1.3271244e20 m³/s²`, not a separately rounded product of G and M_sun.

- [SciPy solve_ivp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html):
  DOP853 and Radau supply complementary integration methods, events and dense
  output. Used directly; this project adds physical criteria, not a new ODE solver.
- [EinsteinPy geodesic source](https://github.com/einsteinpy/einsteinpy/blob/main/src/einsteinpy/geodesic/geodesic.py):
  documented high-level choices include Schwarzschild, Kerr and Kerr-Newman.
  That interface did not provide the time-dependent McVittie experiment as an
  immediate built-in choice. This is not a claim that EinsteinPy cannot be extended.
- [REBOUND additional-force interface](https://rebound.hanno-rein.de/simulation/variables/):
  a suitable route for later many-body/environmental work. A small radial and
  Cartesian SciPy implementation was easier to audit for this restricted cycle.

## Search scope and limits

Queries combined “cosmological expansion bound systems”, “McVittie orbital
stability”, “time-dependent turnaround”, “adiabatic invariants separatrix”,
“future bound orbits”, “phase space”, “escape basin”, and software-specific
McVittie/EinsteinPy/REBOUND terms. Foundational papers were followed to their
primary texts; recent searches included 2024, 2025 and 2026 results.

No equivalent packaged classifier was identified in this targeted search, but
that is weak negative evidence. A publication review must cover dynamical-systems
barrier certificates, asymptotically autonomous Hamiltonian systems, halo
unbinding algorithms, and broader citation networks. The phase-memory example
is an expected possibility of nonautonomous mechanics; it is not intrinsically
a novel discovery.

`source_manifest.json` records hashes of locally downloaded PDFs. Those files
and extracted texts are temporary research inputs under ignored `tmp/`; the
repository does not redistribute them as original project deliverables.

## Second-cycle update: tidal binding and existing implementations

Checked 2026-11-06. These references narrow the possible contribution substantially.

| Reference | Source and reading scope | Consequence for this project |
|---|---|---|
| Stücker, Angulo & Busch, *The Boosted Potential* (2021) | [arXiv:2107.13008v2](https://arxiv.org/abs/2107.13008v2), [DOI](https://doi.org/10.1093/mnras/stab2913). Downloaded full PDF; §§2.5–2.6, relevant §5 discussion, Appendix A and B inspected. | Prior art explicitly incorporates environmental tides into a binding criterion and discusses saddle escape energies and time-dependent work. Merely adding tides or an energy barrier is not novel. |
| Stücker, Ogiya, Angulo, Aguirre-Santaella & Sánchez-Conde, *Tidal Stripping in the Adiabatic Limit* (2023) | [arXiv:2207.00604v2](https://arxiv.org/abs/2207.00604v2), [DOI](https://doi.org/10.1093/mnras/stad844). Metadata and abstract read; full PDF archived, not comprehensively reviewed. | Existing NFW remnant model and public implementation; structure–tide degeneracy already articulated. Our fixed-potential tracer experiments do not model self-consistent stripping. |
| Busha, Adams, Wechsler & Evrard, *Future Evolution of Structure in an Accelerating Universe*, ApJ 596, 713–724 (2003) | [arXiv:astro-ph/0305211](https://arxiv.org/abs/astro-ph/0305211), [DOI](https://doi.org/10.1086/378043). Metadata and abstract verified. | Future-binding criteria with analytical and simulation support predate this project. No equation-by-equation replication undertaken here. |
| Zotos, *Revealing the escape mechanism of three-dimensional orbits in a tidally limited star cluster*, MNRAS 446, 770–792 (2015) | [arXiv:1411.4864](https://arxiv.org/abs/1411.4864), [DOI](https://doi.org/10.1093/mnras/stu2129). Metadata and abstract verified. | Long-lived trapped and escaping trajectories in a Plummer tidal model are established. Its rotating cluster frame differs from our inertial constant-tensor setup. |

The comparison to Boosted Potential is methodological, not a performance
benchmark. This project has not run its halo finder or reproduced its simulation
populations. Our special monotone-alpha model permits strict mathematical
future bounds without assuming energy conservation; this alone does not
establish a novel or practically superior method.

Official [galpy Hernquist documentation](https://docs.galpy.org/en/v1.8.0/reference/potentialhernquist.html)
was checked for normalization: its amplitude is twice total mass. Our profiles
define total mass directly and are verified by force differentiation, enclosed
mass limits, and independent Cartesian dynamics. Search terms added this cycle
include “cosmological halo binding tidal saddle”, “boosted potential”,
“adiabatic tidal stripping”, and “Plummer tidal escape basin”.

The finite-horizon pivot also triggered a control-theory search. Two primary
sources were checked:

- Prajna & Jadbabaie, *Safety Verification of Hybrid Systems Using Barrier
  Certificates* (2004): [author-hosted PDF](https://web.mit.edu/~jadbabai/www/papers/hscc04_2.pdf),
  abstract and §3.1 inspected. Uncertain-system barrier methods are established;
  our first-crossing proof is not a claim to invent that framework.
- Li, Wu, Wu, Wang & Xue, *Converse Barrier Certificates for Finite-time Safety
  Verification of Continuous-time Perturbed Deterministic Systems*,
  [arXiv:2402.17167v2](https://arxiv.org/abs/2402.17167v2), revised January 2026:
  metadata and abstract inspected. General finite-time confinement under
  disturbances has a developed theory; we have not compared its constructive
  implementations to the present simple energy/torque budget.

These texts do not by themselves settle whether the particular astrophysical
specialization has appeared elsewhere. They do rule out treating the broad
idea of finite-horizon uncertainty certification as a discovery of this project.

## Evolving uncertainty and joint work/torque comparison

- Gnedin & Ostriker, *On the Self-Consistent Response of Stellar Systems to
  Gravitational Shocks* (1999), [primary abstract](https://arxiv.org/abs/astro-ph/9902326),
  [DOI](https://doi.org/10.1086/306864): metadata and abstract read. Time-dependent
  tidal work and self-consistent potential response are established phenomena.
  Our prescribed spherical potential does not reproduce that self-consistency.
- Petit, Laskar & Boué, *Hill stability in the AMD framework*, A&A 617, A93
  (2018), [primary full text](https://arxiv.org/html/1806.08869v1),
  [DOI](https://doi.org/10.1051/0004-6361/201833088): abstract and §2.1, including
  the conserved energy/angular-momentum constraints and Eqs. 14–19, inspected.
  This is direct prior art for forbidden-region reasoning. Classical Hill
  stability does not generally prohibit outer-body ejection. Our driven-tracer
  radial guarantee has different assumptions and conclusion; no equivalence or
  superiority is asserted. The Marchal–Bozis original was located, but its
  publisher page was inaccessible; it is not counted as directly read.
- [Official galpy Plummer DF documentation](https://docs.galpy.org/en/stable/reference/dfplummer.html):
  checked the isolated distribution function used to derive the mock sampler.
  The resulting sample is not equilibrium in the added cosmological/tidal field.
- [python-flint 0.9.0 Arb documentation](https://python-flint.readthedocs.io/en/latest/arb.html)
  and [FLINT Arb documentation](https://flintlib.org/doc/arb/index.html): checked
  ball representation, exact-number conversion, comparison and enclosure
  semantics. The implementation uses them for scalar inequalities, not ODE
  integration. This is use of established numerical software.

Searches added “Hill stability energy angular momentum”, “finite-time orbital
confinement perturbation”, and “barrier angular momentum bounded perturbations”.
They support caution about novelty, not a comprehensive absence claim. The
large measured gain is against this repository's earlier conservative estimate.
An external-code comparison is still outstanding.

In cycle 5 the reading of Busha et al. was extended from its abstract to
[the primary full text, §§II.2 and IV.1–IV.2](https://arxiv.org/html/astro-ph/0305211v1).
Its binding criteria, future isolation and asymptotic geometry preclude claiming
cosmic isolation itself as a discovery. This project does not adopt or audit
its numerical horizon normalization; only the relevant physical and
methodological precedent is used here. The new integrated-envelope theorem
remains a statement in the declared Newtonian model, not a reproduction of a
global relativistic spacetime calculation.

## Exact-curvature follow-up

Vandeev & Semenova, *Tidal forces in Kottler spacetimes*, Eur. Phys. J. C 81,
610 (2021), [publisher](https://doi.org/10.1140/epjc/s10052-021-09427-8),
[arXiv full text](https://arxiv.org/html/2204.13203v1): metadata and §§2–4 read,
especially radial geodesic Eqs. 8–11 and freely falling tidal Eqs. 19–21.
The arXiv posting is from 2022, after the journal publication. This is direct
prior art for the tidal eigenvalues independently verified from the metric
in cycle 6. Later detailed deviation solutions were not audited. Our
horizon-regular tetrad and integrated-envelope calculation do not imply a
new Kottler tidal law or a finite-size self-gravitating GR solution.

## Originality audit and classical benchmark

Reading of Stücker et al. (2023) was extended to [§2.3, Appendix A and B.2](https://arxiv.org/html/2207.00604v2).
The static effective-potential method is now implemented as an external-formula
benchmark, specialized to our Plummer profile. The new algebraic audit proves
that our zero-forcing `G` is the same barrier gap. This does not reproduce the
authors' self-consistent stripping code. See the [assessment](../docs/novelty_assessment.md).

- Peñarrubia, *Stochastic tidal heating by random interactions with extended
  substructures* (2019), [primary abstract](https://arxiv.org/abs/1901.11536),
  [DOI](https://doi.org/10.1093/mnras/stz338): metadata and abstract inspected.
  Joint energy/angular-momentum diffusion is direct precedent for considering
  both quantities. Its statistical formulation is different from an all-history
  deterministic guarantee. Full HTML retrieval failed; equations were not audited.
- Scheeres & Brown, *Bounds on energy and angular momentum loss in the full
  n-body problem* (2023), [publisher full text](https://link.springer.com/article/10.1007/s10569-023-10148-1):
  abstract and §1 inspected. The amended-potential treatment reinforces the
  extensive prior art for energy/angular-momentum constraints and escaping
  subsystems. Rigid many-body aggregates differ from the present driven tracer;
  no exact theorem equivalence is asserted.

Searches also included exact combinations of “orbital confinement”,
“integrable perturbations”, “tidal barrier certificate”, and uncertain
energy/angular momentum. Irrelevant or empty search results carry no positive
weight for a novelty claim. The static experiment now tests a published method,
but an equal-assumptions nonautonomous competitor remains outstanding.

## Continuous follow-up: integral budgets and scalar comparison

The read of [Prajna & Jadbabaie (2004)](https://web.mit.edu/~jadbabai/www/papers/hscc04_2.pdf)
was extended to §3.3, Theorem 3 and its proof. Integral constraints are explicitly
part of that barrier framework. The author PDF was downloaded, hashed and read
locally when subsequent web-viewer requests timed out. Our remaining-budget
state mapping is supplied explicitly in the [follow-up derivation](../docs/comparison_followup.md).
This establishes overlap of the general framework, not priority of the specific
Plummer inequality or equivalence to all of the paper's hypotheses.

- Bihari, *A generalization of a lemma of Bellman and its application to
  uniqueness problems of differential equations* (1956),
  [publisher metadata](https://doi.org/10.1007/BF02022967): title, author,
  journal volume/pages and issue year checked. Full text is subscription-only
  and was not read. The scalar integration in the project is proved directly.
  A search-supplied DML link resolved to a different 1984 paper and was rejected.
- Kolathaya & Ames, *Input-to-State Safety with Control Barrier Functions*,
  [arXiv full text](https://arxiv.org/html/1803.03035v2),
  [DOI](https://doi.org/10.1109/LCSYS.2018.2853698): abstract, setup and early
  definitions inspected. Controller synthesis and enlarged safe sets differ
  from the passive fixed-boundary integral-budget task; no direct algorithmic
  performance equivalence is claimed.

The matched experiment compares two scalar estimates on identical physical
inputs. It does not run an external SOS/reachability solver. Published general
mathematics supplies the comparison principle, while the quantitative Plummer
specialization and its numerical results are computed in this repository.
# Profile evolution and phase timing: source audit, 2026-11-06

- **Du et al. (2024), [Tidal evolution of cored and cuspy dark matter halos](https://arxiv.org/html/2403.09597v2),
  [published DOI](https://doi.org/10.1103/PhysRevD.110.023019).** Read the introduction,
  §§II.1, III.1–III.2 through equations (22)–(31), and IV.3. These describe
  calibrated evolving profiles, distinct from our fixed-shape mass rescaling.
  No GALACTICUS run, raw author simulation, or uncertainty-envelope calibration
  was performed. The HTML snapshot hash and reading limits are recorded.
- **Pontzen & Governato (2012), [How supernova feedback turns dark matter cusps into cores](https://arxiv.org/html/1106.0499v2),
  [published DOI](https://doi.org/10.1111/j.1365-2966.2012.20571.x).** Read §3 and
  §4 equations (12)–(14). Rapid closed potential cycles can transfer energy;
  orbital phase and ramp times matter. This is direct prior art for the
  mechanism in our adversarial example. Their phase-averaged heating model
  is not a worst-case all-future confinement certificate.
- **van den Bosch et al. (2017 preprint), [Disruption of Dark Matter Substructure: Fact or Fiction?](https://arxiv.org/abs/1711.05276).**
  Metadata and abstract only. It cautions against equating a global energy
  change with complete subhalo disruption. No full-text theorem or simulation
  from this source was reproduced.

These sources motivate and limit the [profile-evolution follow-up](../docs/profile_evolution.md).
Neither the shell theorem nor heating by a time-dependent potential is an
original discovery of this project.

## Finite transport energy and kinetic dynamics: 2026-11-06

- **Kunze (2021), [A second look at the Kurth solution in galactic dynamics](https://arxiv.org/html/2107.01541v1).**
  Read the introduction through Theorem 1.1 and remarks, plus the start of
  §2. The distribution, uniform density, self-potential, scale equation and
  zero-tide period supply the benchmark. Its conditional rigidity result
  cautions against treating this special family as generic. The complete
  rigidity proof was not audited. The cited date identifies the preprint.
- **Mitchell, Hwang & Ryne (2021), [Kurth Vlasov-Poisson Solution for a Beam in the Presence of Time-Dependent Isotropic Focusing](https://accelconf.web.cern.ch/ipac2021/papers/wepab248.pdf),
  [DOI](https://doi.org/10.18429/JACoW-IPAC2021-WEPAB248).**
  Read the abstract/setup and the 6D Bunched Beam section, equations (9)–(15),
  using local raw PDF text. It explicitly treats time-dependent isotropic
  focusing and a uniform-ball scaling solution. Its repulsive self-force
  requires a sign change for gravity. Numerical-result excerpts were inspected;
  the authors' beam simulation was not run.
- **Fimin (2026), [Trapped Vlasov-Poisson-Λ Equilibria and Tidal Response](https://www.scirp.org/journal/paperinformation?paperid=154837),
  [DOI](https://doi.org/10.4236/jamp.2026.1410201).**
  Metadata lists October 2026, before this research date. Read §§1–2, §3.1,
  §§3.4–3.5 and equations (15)–(17). Section 3.5 already gives the positive-Λ
  isotropic scale equation and conserved energy. This directly removes that
  proposed extension as a novelty candidate. We independently verify the
  scaling identities used here; the paper's other equilibrium and response
  arguments have not all been audited.

Snapshots, sizes, hashes and reading scopes are in `source_manifest.json`.
The SCIRP response arrived gzip-encoded and was decompressed before local
inspection; the manifest identifies the decoded HTML. A web-viewer timeout
for the conference PDF was bypassed with a normal primary-source download.
The local browser/text-processing fallbacks do not represent additional
scientific evidence. No external author code, astrophysical observations or
simulation dataset was used in this benchmark.

## Kinetic validation and collective information: 2026-11-07

This follow-up, unlike the previous exact-characteristic benchmark, executes
an external self-consistent particle solver and an independent radial mesh.

- **Straub (2024), [Numerical experiments on stationary, oscillating, and damped spherical galaxy models](https://doi.org/10.1016/j.physd.2024.134351)**,
  [preprint](https://arxiv.org/html/2405.01235v1). Read the introduction and
  numerical scheme in Appendix A.3. The associated
  [radVP source](https://github.com/c-straub/radVP) is pinned at
  d748d5c74b0cba221768214a794ba1b9fc18629d. The actual radial mass routine,
  particle deposition and characteristic integrator were inspected and run.
  The originating thesis is *Pulsating Galaxies* (Bayreuth, 2024),
  DOI 10.15495/EPub_UBT_00007639. The complete thesis was not read.
  The origin-quadrature finding concerns that pinned implementation;
  published high-resolution scientific conclusions were not re-evaluated.
- **Ramming & Rein (2018), [Oscillating solutions of the Vlasov–Poisson system—A numerical investigation](https://doi.org/10.1016/j.physd.2017.10.013)**,
  [2016 preprint](https://arxiv.org/html/1602.07989v1). Read §2 and the beginning
  of §3, including canonical perturbations and the Kurth benchmark. Their
  weighted, tens-of-millions-of-particles calculations differ from our Sobol
  samples. Reproducing an exact pulsation is an established solver test.
- **Kunze & Ortega (2025), [Bifurcation from the Kurth solution in galactic dynamics](https://arxiv.org/html/2512.07746v1)**.
  Read the introduction, Theorems 1.5–1.6, and Proposition 10.2 through the
  beginning of its proof. Infinitely many uniform-density weak equilibria and
  surrounding periodic states are already established. The bifurcation
  construction was not fully audited. This removes a potentially misleading
  novelty claim based on merely extending the exact distribution family.
- **Lund, Kikuchi & Davidson (2009), [Generation of initial kinetic distributions for simulation of long-pulse charged particle beams with high space-charge intensity](https://doi.org/10.1103/PhysRevSTAB.12.114801)**.
  Appendix B, equations B1–B7, provides the relevant phase-amplitude coordinates
  and linear-force Courant-Snyder invariants. The present normalized variables
  belong to that known framework; their use is not a new invariant principle.
- **Söderlind (2006), [The logarithmic norm. History and modern theory](https://doi.org/10.1007/s10543-006-0069-9)**.
  Author-university metadata and abstract checked; the article full text was
  not accessed. The inequality used in `coherent_bound.md` is proved there
  directly rather than being accepted on the strength of an unread source.

The targeted source audit used queries for Kurth nonlinear stability,
Kurth/Ermakov confinement, logarithmic-norm growth bounds, and radVP/compmass
or origin-mass defects. No matching public defect report was found in that
limited search; the repository's public issues listing was empty at inspection.
These negative searches cannot establish priority or absence of private
knowledge. No external communication was performed. Retrieval hashes and
precise reading scopes are retained in `source_manifest.json`.

## Particle variation and sampling limits: 2026-11-07

This follow-up studies the negative temporal variation of an enclosed-mass
estimate, rather than total-variation distance between probability measures.
The external author contact is separately logged; no additional contact or
submission was made for this investigation.

- **Campos Pinto, Sonnendrücker, Friedman, Grote and Lund**, *Noiseless
  Vlasov-Poisson simulations with linearly transformed particles*,
  [2013 preprint revision](https://arxiv.org/html/1211.5047v2).
  Abstract and introduction read. The introduction explicitly distinguishes
  weak from smooth particle convergence and requires increasing particle
  overlap for smooth estimates. This is direct prior art against describing
  joint particle-number/smoothing refinement or particle noise as new.
  The paper's full method and numerical results were not audited here.
- **Wilhelm and Kirchhart**, *An Interpolating Particle Method for the
  Vlasov-Poisson Equation*, [2022 revision](https://arxiv.org/html/2202.11078v3).
  Abstract, sections 1-3 and the opening of section 4 read. Their quadrature
  versus interpolation distinction is relevant to noise-sensitive derived
  functionals. The interpolation algorithm was not implemented or compared
  with our solver, and no superiority claim is inferred from the abstract.
- **Deluzet, Guillet and Narski**, *A hierarchical sparse-grid particle method
  for the Vlasov-Poisson system*, [2026 preprint](https://arxiv.org/html/2607.19898).
  Abstract and sections 2.1.2-2.1.3 read. Their stochastic framework explicitly
  assumes IID samples of the true density and separates smoothing bias from
  statistical variance. Those assumptions are not evidence of independence
  for a self-consistent numerical particle ensemble. The full error analysis
  and numerical comparisons were not audited.
- **Skellam (1946)**, *The Frequency Distribution of the Difference between
  Two Poisson Variates Belonging to Different Populations*, JRSS 109(3), 296,
  [publisher DOI](https://doi.org/10.1111/j.2397-2335.1946.tb04670.x).
  Publisher and PubMed metadata verified through the web tool. Direct local
  PubMed retrieval returned a challenge page, explicitly marked in the source
  manifest. The original paper was not fully read. The positive-part moment
  used in our joint-limit calculation is derived independently and checked
  against a direct two-Poisson probability sum.

The search also checked combinations of particle/Vlasov, negative temporal
variation, empirical flux, enclosed mass, crossing noise and time refinement.
No exact match to our confinement-functional example was found in that
limited search. This is not a priority claim: level-crossing flux identities,
noncontinuity of variation, rectification of statistical noise and PIC
overlap conditions are established ideas. The narrower contribution under
assessment is their explicit quantitative implication for this diagnostic.

## Cold evolving source enclosure: 2026-11-07

- **Gair (2001)**, *Spherical Universes with Anisotropic Pressure*,
  [arXiv full text](https://arxiv.org/html/gr-qc/0110017v1), CQG 18, 4897–4919,
  [DOI](https://doi.org/10.1088/0264-9381/18/22/313).
  Read the abstract, introduction/model, sections 2 and 3.1, the shell-crossing
  discussion (equations 26–27), and section 3.3 including oscillating clusters.
  Angular-momentum shells with a cosmological constant and their crossing
  restrictions are established. The paper is relativistic; our Newtonian
  finite-time bound is derived independently. Its unequal-period obstruction
  is direct prior art against extrapolating an ordered oscillation indefinitely.
  The full metric construction was not audited.
- **Böhmer and Harko (2007)**, *On Einstein clusters as galactic dark matter
  halos*, [arXiv full text](https://arxiv.org/html/0705.1756v2).
  Read the abstract, section 2 through equation (19), the opening of section
  3 and the radial-perturbation setup. Equation (19) already gives the
  Newtonian circular balance including Lambda used to choose our shell
  angular momenta. Their later stability and phenomenological conclusions
  were not audited or used as premises. The publisher web route failed;
  the arXiv primary text was accessible and archived.
- **Szybka and Rutkowski (2020)**, *Einstein clusters as models of inhomogeneous
  spacetimes*, [publisher full text](https://link.springer.com/article/10.1140/epjc/s10052-020-7948-0).
  Read the introduction and section 2 via the web tool, especially the
  circular-orbit construction and shell-crossing limitations of dust models.
  The backreaction results were not audited and are not used in our proof.

The targeted searches included validated Vlasov/particle error bounds,
spherical cold shells, Newtonian Einstein-cluster oscillations and shell
crossing. They identify clear model-class prior art; they do not establish
priority for the particular interval certificate. Energy barriers, continuity
flux identities and logarithmic-norm defect estimates are standard tools.
The present contribution under assessment is their reproducible combination
for a nonempty, error-inclusive confinement calculation. It remains restricted
to a cold source on a proved finite interval. No external message was sent.

## Warm-source extension: 2026-11-07

- **Körner and Rein (2021)**, *Strong Lagrangian solutions of the
  (relativistic) Vlasov–Poisson system for non-smooth, spherically symmetric
  data*, [primary full text](https://arxiv.org/html/2106.08065v1),
  [DOI](https://doi.org/10.1137/20M1378910). Read the introduction, theorem
  2.2 and sections 3.1–3.5. The bounded-data hypothesis matters: our singular
  core cannot be inserted into that theorem. Our report treats the bounded
  outer component with the fixed core force separately and states the local
  external-field adaptation. Their global theorem is not claimed to cover
  our positive-alpha problem unchanged.
- **Iacobelli (2022)**, *A New Perspective on Wasserstein Distances for
  Kinetic Problems*, [primary full text](https://link.springer.com/article/10.1007/s00205-021-01705-9).
  Read the introduction, section 2.2 and section 3 through theorem 3.1,
  including its two density assumptions. Transport stability, anisotropic
  distances and improvements over crude Gronwall bounds have substantial
  prior art. No numerical constants or theorem are imported into our
  annular proof.
- **Hauray (2012–2013)**, *Mean field limit for the one dimensional
  Vlasov–Poisson equation*, [primary lecture PDF](https://proceedings.centre-mersenne.org/item/10.5802/slsedp.47.pdf).
  Only the abstract and introduction were accessible in the successful
  initial read; subsequent retrieval returned HTTP 403. It is background
  prior art for one-dimensional weak–strong stability, not a checked theorem
  used in this proof. No access-control bypass was attempted.

The spherical pair-energy decomposition was derived directly and checked
against the independent pair kernel, including reordered labels. The
targeted literature search does not establish priority for that rearrangement
or for the combined finite-time certificate.

## Classical finite-time comparator: 2026-11-14

- **David Tong**, *Dynamics and Relativity*, chapter 4, sections 4.2.1 and
  4.3, [primary course notes](https://www.damtp.cam.ac.uk/user/tong/relativity/four.pdf).
  Read the effective-potential reduction and the radial travel-time integral
  (printed pages 52 and 55). These are classical tools, not originality
  candidates. The project adapts them to an independently bounded energy
  increase in an evolving spherical source and performs outward-rounded
  quadrature. The notes do not prove the project's warm-source enclosure.
  A different PDF URL, ending in `stephen.pdf`, returned HTTP 502; the
  chapter-specific primary PDF above was successfully read.

## Continuous mass reconstruction and sharp-edge study: 2026-11-14

- **Colombi and Touma (2014)**, *Vlasov-Poisson in 1D: waterbags*,
  [primary abstract](https://arxiv.org/abs/1404.5175),
  [primary full text](https://arxiv.org/html/1404.5175v1).
  Read the introduction, the description of boundary-based waterbags,
  force reconstruction and the refinement/diagnostic discussion. The work
  establishes clear prior art for continuous phase-space representations
  and careful convergence diagnostics. Its adaptive planar waterbag
  boundaries are different from our radial affine-label sheets with
  discrete velocity quadrature. No theorem or error constant is imported.
  The arXiv submission is 21 April 2014; the generated HTML header's 2026
  date is not the publication date. The full HTML was accessible.

The present edge counterexample and reference energy were derived directly.
This targeted reading does not establish priority for either identity or
for the modified reference. They are not claimed as new general principles.

## Physical energy/current first-exit closure: 2026-11-14

- Rechecked **Körner–Rein (2021)**, [primary full text](https://arxiv.org/html/2106.08065v1),
  theorem 2.2, characteristic-flow properties, and sections 3.4–3.5 on
  continuation and conservation. These support the bounded outer-data
  framework. The prescribed core/alpha-field adaptation is stated explicitly
  in the new report; their global theorem is not quoted as directly covering
  the combined singular core and positive-alpha model.
- The initial density/transport search also located **Pagès and Panloup
  (2026)**, *Kolmogorov-Smirnov distance and discrepancies versus Wasserstein
  distances*, [primary abstract](https://arxiv.org/abs/2605.03528).
  Only metadata and abstract were read. No theorem or constant is imported;
  the successful route does not use a probability-distance estimate.

The new proof retains the project's exact spherical pair-energy identity,
derives an inverse-radius moment factorization and closes two first-exit
barriers. These ingredients do not establish historical priority. A focused
equivalence/novelty review of the completed criterion and external mathematical
review remain to be done before making an originality or publication claim.
# Localized-work follow-up — 2026-11-14

Rechecked the abstract, model and introductory statements in
[Hadžić, Rein, Schrecker and Straub (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12271275/).
Its linear damping/oscillation dichotomy concerns specific polytropic shells
with a central point mass and fixed angular-momentum modulus. It is relevant
to the danger of assuming damping at a sharp edge, but supplies no theorem
for this nonlinear warm waterbag with repulsive alpha*r force.

Also checked [Rein's energy-Casimir reduction paper](https://arxiv.org/abs/math-ph/0105017)
at the abstract/metadata level (2001 preprint; journal publication 2002).
It establishes context for known energy methods, not priority for our
localized quantitative construction. No theorem from that paper is used.
Historical originality and an exhaustive search remain unverified. The new
T=4.2 proof is derived in [the localized-work report](../docs/local_work.md).

## Periodic source escape and small-amplitude scattering — 2026-11-14

- **Joyce, Marcos and Sylos Labini (2009)**, *Energy ejection in the collapse
  of a cold spherical self-gravitating cloud*, [primary abstract/metadata](https://arxiv.org/abs/0811.2752).
  The abstract explicitly describes outer particles scattering through a
  re-expanding central core and gaining escape energy. Reading scope here is
  the abstract, not its full simulations or estimates. This is direct prior
  art for the broad pumping mechanism, not a theorem imported into our proof.
- **Levin et al. (2014; preprint 2013)**, *Nonequilibrium Statistical Mechanics
  of Systems with Long-Range Interactions: Ubiquity of Core-Halo Distributions*,
  [primary abstract and bibliographic record](https://arxiv.org/abs/1310.1078),
  DOI 10.1016/j.physrep.2013.10.001. The abstract discusses density oscillations,
  particle-wave transfer, parametric resonance and halo formation. No
  resonance or chaotic-set theorem is imported; our witness escapes in one pass.
- **Kunze (2021)**, [primary full text](https://arxiv.org/html/2107.01541v1),
  rechecked introduction, equations (1.4)–(1.8), and the explicitly special
  nature of the Kurth family. The source is prior art. The positive-alpha
  scaling identities remain the directly verified ones in finite_profiles.md;
  Kunze's alpha=0 result is not mislabeled as a positive-alpha theorem.
- Searches also located the accelerator particle-core literature, including
  [Qiang, Hofmann and Ryne's 2001 conference paper](https://proceedings.jacow.org/p01/PAPERS/TPPH033.PDF).
  Primary PDF abstract/introduction checked: it treats a core/test-particle
  model and resonance-driven halo amplitudes with a different self-force sign.
  This reinforces the established status of phase-sensitive particle-core
  dynamics; no detailed formula or novelty conclusion is taken from it.

The focused question remaining is priority of the particular all-frozen-bound
versus periodic-escape proposition and its validated parameter-box construction.
The present search does not establish priority. The formulation and
small-amplitude coefficient were derived directly in
[periodic_escape.md](../docs/periodic_escape.md). This is not a discovery of
gravitational heating, a new Kurth solution, or evidence of new cosmological
physics. No external correspondence or submission was initiated.

## Arbitrary forcing and the Tucana encounter test

- Santos-Santos, Navarro and McConnachie proposed an early Tucana–M33–M31 encounter. Bennet, Patel and collaborators measured isolated-dwarf proper motions and integrated orbits in a moving Local Group. The earlier near-rest question and the finding of no recent passage are established precedents. [Historical hypothesis](https://arxiv.org/html/2207.02229) · [HST analysis](https://arxiv.org/html/2509.11299v2)
- Banik et al. varied an imposed single effective velocity impulse to get NGC 3109 to large distance within a Hubble time. Banik and Zhao discussed the redshift suppression of past impulses and Tucana's velocity in a timing model. These are direct priority precedents for the broad minimum-kick question. [NGC 3109 minimum-kick calculation](https://academic.oup.com/mnras/article/503/4/6170/6169725) · [Local Group timing](https://arxiv.org/abs/1609.04377)
- Cosmic scale and time transformations and optimal impulse transfers have independent prior literature. [Martel and Shapiro](https://academic.oup.com/mnras/article/297/2/467/988380) · [NASA orbital transfer study](https://ntrs.nasa.gov/citations/20100024385)
- The paired FIRE-2 simulations, catalog and main-progenitor data are external. Main-branch distances at real snapshots supply independent passage labels. The new analysis compares these with the HST-based projection and reconstructs signed force residuals relative to a declared central field. [DR1](https://arxiv.org/abs/2202.06969) · [DR2](https://arxiv.org/abs/2508.06608) · [Paired volumes](https://doi.org/10.1093/mnras/stz1317) · [Romulus and Remus simulation](https://doi.org/10.1093/mnras/stz2507)

## Stellar clocks, force assignment and vector impulse minimization

- Albers et al. derived central and total-uncertainty intervals for isolated-dwarf stellar mass assembly. Bennet, Patel et al. compared these kinds of histories with Local Group orbits, including a ten-Gyr Cetus experiment. Our tests condition on their measured quantities and introduce an entry-time calculation, a growing-radius sensitivity and a held-out north-motion score. [Albers et al., Table 2](https://academic.oup.com/mnras/article/490/4/5538/5601386) · [Bennet, Patel et al.](https://arxiv.org/html/2509.11299v2)
- The FIREbox release gives AHF halo and host assignments, stellar masses, velocities and periodic coordinates at redshift zero. It permits a fully independent present-day environmental screen. The FIRE-2 release supplies the time-resolved particle masses used in the different paired-zoom test. The two products answer different questions. [Feldmann, FIREbox catalogue and data dictionary](https://zenodo.org/records/22214967) · [Wetzel et al., FIRE DR2](https://arxiv.org/abs/2508.06608)
- Banik et al. estimated a minimum energy injection for a proposed NGC 3109 passage. The use of a primer vector to search for more efficient impulses has a much longer history. The specific contribution here is an outward-rounded enclosure for arbitrary vector forces, free unmeasured transverse velocities and a finite aperture under a specified time-dependent background. A different numerically optimized orbit remains possible inside the reported cost interval. [Banik et al.](https://arxiv.org/abs/2105.04575) · [NASA, A Primer on the Primer](https://ntrs.nasa.gov/citations/19680027313)

### Time-dependent radial tides and the escape threshold

- Sereno and Jetzer derive effects of the cosmological acceleration term on local gravitational orbits. Planck supplies the reference late-time cosmological parameters used in the finite-epoch application. [Local orbit equations](https://arxiv.org/abs/astro-ph/0703121) · [Cosmological parameters](https://arxiv.org/abs/1807.06209)
- Gnedin, Hernquist and Ostriker calculate heating from specified extended perturbers. Martinez-Medina and colleagues study shocks and mass loss in live clusters. The sharp escape calculation fixes the host, then optimizes the absolute time integral of an imposed radial tidal gradient for one orbit. [Extended perturber calculation](https://arxiv.org/abs/astro-ph/9709161) · [Live-cluster experiments](https://arxiv.org/abs/2009.06643) · [Optimal forcing derivation](../docs/tidal_escape_threshold.md)
- Veras and colleagues analyze ejection under stellar mass loss, a related mechanism with an analytically solvable limit. The half-mass parabolic path is used to check the point-mass tidal optimum. [Mass-loss orbital dynamics](https://arxiv.org/abs/1107.1239)

### Ancient force timing and M33

- Makarov, Makarov, Kozyrev and Libeskind use satellite velocities to estimate enclosed masses within the region populated by tracers. Wu and colleagues extend the rotation-curve analysis to 167 kpc and explicitly examine sensitivity to assumed halo profile and velocity anisotropy. These measurements motivate testing an envelope of host forces while leaving its outer, historical mass ceiling conditional. [Satellite estimates](https://www.mdpi.com/2218-1997/11/5/144) · [M31 rotation curve](https://arxiv.org/abs/2609.25758)
- Breuval and collaborators measure the M33 Cepheid distance of 840 ± 11 kpc. Wu and collaborators report Gaia DR3 supergiant proper motions for both M31 and M33, and explore first infall over 6 Gyr. The 8–11 Gyr simultaneous triple-geometry test and the direct versus fully re-integrated source interventions extend that comparison under explicitly specified potentials. [HST Cepheids](https://arxiv.org/abs/2304.00037) · [Paired Gaia proper motions](https://arxiv.org/abs/2508.01127) · [Previous M33 orbit calculations](https://doi.org/10.1093/MNRAS/STW2616)
- FIRE-2 snapshots contain particle potentials and compound identifiers for collisionless stellar tracers. The team's GizmoAnalysis reader converts the potential by dividing by the scale factor. The physical change of a tracked stellar cohort can be checked even when local potential sampling lacks angular coverage. [First data release](https://arxiv.org/pdf/2202.06969) · [GizmoAnalysis 1.1](https://pypi.org/project/gizmo-analysis/1.1/) · [Thelma–Louise provenance and licence](https://astrosims.flatironinstitute.org/fire)
