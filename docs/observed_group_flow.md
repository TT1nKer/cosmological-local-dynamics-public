# Can nearby galaxies reveal a temporary change in past expansion?

**The observed local flow does not resolve the tested history.** Today's predicted velocity for a galaxy at a measured position changes when its past expansion history changes. On the 32 Local Group sightlines, the change is only 0.033–0.035 km/s RMS in a three-dimensional calculation with three massive neighbors. Adding those neighbors to the same reference universe changes the predicted velocities by about 24 km/s. The intrinsic scatter fitted to the velocity data is 32.4 km/s. The second group, Centaurus A/M83, also shows a large gap between the predicted change and the precision with which we can reconstruct radial motion. [Protocol registered before fitting](../results/group_flow/protocol.json) · [Three-dimensional numerical results](../results/group_flow/environment_3d.json) · [Centaurus A results](../results/group_flow/cena_check.json)

![Observed projected velocities and the modeled effect of each cause in the same directions](../figures/observed_group_flow.png)

Blue points show actual line-of-sight velocities transformed using the fitted solar motion. Orange dashes give the fitted reference predictions projected on those same sightlines. Horizontal error bars propagate the distance uncertainties. Vertical bars show spectroscopic errors. On the right the pulse and neighbor rows come from the independent three-dimensional run with a Local Group central mass of one trillion solar masses. The other two rows show the measurement errors and the fitted scatter. The velocity axis on the right is logarithmic.

A follow-up selects individual galaxies close to escape and checks their possible fates against the measured phase-space coordinates. [Andromeda XVIII and Aquarius](observed_escape_edge.md)

## What is observed

- **Local Group.** All 33 field galaxies from Peñarrubia et al. Table 2 are retained, spanning 0.79–2.97 Mpc from the adopted group center. M31 fixes the direction of the barycenter. HIZSS 3 A and B share coordinates and a distance, so the main fit uses their mean velocity once and includes half their velocity difference in its error budget. This gives 32 lines of sight. The catalog includes the heliocentric distance and its uncertainty, Galactic coordinates, the heliocentric line-of-sight velocity and its uncertainty. The median spectroscopic error is 2.0 km/s. Galaxy positions and velocities at earlier times and the two sky-plane velocity components are unknown. Row values, source checksums, the handling of WLM at the rounded boundary and a discrepancy in the source's printed neighbor separations are recorded with the data. Geometry for the fit is calculated from coordinates. [Original measurements](https://arxiv.org/abs/1405.0306) · [Extracted rows](../results/group_flow/galaxies.json)
- **External gravity.** We construct a differential acceleration field from the 14 external massive groups with masses in Kashibadze & Karachentsev Table 6. Each catalog mass is assigned to its center. An alternative splits the Cen A/M83 and Maffei/IC 342 complexes and incorporates a revised Maffei distance. Survey mass estimates, assignments within shared complexes and source distances carry uncertainty. The catalog omits diffuse dark matter, voids and some other massive galaxies. The three-dimensional check uses individual suite masses for IC 342, M81 and Cen A from Karachentsev & Kudrya Table 1, column 6. [Group catalog](https://doi.org/10.1051/0004-6361/201731645) · [Individual suite masses](https://doi.org/10.1088/0004-6256/148/3/50) · [Catalog and geometry checks](../results/group_flow/neighbors.json)
- **Second group.** We take all 12 field objects assigned to Cen A in the same paper's Table 7. They share no tracers with the main sample. Measured sky coordinates, distances, radial velocities and errors were cross-matched to the Updated Nearby Galaxy Catalog, with two distance entries supplied by Cosmicflows-3. The two published conversions from line-of-sight speed to group-centric radial speed use different transverse-motion assumptions applied to the same measurements. All 12 viewing angles are 12–45° under the paper's convention, giving one-sided coverage. Nearby groups can share environmental structure and distance calibration. [Individual measurements and provenance](../results/group_flow/other_group.json) · [Updated Nearby Galaxy Catalog](https://doi.org/10.1088/0004-6256/145/4/101) · [Cosmicflows-3](https://doi.org/10.3847/0004-6256/152/2/50)

## The physical comparison

The earlier experiment held one marginal orbit's initial state fixed and changed **future** expansion. Two near-identical trajectories eventually lay on opposite sides of an escape boundary. For real galaxies we know their current positions. Here each history must put each tracer at its observed location today. We vary its initially comoving position to achieve that, then compare its predicted velocity with what was measured. This is a different question from predicting the eventual fate of a tracer launched in a chosen state. [Earlier experiment](matched_cosmological_histories.md)

Let the reference be flat matter plus a cosmological constant with Ωₘ = 0.3 and H₀ = 70 km/s/Mpc. Between reference scale factors 0.3 and 0.9 set log(aδ/aᵣ) = δ sin⁴(πu), where u runs linearly from zero to one in cosmic time. The two histories agree before and after this interval, including their present age, expansion rate and acceleration. The peak fractional change in **scale factor** for δ = +0.003 is exp(0.003) − 1 ≈ 0.3005%. Its effect is an accumulated orbital response. This experiment prescribes the background kinematically. A cosmology in which matter assembly and positions also respond to the change would need an additional structure-formation model.

Let s = H₀t, q be the comoving position in Mpc and P = aδ² dq/ds. Starting cold at reference a = 0.1, the model propagates

```text
dq/ds = P / aδ²
dP/ds = (G/H₀²) (aᵣᵖ/aδ) F(q)
```

F is the inverse-square vector sum weighted by present **excess masses** relative to the homogeneous background, with the acceleration at the group center subtracted for each external source. With a = 1 today, the model velocity relative to the group is H₀(q + P). Mass growth is M(t) = M₀ aᵣ(t)ᵖ at the same physical time in both histories (p = 1 for the primary fit). We treat catalog group masses as proxies for these excess masses. Source positions stay fixed in comoving coordinates. Conversion to the actual observable projects onto the sightline **from Earth** and subtracts the fitted motion of the observer. Comparing raw line-of-sight velocities to an unprojected spherical law would use the wrong observable.

The weak-force limit gives an intuitive degeneracy. A force-free comoving galaxy arrives with v = H₀q in either history. To first order in gravity its peculiar velocity acquires the factor K = ∫(aᵣᵖ/aδ) ds multiplying the same present spatial force pattern. Changing that factor rescales the inferred masses. A free initial peculiar velocity introduces an additional contribution. Nonlinear orbits retain more information and a tidal field has angular structure, so we evaluated those possibilities explicitly. [Independent radial solver and weak-force check](../results/group_flow/orbit_audit.json)

## Tests against the measurements

We integrate over each published distance error using 15-point Gaussian quadrature, a locally flat positive-distance prior and a Gaussian likelihood for velocity with its stated error plus a common fitted scatter in quadrature. Mass, three components of the observer's velocity, scatter and a common nonnegative multiplier for the neighbor field are optimized. The MW–M31 midpoint is the primary center. Distance calibration, associations between tracers and environmental motions can generate correlated residuals beyond this working likelihood.

| Reference-history model | Fitted mass (10¹² solar masses) | Fitted scatter (km/s) | Sky holdout RMS (km/s) |
| --- | ---: | ---: | ---: |
| Central mass | 1.98 | 32.4 | 39.6 |
| Central mass and 14-group template | 1.98 | 32.4 | 39.8 |
| Central mass and five free tidal shear coefficients | 2.19 | 31.1 | 62.6 |

Each holdout omits one of four fixed sky regions (7, 9, 4, 12 directions) and refits to the others. For the primary model the held-out RMS is 39.7924 km/s at zero amplitude, 39.7918 at −0.003 and 39.7930 at +0.003. Even the direction of the tiny in-sample preference reverses on held-out sky regions. The fitted catalog multiplier reaches its lower boundary of zero. Allowing a signed scale gives −0.002. Fixing it at the nominal value 1 worsens −2 log likelihood by 5.86 after refitting. This sample does not favor the specific linear pattern predicted by fixed comoving point masses. A free shear reduces the in-sample scatter but predicts held-out regions poorly. These checks leave room for moving sources, diffuse matter, and other configurations. [All fits and held-out predictions](../results/group_flow/fits.json)

At δ = +0.003 the primary best-fit deviance changes by −0.00112 relative to the reference. At +0.03 it changes by −0.0111. Allowing an extra isotropic velocity gradient reverses the sign. Varying H₀, mass assembly, initial velocities, the barycenter, HIZSS treatment, integration over distance and the neighbor catalog yields the same empirical outcome. Under the fitted primary model the fixed-parameter RMS response at +0.003 is 0.0101 km/s. Adjusting nuisance parameters to match the reference mean field leaves 0.00432 km/s. Across these 32 sightlines the ideal classification bound with baseline fitted scatter is 50.035% for fixed parameters, or 50.015% for the closest alternative mean field. There were 12,000 simulated catalogs per comparison using the actual sky directions and errors. Their binomial sampling error is roughly 0.46 percentage points; the analytic Gaussian comparison resolves the small differences more precisely.

## Does a nonlinear environmental model reveal a hidden signal?

We solved non-colliding three-dimensional trajectories with the gravitational fields of M81, IC 342 and Cen A acting throughout the orbit. Each orbit had to end at the same measured position in both histories. The independently integrated central-only speeds also reproduced a separate radial shooting code. [Trajectory table, controls and assumptions](../results/group_flow/environment_3d.json)

| Local Group excess mass | Add three neighbors at fixed history, RMS | Change past history by +0.003 with those neighbors, RMS | Largest absolute history response |
| --- | ---: | ---: | ---: |
| 1 × 10¹² solar masses | 24.69 km/s | 0.03346 km/s | 0.05823 km/s |
| 4 × 10¹² solar masses | 23.50 km/s | 0.03522 km/s | 0.05851 km/s |

All 32 directions yielded solutions on the tested orbit branch. Refining the integrator changed the history response by less than 2.1 × 10⁻⁸ km/s. Replacing the full neighboring forces by the first-order approximation changes absolute predicted speeds by about 6 km/s RMS. That modeling error is already much larger than the history signal. The models are evaluated at a common time; a sub-0.1 km/s measurement program would also require past-light-cone predictions, observer corrections and evolving group potentials.

For two equally likely candidate histories, an ideal observer who knows every position, mass, direction and velocity prediction picks correctly with probability Φ(d/2), where d is the model velocity difference weighted by the inverse noise covariance. In this three-dimensional check, using only the stated instrumental errors and perfectly known shared HIZSS systemic motion gives **56.2–56.3%** for baseline versus +0.003. Including independent residual scatter of 32.4125 km/s estimated from the real sample gives **50.12%** for either mass. These percentages describe repeated choices between two specified models with known parameters. They do not give the posterior probability that either expansion history occurred.

## How much does the choice of pulse shape matter?

After the registered tests we generalized the radial calculation to any smooth perturbation h(s) of log(a), with |h| ≤ 0.003 over the same interval and matching endpoints. Let (u,v) denote the derivatives of a reference shell’s position q and momentum P with respect to its initial position, with (u,v) initially (1,0). The perturbed shell has zero initial momentum change and zero terminal position change. The fixed-endpoint variation gives

```text
Δv_los = ∫ W(s) h(s) ds + terms of second and higher order
W(s) = H₀ (n·q̂) [u μ/q² + 2vP/aᵣ²] / u(today),     μ = G M₀/H₀².
```

This follows by differentiating u ΔP − v Δq. The homogeneous evolution cancels. At the two ends the expression is zero and u(today) ΔP(today), respectively. Thus 0.003 ∫ |W| ds bounds the absolute **linear** response of each sightline. At the measured distances and fitted mass, the RMS of those bounds is **0.02695 km/s**, and the largest bound for any individual tracer is 0.03239 km/s. Each sightline can choose its own most favorable time dependence in this bound, making it conservative for one shared history. Only two kernels change sign in the time window. A positive pulse gives 0.01012 km/s RMS and a separately checked pulse that changes sign gives 0.000526 km/s. Independent finite-amplitude trajectories at +0.003 agreed with the linear predictions to within 0.000022 km/s for those two shapes. The envelope applies to the cold radial model at fixed mass, to linear order. The three-dimensional test above evaluates the registered pulse directly. [Derivation, per-sightline envelopes and nonlinear checks](../results/group_flow/time_kernel.json)

## The same test outside the Local Group

At the 12 published Cen A group-centric distances (1.28–3.50 Mpc), changing from the minor-attractor to major-attractor velocity conversion shifts the inferred radial speed by a median absolute **15.5 km/s** (RMS 18.65). Modeling the system as a central excess mass of 7.76 × 10¹² solar masses gives a **0.0162 km/s** RMS radial response to δ = +0.003, or 0.164 km/s to +0.03. Across 2.6–12 × 10¹² solar masses the +0.003 responses are 0.0119–0.0174 km/s. A separate forward projection along the measured heliocentric lines of sight about the Cen A/M83 midpoint gives 0.0133 km/s at the nominal mass. The 15.5 km/s comparison describes a choice in reconstructing radial velocity; it is not an independent measurement error to add to the forward fit. These data have little leverage on the pulse even with the full orbital model specified. [Per-object values and sensitivity checks](../results/group_flow/cena_check.json) · [Independent estimates of the group's mass scale](https://doi.org/10.1051/0004-6361/202556283)

We also extracted the newer Faucher et al. TRGB catalog (distances from the tip of the red giant branch). Its two Hubble-flow selections contain 51 rows in union. ESO269-037 occurs twice with the same velocity and positions about ten arcseconds apart. Keeping the entry with smaller errors leaves 50 distinct galaxies: 46 in the minor-attractor selection, 45 in the major-attractor selection and 41 in both. Within two arcminutes, 12 of the 50 match the 2018 Cen A tracers and seven match Local Group sightlines. We report results for these partly overlapping selections separately. For each of the two published choices of group center and the two adopted masses (2.6 and 7.3 trillion solar masses), we predict the velocity along the observed sightline. Across the 50 galaxies the +0.003 response is **0.0074–0.0113 km/s RMS**, versus a median measured velocity error of **3 km/s** and a median distance uncertainty equivalent to **11–13 km/s**. At ten times the pulse amplitude (+0.03) the shift is still only 0.074–0.113 km/s. This supplements the earlier 12-object reconstruction with a larger observed field. The authors used kinematics in selecting their tracers. We hold their selection fixed here. [Full extracted sample, duplicate and four model calculations](../results/group_flow/cena_trgb.json) · [Faucher et al., Appendix A](https://arxiv.org/abs/2510.09190)

## What can already be attributed to gravity?

A separate analysis by Wempe et al. constrained cosmological simulations using the motions of the Milky Way, M31 and nearby galaxies. It inferred a flattened external mass distribution. At the same tracer positions, replacing the observed velocities with predictions from a spherical mass distribution removed the inferred sheet from their posterior mean. This is evidence that the velocities carry information about the surrounding mass distribution **within their adopted ΛCDM model and priors**. They held the cosmological model fixed. An earlier local-flow analysis by Peñarrubia et al. had already reported weak sensitivity to the cosmological constant and the time dependence of the group potential. General insensitivity of the local flow to cosmology has prior art. [Wempe et al., including their spherical control](https://arxiv.org/html/2601.17125v1#S4) · [Peñarrubia et al.](https://arxiv.org/abs/1405.0306)

We checked the 31 tracer positions released by Wempe et al. Directly from the Milky Way, 26 lie within 30° of the supergalactic plane. From the MW–M31 midpoint all lie within 45°. The direction with the poorest coverage lies within 1.9° of the strongest compression axis predicted by the 14-group point-mass field. The alignment is descriptive, with shared large-scale structure and overlapping catalogs. It helps explain why new off-plane velocities could constrain the local field. At larger distances a Hubble Space Telescope study reported line-of-sight peculiar velocities of −114 and −66 km/s for two galaxies in the Local Void direction, relative to its adopted local flow. Such observations test environmental flow models. They do not specifically select the temporary expansion history studied here. [Sky geometry](../results/group_flow/neighbors.json) · [Rizzi et al.](https://doi.org/10.3847/1538-4357/835/1/78)

The specific addition here is a measured-sample sensitivity calculation for a background that rejoins the reference, including actual sightlines, nearby masses and a second group. We find no observational detection of orbital memory from that transient. Its predicted signal survives in the equations but is too small for this test. To investigate the environment, velocities of objects above and below the local sheet constrain directions currently undersampled. To constrain a time-varying expansion law, independent observations at multiple cosmic epochs would add information missing from today's group velocity snapshot.

## Reproduction

Run from the repository root with Python, NumPy, SciPy and Matplotlib. The main Local Group fit, radial and 3D checks, 2018 Cen A analysis and figure use the committed JSON catalogs. The first two commands verify or rebuild those catalogs from the original sources. The separate 2026 TRGB check reads its cached source archive or retrieves it on the first run. The extraction code verifies source hashes or selected catalog fields.

```sh
python3 scripts/read_group_flow_catalog.py --fetch --check
python3 scripts/local_group_neighbors.py
python3 scripts/verify_group_orbit_response.py
OPENBLAS_NUM_THREADS=1 python3 scripts/fit_observed_group_flow.py
python3 scripts/check_group_flow_3d.py
python3 scripts/check_group_history_kernel.py
python3 scripts/check_cena_group_history.py
python3 scripts/check_cena_trgb.py --check
python3 scripts/plot_observed_group_flow.py
python3 -m pytest -q
```
