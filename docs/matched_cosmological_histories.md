# Can a temporary difference in expansion change a marginal orbit's fate?

Take the outward-moving member of the [original phase pair](report.md). Keep the mass, starting radius, radial speed and angular momentum fixed. Two model universes have identical pasts and identical expansion from 17.53 Gyr after launch onward. In the standard weak-field background the orbit stays bound. In one of the six prespecified alternatives it escapes. At the time the backgrounds rejoin, the object in the escaping example is already moving outward about 0.15 km/s faster for a central mass of one trillion solar masses. Its subsequent motion starts from this different state. No stellar impulse is applied. [Pre-run specification](../results/cosmological_history_pair/protocol.json)

![Temporary change in the cosmic scale factor and the two relativistic trajectories](../figures/cosmological_history_pair.png)

The top panel gives the percentage deviation in the scale factor from flat dust plus a cosmological constant. The lower panel uses the areal radius of the relativistic timelike geodesic at the trillion-solar-mass scale. The shaded time interval in the lower panel covers the entire imposed deviation. The orange curve ends when it crosses the monitoring radius of 2.23 Mpc. The panels use different time spans.

A follow-up tests a temporary change in **past** expansion against measured velocities in the Local Group and the Centaurus A/M83 complex. [Observed local flow and its sensitivity](observed_group_flow.md)

## Matching the start and finish

Use the earlier units R = (GM/HΛ²)^(1/3) and τ = HΛ Δt. For 0 < τ < 1 set log(aδ/a₀) = δ sin⁴(πτ) and take aδ = a₀ everywhere else. The scale factor and its first two derivatives agree at both joins. The Hubble rate in these units is h = d log(a)/dτ and the tidal coefficient is α = dh/dτ + h². For the case with δ = −0.003 the maximum differences in scale factor and expansion rate are about 0.300% and 1.19%, respectively. The maximum absolute tidal-coefficient change is 0.121 in units of HΛ². At the initial radius of 0.49 R the last change would give the same instantaneous acceleration magnitude as changing the central mass by 1.42%. The comparison of magnitudes at a single radius is not an equivalence of the forces along the orbit.

These histories prescribe the expansion kinematically. The standard flat dust-plus-Λ solution is used as the reference. The deformations would require a different stress-energy history if interpreted as homogeneous general-relativistic cosmologies. Every tested history remains expanding. The positive 0.003 control briefly has dh/dτ > 0. In the negative 0.003 flipping case h continues to fall throughout the modification. All histories agree at every time up to launch, so current or past observations cannot select among the imposed future continuations. A fixed spherical central mass, no neighbors and one near-threshold launch pair deliberately isolate the mechanism.

## What was tested

Initial x = r/R = 0.49, squared specific angular momentum J = 0.46 and radial velocity ±0.05 in model units. The weak-field equation is x″ = J/x³ − 1/x² + αx. At the join we carried both position and velocity into the existing dust-plus-Λ classifier with the *advanced* scale factor. Its sufficient criteria use either an inner state below the limiting outer barrier or outward motion beyond the shrinking saddle. Mathematical classification is conditional on this model. The ODE witnesses were evaluated by numerical refinement without interval arithmetic.

| Temporary δ | Weak-field initially inward | Weak-field initially outward | Initially outward GR orbit at one trillion solar masses |
| ---: | --- | --- | --- |
| −0.003 | Escapes | Escapes | Crosses 2R at τ = 10.555 |
| −0.001, −0.0003 | Escapes | Bound | Stays within 2R through τ = 12 |
| 0 | Escapes | Bound | Stays within 2R through τ = 12 |
| +0.0003, +0.001, +0.003 | Escapes | Bound | Stays within 2R through τ = 12 |

At τ = 1 the outward weak-field tracer has (x, v) = (0.5781611, 0.0941839) in the reference run and (0.5783575, 0.0966095) at δ = −0.003. With M = 10¹² solar masses these differences are about 219 pc and 0.151 km/s. The weak-field confinement criterion for the reference is first met at τ = 1.732; the outward escape criterion for the modified history at τ = 4.935. Finite GR integrations do not supply the all-future weak-field proof.

We integrated the [timelike McVittie equations](https://arxiv.org/abs/1408.0044) using both proper time with evolved time component and cosmic time with algebraic four-velocity normalization. Across 28 primary GR trajectories the maximum sampled difference in x is 6.3 × 10⁻⁹ R and the maximum normalization residual is 2.4 × 10⁻¹⁵. At 10¹⁵ solar masses the modified outward orbit reached only 1.963 R by the registered end at τ = 12. A separately labeled extension shows crossing at τ = 12.024. The lower-mass baseline's sampled maximum radius through τ = 12 was 0.6790 R. The two weak-field numerical settings agreed on all fourteen outcomes, with witness times differing by at most 1.4 × 10⁻⁹ in τ. [All histories, outputs and numerical checks](../results/cosmological_history_pair/comparison.json)

## What this adds

The original calculation already compared an evolving background with the tide frozen at its initial or final value. The new test forces the entire background to rejoin the reference after a finite interval. It exhibits an explicit orbital fate flip even after those endpoint differences have been removed. Time-dependent forces can change near-threshold outcomes in classical mechanics. The relativistic integrations check how the example carries over to a specified spacetime. The calculation does not establish new gravitational physics or an observable effect in a real galaxy. [Related early analysis of local motion in an expanding universe](https://arxiv.org/abs/1104.4458)

The cluster branch has a different driver. In published controlled simulations, a disk shock and a point-mass encounter can deposit the same total energy and eject different amounts of stellar mass. The broad claim that the manner of forcing matters has a direct precedent. Another published experiment varies the separation between two tidal shocks. The narrower candidate from our work is the reversal of both edges of a first-pass escape window under changes in equilibrium radial dispersion and in the radial shape of one equal-energy kick, with the timing forecast before nonlinear verification. Our targeted literature check did not establish historical priority for that combination. [Martínez-Medina et al.](https://academic.oup.com/mnras/article/516/1/1237/6659188) · [Webb et al.](https://arxiv.org/abs/1812.00014) · [Our first-pass experiment](first_pass/escape_reversal.md)

From the repository root:

```sh
PYTHONPATH=src python3 scripts/check_cosmological_history_pair.py
PYTHONPATH=src python3 scripts/plot_cosmological_history_pair.py
python3 -m pytest -q
```
