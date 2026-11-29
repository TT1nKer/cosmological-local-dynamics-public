# Two clocks for an ancient encounter

The stellar clock and orbit clock give different answers for Tucana and Cetus. In a four-galaxy Local Group with present MW and M31 masses of $1$ and $2\times10^{12}\,M_\odot$, none of 1,024 sampled Tucana orbits entered 300 kpc of either large galaxy during the 11 Gyr calculation. For Cetus under the same masses, **108–326 of 1,024** had entered that aperture at least as far back as its central stellar clock, depending on mass growth and M31 motion. Inside the evolving $R_{200c}$ the corresponding Cetus counts span **2–64**. These conditional comparisons distinguish two physically different encounter definitions. [Full model grid](../results/tucana_followup/quenching.json)

## What the stellar observations measure

Albers et al. published resolved-star ages for Local Group dwarfs from HST colour–magnitude diagrams. Their Table 2 gives $\log_{10}(t_{90}/{\rm yr})$ of 9.88 for Tucana and 9.95 for Cetus. Applying the table's total uncertainty endpoints in logarithmic age yields the following lookbacks. The endpoints are uncertainty estimates from the stellar analysis. We have not treated them as draws from a Gaussian age posterior. A limited HST field can also be affected by radial population gradients. [Albers et al. 2019, Table 2](https://academic.oup.com/mnras/article/490/4/5538/5601386)

| Galaxy | Central $t_{90}$ in Gyr | Total uncertainty interval in Gyr |
|---|---:|---:|
| Tucana | 7.59 | 5.62–8.32 |
| Cetus | 8.91 | 7.94–9.77 |

At $t_{90}$, the stars accounting for 90% of the fitted formed stellar mass already existed. A smaller later burst or continuing low-rate star formation can follow. An early encounter could have affected either gas loss or later star formation. The clock comparison dates the events without measuring ram pressure, remaining gas, or a delay between entry and gas loss.

Bennet, Patel et al. already compared stellar histories with orbital pericentres and discussed a possible ancient M31 encounter for Cetus. They found little support for a recent massive-host encounter for Tucana. Their estimates use virial pericentres, a different potential and a six-Gyr primary range. They explicitly describe the uncertainties of extrapolating a rigid halo model to ten Gyr. The incremental test here is forward-time *entry*, two alternative apertures, growth sensitivity and a prospective proper-motion test. [Bennet, Patel et al. 2025, §§IV.2 and IV.6](https://arxiv.org/html/2509.11299v2)

## How the orbital clock was counted

The tracer and the MW, M31, M33 and LMC start from the existing astrometric catalog. The two massive galaxies and two companions have moving, softened Plummer potentials; the tracer has negligible mass. Each of the 12 models per galaxy uses the same scrambled Sobol set of 1,024 independent-Gaussian input vectors, plus a nominal orbit tabulated separately. The three present MW/M31 mass pairs are $(0.8,1)$, $(1,2)$ and $(2,4)$ in units of $10^{12}\,M_\odot$. M31 uses each of two published proper-motion estimates. All runs include the homogeneous flat $\Lambda$CDM acceleration. The trajectories are scenario brackets and carry no probability weights across models. [Input measurements](../results/tucana_passage/measurements.json) · [M31 supergiant astrometry](https://doi.org/10.1051/0004-6361/202555477)

One mass history holds potentials fixed. The second takes $M(a)/M(1)=\exp[-0.70(1/a-1)]$ for all four bodies and rescales their softening lengths with their $R_{200c}$. This uses a standard mass-growth functional form and an illustrative coefficient. It does not reconstruct the assembly history of any individual halo. We examine a fixed 300 proper kpc aperture and $R_{200c}(a)=[G M(a)/(100H(a)^2)]^{1/3}$. The latter can be substantially smaller in the early Universe. [Mass-history parameterization](https://doi.org/10.1088/0004-637X/696/1/620) · [Orbit and crossing calculation](../scripts/check_dwarf_clocks.py)

Search for **entry in forward time**. During backward integration it appears as a transition from inside to outside. Where more than one visit occurs, retain the oldest. A draw still inside at 11 Gyr has an entry at least that old; its time is censored and is never assigned an exact age for the entry-time quantiles. When a draw stays outside throughout, its earlier, pre-window history remains unknown. A draw is called age-compatible when an entry or its lower limit is as old as the chosen stellar clock. The results include both host-specific counts and their union.

The static heavy-host Tucana tail merits further scrutiny. In a different set of 4,096 draws, **25** had an age-compatible entry into 300 kpc and **9** into $R_{200c}$, for the Santos M31 motion. Applying the growing-mass history reduced these to **2** and **0**. With the alternative distance and spectroscopy the static counts were **14** and **4**. Individual examples and near-threshold Cetus trajectories were also integrated with an independent adaptive DOP853 event finder. The largest difference from the leapfrog entry check was 0.00028 Gyr in the checked examples. [Independent draws and event checks](../results/tucana_followup/clock_stress.json)

## A falsifiable direction on the sky

The initial 4,096-draw result suggested that the few old Tucana entries concentrate toward more southerly proper motion. Before opening the next 8,192 draws, we committed the prediction that among at least 12 eligible orbits, 80% or more would have $\mu_\delta<-0.036$ mas/yr under the heavy static Santos model. **All 49 of 49 did.** Only 271 of all 8,192 inputs were on that side. With the alternate M31 motion, eight orbits were eligible and all eight were also on that side. This secondary check had no registered pass threshold. The HST result is $-0.0224\pm0.0074$ mas/yr. The threshold lies 1.84 quoted standard errors to its south. With the same measured central value, a total error below 0.00453 mas/yr would separate the two by three standard errors; this is a concrete precision target for an independent measurement. A more precise independent north–south measurement near today's central value would therefore put pressure on the rare old-encounter solutions in this model. The holdout used new draws from the same measurement and orbital model; it supplies no new telescope measurement. [Prediction committed before the holdout](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/fa5537b) · [Score](../results/tucana_followup/pm_score.json)

## Reproduction

~~~sh
PYTHONPATH=src python3 scripts/check_dwarf_clocks.py
PYTHONPATH=src python3 scripts/stress_dwarf_clocks.py
PYTHONPATH=src python3 scripts/score_dwarf_pm.py
~~~
