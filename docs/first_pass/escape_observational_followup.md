# Testing the late escape window against independent astronomical data

The late-window prediction improves on the early-window prediction under the registered squared-error score in a second survey of Palomar 5. A simple model of one spatial overdensity predicts the external profile better than either escape history. In a separate search for episodes of suppressed escape, the Gaia candidate histories of four nearby open clusters show no statistically resolved interior lull under the registered tests. This gives limited support to the late model's projected density shape. Its physical cause and its dependence on initial velocity dispersion remain open.

## Palomar 5 in a second survey

The two frozen predictions correspond to the same model dispersion. The earlier impulse closes the window at cycle 7 and reopens it at 15. The later impulse closes it at 18 and reopens it at 28. The first CFHT study favored the early template in its seven primary bins. We kept the earlier study's time-to-angle mapping, shapes, amplitudes at the two endpoints and the foreground selection fixed for this comparison. We also reconstructed its angular-overdensity competitor from the same seven CFHT bins and reproduced its archived χ². [CFHT comparison](pal5_observations.md) · [Dynamical predictions](escape_reversal.md)

Patrick, Koposov & Walker published an independent DECaLS measurement of the same stars' parent stream. Their data product is a fitted angular density profile with eleven spline nodes for the trailing arm. The authors' example evaluates a natural cubic spline of mean linear-density nodes. We used their rotation matrix and checked it against the 100 equatorial positions in their released track. We integrated the profile across each original CFHT angular bin using transformed edges. This accounts for the small difference in angle units between the two stream coordinate systems. The two surveys observe the same physical sky. Their instruments and photometric analyses differ. Qualitative reports of structure in DECaLS were known at registration. [Paper](https://arxiv.org/abs/2206.04241) · [Versioned FITS files and interpolation example](https://github.com/jmpatric-cmu/Uniform-Modelling-Thirteen-Streams/tree/27b9e2da077cb06af9d730c5efc6f292d3d6965d)

We used the seven original CFHT longitudes to calibrate one multiplicative scale for each shape against DECaLS. We scored the other sixteen half-degree bins from 1° to 12.5°. These locations had not been used to fit the primary CFHT shapes. Some had been measured in earlier secondary CFHT extractions. The tested observable, target, models, calibration and criterion were fixed before inspecting or scoring the numeric DECaLS release. [Protocol](../../results/escape_observation_followup/protocol.json)

| Transferred model | RMS error / mean held-out density | Held-out rank correlation |
| --- | ---: | ---: |
| Later escape window | 37.79% | 0.909 |
| Earlier escape window | 41.07% | 0.865 |
| Smooth release | 40.71% | 0.906 |
| Single spatial overdensity | **28.46%** | 0.882 |

The late template lowers the RMS error by 8.0% relative to the early one. Its lead survives replacing least-squares scaling with equal-total scaling, using the other team's sky track, or changing the interpolation to a shape-preserving cubic. Applying the original on-stream and two background strips to the external team's full Gaussian transverse model yields RMS errors of 41.32%, 46.07% and 27.98% for late, early and spatial overdensity. The CFHT observable used a red-star coverage reference. Matching the apertures still leaves the conversion between reference-star density and counts per degree uncertain.

In the authors' normalized units the mean density at their 3.09°, 7.21° and 12.35° nodes is 0.168, 0.037 and 0.057. The pronounced inner peak and partial outer recovery are features of their fitted sky profile. Under the registered score the late–early comparison is driven by large errors in the inner section. The late model is closer in five of sixteen scored bins. The early model has smaller total squared error in the middle and outer thirds and lower mean absolute error overall (0.0201 versus 0.0236). The overdensity model has the lowest mean absolute error too (0.0142). A spatial profile provides no individual stripping dates. Neighboring samples of a fitted spline are correlated and its release provides marginal node intervals without the full covariance. We attach no sixteen-bin significance level to the RMS ranking. [Profiles, node percentiles, individual predictions and scores](../../results/escape_observation_followup/pal5_external.json)

![External Palomar 5 profile and the Pleiades time-domain test](../../figures/escape_observation_followup.png)

## Reconstructed event times

Heyl et al. published 289 Pleiades candidate escapees in Gaia EDR3. The catalog time is the inferred lookback to closest approach, using a reconstructed line-of-sight velocity. It is a proxy for departure, with neither a measured energy-crossing time nor a published error per star. A finite survey volume removes older, faster-moving stars. Birth environment, contamination, and a 10-pc present-day separation criterion can all affect the apparent history. [Published catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJ/926/132) · [Original study](https://doi.org/10.3847/1538-4357/ac45fc)

For the 276 candidates in (0,100] Myr we used 5-Myr bins. For each possible run of one, two or three bins we compared its count M to the preceding and following runs of equal length, with counts L and R. The score was the smaller of (L−M)/√(L+M) and (R−M)/√(R+M), retained only for a dip on both sides. We took the maximum over locations and widths. We fitted a smooth log-quadratic distribution to the observed bin counts. In 50,000 multinomial samples with this distribution and the same total number of stars, we repeated the entire scan. This calibration tests departures from a smooth *observed candidate distribution*, which incorporates an approximate trend in detectability.

The strongest candidate dip spans **25–30 Myr**, with 24, 16 and 23 stars in the three consecutive 5-Myr intervals. A smooth catalog gives at least this large a maximum somewhere in the search in 69.5% of the mocks. Changing bin widths to 2.5 or 10 Myr gives scan p = 0.647 or 1.000. Omitting the most recent 10 Myr gives 0.671, and a log-quartic trend gives 0.657. The primary null's overall deviance is 24.99 (refitted bootstrap p = 0.120). Separating escape candidates at the median reconstructed relative speed of 1.315 km/s yields scan p = 0.184 and 0.638. Relative speed of an escaped star and the pre-event radial dispersion of its cluster are different physical quantities.

Vaher et al.'s DR3 traceback includes observed radial velocities. Of 568 Pleiades entries, 63 meet our registered cuts on their fugitive and present membership probabilities. Thirteen also appear in the Heyl catalog under these cuts, all within 100 Myr. Using their Heyl times gives a scan p of 0.647. The Vaher table supplies membership probabilities and source IDs, without per-star timestamps. Both studies use Gaia astrometry. [DR3 kinematic study](https://doi.org/10.1051/0004-6361/202346877) · [Pleiades counts, crossmatch and calibration](../../results/escape_observation_followup/pleiades.json)

For a sensitivity calculation we imposed a 10-Myr interruption at a chosen age of 45–55 Myr, holding the observed total fixed. With sharp times the test recovered a complete interruption in 5,000 of 5,000 trials and a 50% reduction in 20.2%. Spreading the missing signal with a 5-Myr Gaussian reduced those rates to 22.5% and 6.0%. This is conditional power at one age and an illustrative blurring scale. The published data do not determine the real dispersion in traceback times.

## Extension to all four additional Gaia clusters

After the preceding results we located the four original FITS catalogs in the ancillary materials of Heyl et al. (2021). We registered the common (0,40] Myr interval, cuts, statistic and five-cluster Holm correction before opening those tables. The authors' Boolean field identifies current members. For other candidates the signed time of closest approach is negative, so we use its negative as lookback time. The registered bins have their older endpoint included. [Ancillary catalogs and methods](https://arxiv.org/abs/2110.04296) · [Extension protocol](../../results/escape_observation_followup/multicluster_protocol.json)

| Target | Catalog rows | Dated candidates in (0,40] Myr | 5-Myr scan p | Vaher crossmatches in the window |
| --- | ---: | ---: | ---: | ---: |
| Alpha Persei | 1,336 | 508 | 0.301 | 32 |
| IC 2602 | 823 | 186 | 0.661 | 8 |
| NGC 2451 A | 575 | 145 | 1.000 | 9 |
| IC 2391 | 310 | unavailable | — | — |

The IC 2391 FITS file in the v1 archive contains 310 current members, all with missing closest-approach times. It cannot supply the planned test, even though the paper discusses escapees. We retained its place in the multiple-test correction with p = 1 for bookkeeping. All available primary scans have Holm-adjusted p = 1. At finer 2.5-Myr resolution the smallest secondary scan p is 0.082 for Alpha Persei. The three testable added clusters supply 839 dated candidates. Their 20–25, 25–30 and 30–35 Myr counts are 66/79/96 for Alpha Persei, 25/39/36 for IC 2602, and 35/26/21 for NGC 2451 A. A common present-day lookback interval does not imply a common perturbation epoch. [Per-cluster counts and scores](../../results/escape_observation_followup/multicluster.json)

The independent DECaLS result supports a limited statement about projected density under the specified loss function. The stronger registered criterion required the late template to outperform the spatial overdensity as well. The Gaia tests probe a weaker necessary signature of a sufficiently strong, temporally resolved interruption. Different clusters need not have received comparable kicks, and a finite first-pass tracer window need not stop the entire stellar escape rate. Testing a change of closure and reopening with dispersion requires an independently constrained impulse epoch and pre-event orbital populations. These data do not supply those measurements.

## Reproduction

Use Python, NumPy, SciPy, Astropy and Matplotlib. From the repository root run the following commands. The first retrieves and verifies thirteen original data or metadata files against the pinned manifest. Subsequent runs reuse the copies in `data/escape_observation_followup/raw/`.

```sh
export OPENBLAS_NUM_THREADS=1
python3 scripts/compare_pal5_external.py --download
python3 scripts/check_pleiades_escape_times.py
python3 scripts/check_other_cluster_times.py
python3 scripts/plot_escape_observation_followup.py
python3 -m pytest -q
```

The CFHT fits used here are bundled with the project. The independent model inputs are the Patrick et al. FITS supplement at revision `27b9e2d`, the native CDS tables for Heyl et al. and Vaher et al., and the unchanged four ancillary FITS files in the arXiv v1 source archive. [URLs, byte lengths, and SHA-256 hashes](../../results/escape_observation_followup/sources.json)
