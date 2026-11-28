# Can the Palomar 5 stream distinguish an early and a late escape window?

At the same model dispersion (2.5% of the local circular speed), impulse A predicts a quiet interval in windows 7–14 and first reopening at 15. The equal-energy impulse designed to reverse the dispersion dependence predicts 18–27 and 28. In the seven best-covered half-degree bins of Pal 5's trailing arm, the earlier template fits slightly better. Mock observations from the fitted later template produce at least this much apparent preference for the earlier one about 24% of the time. This is an observational test of two candidate histories at one dispersion. Measuring the dependence on dispersion would also require a comparison across independently characterized cluster states or populations. [Frozen simulation forecasts and verification](escape_reversal.md)

## Observations

| Published CDS table | Contents | Use here |
| --- | --- | --- |
| Ibata, Lewis & Martin (2016), J/ApJ/819/1, table 3 | 638,649 CFHT/MegaCam detections, sky positions, extinction-corrected g and r, errors, morphology, field and CCD | Count color-selected sources on and off the trailing arm. [Catalog](https://cdsarc.cds.unistra.fr/ftp/J/ApJ/819/1/) |
| Ibata et al. (2017), J/ApJ/842/120, table 2 | 154 giant candidates with positions, heliocentric line-of-sight velocities, velocity errors and candidate probabilities | Select 53 velocity-consistent outer tracers to locate the stream separately from the CFHT counts. [Catalog](https://cdsarc.cds.unistra.fr/ftp/J/ApJ/842/120/) |
| Price-Whelan et al. (2019), J/AJ/158/223, table 2 | 3,300 RR Lyrae candidates, Gaia DR2 proper motions and errors, Pan-STARRS1 distances and membership probabilities | Reproduce 27 unique candidates with Memb > 0.5 and Track = 1. Their positions, proper motions and distances are in the measurements archive. [Catalog](https://cdsarc.cds.unistra.fr/ftp/J/AJ/158/223/) · [Paper](https://arxiv.org/abs/1910.00595) |

The 27 are the authors' candidates recovered by applying their published selection. With the center adopted here, a 12-arcmin aperture gives the published split of ten core and seventeen tail candidates. Exactly 11 arcmin includes nine, with the tenth at 11.20 arcmin. The unweighted distance mean inside 12 arcmin is 20.70 kpc. We use the RR Lyrae stars as a separate observational cross-check and retain their kinematics for orbit modeling.

We committed the question, observable, comparison and injection test in `c544f90` after inspecting the catalog schemas and before measuring the counts or fitting the histories. The protocol left numerical cuts and nuisance ranges open. An exploratory coverage cut was revised before model comparison so that acceptance depends only on disjoint red reference stars. The spatial bump, held-out tests and circular-orbit mapping are supplementary checks. [Protocol](../../results/pal5_observations/protocol.json) · [Original file sizes and SHA-256 hashes](../../results/pal5_observations/sources.json)

## From star counts to a longitudinal profile

We rotate the sky about (229.018°, −0.124°) with the positive axis pointing 35° north of east. Outside the central 0.25°, an initial velocity cut within 24 km/s of −58 km/s and four iterations within 10 km/s of a fitted linear trend select 53 tracers. A quadratic through the origin fitted to angular medians in occupied one-degree bins has cross-track RMS 0.147° over −2.79° to +12.80°. The velocity trend is +0.535 km/s per degree and the median catalog velocity error is 1.69 km/s. Contamination and the velocity selection limit interpretation of this trend.

Both CFHT bands must have stellar morphology and reported magnitude errors below 0.10. A first cut at 19.5 < g₀ < 23.15 yields 217,957 rows. Removing 236 weaker duplicate detections within 0.65 arcsec across distinct fields or CCDs leaves 217,721. In the analysis magnitude range 20.45 ≤ g₀ < 23, we build a color locus from the inner 0.12° of the cluster. Sources within 0.065 mag of this locus supply the count B. Red sources with 0.90 < g₀−r₀ < 1.55 supply the coverage reference R.

We measure B/R on the stream (within 0.22° of the spectroscopic track) and subtract the mean B/R of the two flanks (0.48°–0.92° on each side). The reference population accounts approximately for the irregular survey footprint. Its uniformity relative to the contaminating population, comparable effective sampling of both flanks, and the counting error model are assumptions. The catalog contains field stars. Photometric excesses are statistical estimates of stream counts.

In each 0.5° bin from +1° to +12.5° we require at least 40 red sources in each of the three strips. Seven of the 23 bins pass. Moving the background strips to 0.35°–0.79° retains 17 bins and risks including more stream stars. All six source counts per bin, including rejected bins, and working error estimates from propagating Poisson counting variances are available. [Measurements](../../results/pal5_observations/measurements.json)

![CFHT sky footprint, spectroscopic candidates, RR Lyrae candidates and both extractions of the trailing-arm profile](../../figures/pal5_observations.png)

Gray points show red reference stars. The dotted curves bound the primary background strips. The lower panels show measured excesses with counting errors and fitted bin means. Blank regions lack bins passing the coverage criterion. Both panels use the same stars and provide correlated checks.

## Comparing the frozen predictions

The simulation counts successful first outward passages among 384 uniformly phased, deliberately near-threshold tracer launches per clock window. Translating these fractions into a stellar release rate assumes a uniform supply of that tracer population and represents the transit and subsequent spread by a common effective mapping. Real stars can arrive near threshold at other energies, remain nearby after becoming unbound, or return. No launch epoch, kick, population fraction or escape delay was measured for any Pal 5 star.

For the primary mapping, a star at along-stream angle s samples release window T−s/d. Both templates use the same grid of angular drifts (0.5–2° per reference period), epoch, and Gaussian blur (0.75, 1.5, 3 periods), integrated across each bin. We keep the footprint and 2.5 blur widths within the 28-window forecast. A nonnegative linear baseline supplies two fitted endpoint intensities. A fraction f of its release rate follows the normalized forecast, with f drawn from 0, 0.25, 0.5, 0.75 and 1. The smooth model is f = 0.

| Extraction | Bins | Smooth χ² | Earlier χ² | Later χ² | Earlier minus later |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary, 0.5° | 7 | 6.08 | 1.10 | 2.69 | −1.59 |
| Nearer background, same seven bins | 7 | 11.79 | 1.69 | 5.65 | −3.96 |
| Nearer background, full coverage | 17 | 46.32 | 18.11 | 35.09 | −16.98 |
| Nearer background, 1° bins from 1° to 12° | 11 | 48.23 | 9.88 | 36.62 | −26.75 |

In 1,200 counting simulations at the measured footprint we resample each strip's candidate and reference populations, holding analysis bins and weights fixed and refitting both templates over all nuisance parameters. Under the primary fitted smooth model, 140 draws reach or exceed the observed improvement of the best template over smooth, giving a finite-simulation p of 0.117. Under the fitted later model, the corresponding calibrated frequency for favoring the earlier model at least as strongly as observed is 0.244. Neither frequency gives a posterior model probability. Foreground systematics and uncertainty in the orbit are outside this calibration. [Fit parameters, mock calibration and sensitivity cuts](../../results/pal5_observations/clock_test.json)

With nearer flanks the profile departs strongly from the fitted linear baseline (zero of 1,200 smooth mocks match the improvement, add-one p = 0.00083). Keeping the original seven bins accounts for only part of the increased separation. As a prediction check we withheld each of three contiguous blocks from the 17 bins and summed squared standardized errors on the withheld bins. A generic spatial overdensity scores 103.71, the later template 124.12, the earlier one 132.02, and smooth 174.75. All show sizeable held-out residuals. A larger in-sample improvement measures structure in the projected counts. Assigning it to an impulse would require a model that predicts positions outside the fit.

## Sensitivity to the escape-to-sky mapping

As an additional test, the circular flat-rotation-curve Hill solution for escape at a radial Jacobi point with zero corotating velocity gives the angular displacement magnitude s = √2 θⱼ (u − sin u), with u = κt and the tangential tail projected in the sky plane. We equate the model's scalar tide to the radial Galactic tidal coefficient 2Ω² solely to set a clock. This yields u = [2π/√(0.4⁻³−4)] times the age measured in reference periods. Integrating the release rate over age before binning retains epicyclic crowding even for uniform release, a known origin of overdensities. [Küpper, Macleod & Heggie](https://arxiv.org/abs/0804.2476)

We try angular Jacobi radii of 9, 11 and 13 arcmin, independent sky scatter of 0.15°, 0.3° and 0.6°, and require at least 90% of every bin's steady-release exposure to lie inside the forecast. At 11 arcmin the mean drift is 0.478° per period. The earlier template is preferred in the seven primary bins by Δχ² = 5.08, 6.25 and 5.38 at the three respective radii. At 11 arcmin the later model chooses f = 0 in both the seven- and seventeen-bin extractions. The 9-arcmin model cannot cover the seventeen-bin extraction with the required overlap. Doubling the age quadrature from 60 to 120 steps per reference period changes each admissible best-fit χ² by less than 0.000012. These are comparisons under specified circular orbits and sky projections. The actual orbit and perturbation epoch are additional inputs. [Fits and permitted coverage](../../results/pal5_observations/epicyclic_test.json)

In one deliberately favorable injection all excess stars follow the later template, with imposed drift 0.8° per period, epoch 26 and blur 1.5 periods. With the primary sky footprint, the correct history wins 77.1% of trials when the mapping is refitted and 97.8% when those three parameters are supplied independently. These rates apply to that injection and noise model. They motivate fitting both arms' track, distance, proper motion and radial velocity to constrain the mapping *without fitting longitudinal density*, then comparing the two frozen predictions on independent density measurements. A physical calculation must also model which stars reach escape energies and when they enter the tails.

This comparison provides a reproducible observational feasibility result. It does not establish a dispersion reversal in Pal 5 or a cosmological cause. A publishable observational claim would need predictive advantage on independent sky data, credible foreground and survey completeness modeling, and discrimination from steady stripping, orbital crowding and external perturbations.

## Reproduce

From the repository root, with NumPy, SciPy and Matplotlib installed:

```sh
export OPENBLAS_NUM_THREADS=1
python3 scripts/pal5_catalogs.py --bundle
python3 scripts/measure_pal5_stream.py
python3 scripts/test_pal5_clock.py
python3 scripts/check_pal5_epicycles.py
python3 scripts/plot_pal5_observations.py
```

The first command retrieves or verifies the three tables and three accompanying CDS ReadMe files. It produces a local ZIP at `data/pal5_observations/raw/pal5_cds_bundle.zip` retaining native directory and file names and a checksum manifest. The measurement and comparison JSONs plus the figure are tracked in Git.

The [independent DECaLS transfer and Gaia traceback tests](escape_observational_followup.md) score these frozen shapes on new data.
