# Following the matter along dwarf–host orbits

This test measures the pull of simulated matter on *both* the dwarf and the primary along their recorded cosmological trajectories. The first volume, Romeo–Juliet, supplied the hypothesis. The other two volumes have independent initial conditions. Their old halo paths had been opened previously, but their stellar assignments and particle-force results were unopened when the source forecast was committed. FIREbox provides a separate, redshift-zero sample selected from its entire halo catalogue. [Registered physical tests](../results/tucana_followup/protocol.json) · [Source forecast before opening the two particle samples](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/f7ef824) · [FIRE public release](https://flathub.flatironinstitute.org/fire)

## Positions, material and uncertainty

The zoom sample inherits the archived dark-halo preselection, including the $10^9$–$3\times10^{10}\,M_\odot$ peak halo mass and 1,500-kpc primary-distance cut. Within those lists we required stellar mass of $10^5$–$10^7\,M_\odot$ and distances within 250 kpc of 855 and 1,323 kpc respectively from the observer and primary. We separately retained previously known passages with a positive required scalar impulse as controls. The source forecast requires at least 1 Gyr at a separation of 1 Mpc or more. It puts no velocity cut on this *force* sample. Every object's measured velocity and past passage status are reported. Missing fast counterparts in this restricted zoom sample do not give a completeness limit for all luminous dwarfs.

For each volume, 23 published Rockstar catalogues and the present-day stellar catalogue placed each orbit in the physical coordinate frame. A translation matching many archived halo paths to catalogue objects identifies each primary. Every included dwarf is matched separately. The script checks present velocity, primary identity, cosmic scale factor, position and halo ID alignment before use. We read masses and coordinates from all eight GIZMO snapshot files per epoch and all five populated species at twelve epochs spaced by approximately 1 Gyr. Lookbacks reach 11.005 Gyr in Romeo–Juliet and 10.999 Gyr in the other two volumes. [Public FIRE-2 documentation](https://arxiv.org/abs/2508.06608) · [Position registration and catalogue hashes](../scripts/tucana_fire_geometry.py) · [Particle acquisition](../scripts/fetch_tucana_particles.py)

Every populated file/species is divided into as many as four strata of disk blocks. Two blocks are selected without replacement per stratum where available. Up to 512 particle rows are selected without replacement in each sampled block. Inverse inclusion weights account for different block lengths and species. Stored block membership, seeds and hashes make the sampling reproducible. The design uncertainty treats a disk block as the sampling unit and propagates cross-source covariance, since neighbouring particles can be spatially correlated. Integration weights propagate the independently sampled epoch uncertainties. These standard errors describe sampling; the alternative time spacing, aperture and force softening probe different errors.

The reference line of sight always points from the observer halo to the primary **at the present epoch**. Each particle contributes its projected acceleration on the dwarf minus its projected acceleration on the primary. The sign can change with epoch. Base force softening is 30 proper kpc; the aperture is a sphere of radius 5 proper Mpc centred between the two objects. We first excise the primary and dwarf virial spheres, then assign each remaining particle to exactly one of three masks.

- Inside the other large galaxy's virial sphere, called the companion.
- Inside the union of all other clean catalogue halo spheres above $10^{10}\,M_\odot$.
- Remaining matter in the force aperture, which includes smaller haloes, material outside adopted radii, and smooth matter. It has no unique interpretation as gravitationally unbound diffuse matter.

We store signed impulses for the portions of each orbit with separation at least 1 Mpc, interpolating the scalars between sampled epochs. An integral of signed force differs from the integral of its positive part in the Tucana lower-bound theorem. A similar numerical scale alone cannot demonstrate that a simulated object would meet the real Tucana requirement. We also repeat the calculation with 3- and 8-Mpc apertures, 60-kpc softening, and alternate epochs. [Particle sums and integration weights](../scripts/check_tucana_particles.py)

## An independent velocity check

The source partition sums to the unpartitioned external-particle estimate within roundoff. A directional finite difference of the softened potential checks its sign. A separate, more demanding comparison includes the primary sphere's pull on the dwarf and the dwarf sphere's pull on the primary. Each sphere's force on its own centre is dropped in the baseline. For a proper finite-volume sum the cosmological correction is $\Omega_\Lambda H_0^2\,\mathbf r$: the uniform-matter part of the direct Newtonian sum already supplies the matter term in $\ddot a/a$. This correction is equivalent to subtracting the unsoftened homogeneous density and adding the background tide; finite-volume, softening and missing periodic tides remain approximations. We record the uniform-matter term separately. Coordinates, physical relative halo velocities and the catalogue monopole approximation give independent comparisons.

An exact smooth centre-of-mass self-force cancellation does not automatically apply to a catalogue density peak. Two additional diagnostics include interior matter outside 50 or 100 kpc when computing the acceleration of its own centre. Differentiating the densely stored positions with two local polynomial widths also checks the change in catalogued velocity. These tests expose how the assigned centre and the finite source budget affect absolute force accounting. Our source ranking concerns the external masks as defined. [Kinematic checks and forecast scoring](../scripts/score_tucana_sources.py)

## The registered forecast failed

In Romeo–Juliet the companion contributed the largest absolute signed impulse on all five distance- and stellar-mass-selected paths. Its signed contribution ranges from +50.7 to +164.8 km/s. The held-out forecast required the companion to be positive and exceed the absolute contribution of *each* other mask in at least three of four eligible paths. Only **two of four** did. None of the four separates every required contrast by a full propagated sampling standard error in favour of the companion. The comparison used 5,401,293 sampled particle rows across 36 epochs in three volumes. Each row here refers to one sampled mass and position at an epoch. These are not counts of distinct particles over cosmic history. [Forecast](../results/tucana_followup/source_prediction.json) · [Individual scores, contrasts and kinematic checks](../results/tucana_followup/source_score.json)

| Independent volume and track | Exterior time (Gyr) | Companion (km/s) | Other halo spheres (km/s) | Outside mapped haloes (km/s) |
|---|---:|---:|---:|---:|
| Romulus–Remus 7 | 9.05 | +42.6 ± 3.9 | +27.8 ± 12.6 | +63.4 ± 42.7 |
| Romulus–Remus 21 | 7.76 | +36.7 ± 3.5 | −16.5 ± 16.7 | −21.2 ± 32.8 |
| Romulus–Remus 22 | 8.15 | +33.6 ± 3.1 | −8.9 ± 9.3 | −20.4 ± 20.5 |
| Thelma–Louise 84 | 11.00 | +92.8 ± 6.6 | +54.3 ± 8.3 | +184.7 ± 56.5 |

Errors in the table measure probability-sampling uncertainty at the original time spacing. They omit uncertainty from timing, halo boundaries, catalogue centering and forces beyond the aperture. Removing alternate epochs changes the score to three of four. The original score remains two. The four objects' present projected speeds range from −66.5 to +80.3 km/s, below Tucana's threshold. These external forces are measured on comparative trajectories. The analysis has not found a luminous, fast, historical-passage replica of Tucana.

The independent velocity check also shows why the external force ranking cannot account for an exact history. For the five selected Romeo–Juliet trajectories the baseline particle sum underestimates the half-Gyr catalogue velocity change by 37–64 km/s (rounded). The position derivatives of the densely sampled orbits give broadly similar changes to the catalogue velocities. Adding the host's own matter outside 50 or 100 kpc modifies the result substantially and introduces large sampling errors. In Romulus–Remus the full-box sampled total mass across epochs ranges from 0.68 to 1.47 times the cosmological box mass. Rare coarse particles make the whole-box mass estimator noisy. The force integral has its own block-level uncertainty, so this global mass range is not an error bar for the local force. The signed residual cannot uniquely identify additional diffuse matter.

## Finer time sampling of both independent volumes

The supplemental protocol was committed after the primary score and before opening the intermediate particle epochs. We added **3,233,309 rows in 22 new snapshots**. The full study now includes 8,634,602 sampled particle rows at 58 volume–epochs. Every one of the original epoch force estimates is reused exactly. On the 23-epoch grids the companion ranks first in three of the four paths. Romulus–Remus 7 changed sides by a small margin that is sensitive to the aperture. The held-out test specified on the original grid remains a failure. [Supplemental protocol](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/92fb0d3) · [Refined measurements](../results/tucana_followup/cadence_score.json)

For Thelma–Louise 84 the base setting gives **+321.0 ± 45.8 km/s** from outside the mapped halo spheres versus **+84.9 ± 4.5 km/s** from the companion. The difference is **236.1 ± 46.2 km/s**, incorporating their sampling covariance. Across all four registered spatial settings the difference is +198 to +253 km/s, greater than two sampling standard errors in every setting. The absolute contrast changed by 144.2 ± 46.1 km/s on adding the intervening epochs. The denser grid samples new force structure and gives no basis to declare the time integral converged. This galaxy is slower than Tucana and its exterior interval lasts the entire sampled history. [Signed impulses, time dependence and sampling errors](../results/tucana_followup/cadence_score.json)

The dynamical limitation is measurable. For this same path, the reconstructed total physical impulse is **414 ± 46 km/s** and the independently catalogued velocity change is **265.5 km/s**. Position derivatives give 270–272 km/s. The 149-km/s discrepancy exceeds the particle-sampling error. The remaining-matter measurement is a result about the specified mass mask and field estimator. It does not close the orbit's acceleration budget or identify the cause of real Tucana's motion. All global particle counts, species and cosmological units were checked against the official snapshot headers. The archive includes the separate checksums for both time grids.

A separate post-hoc sum split the outside-halo term by particle species and distance to the nearer of the dwarf and primary. It reproduces both the original total and its block-level sampling error. High-resolution dark matter supplies +277.6 ± 38.8 km/s, gas +33.6 ± 6.1 km/s, and the two coarse dark-matter species together +9.6 ± 23.6 km/s. Material within 1 proper Mpc of one of the centres supplies +264.6 km/s of the signed outside-halo estimate. This locates most of the estimated effect in well-resolved matter near the system. It does not classify that matter as unbound or explain the discrepancy with the tracked velocity. [Species and radial shells](../results/tucana_followup/thelma_resolution.json)

## Reproduction

The source downloads require h5py and requests; NumPy and SciPy suffice for most calculations on the extracts. The cached probability samples have checksums in each volume's sampling manifest. Supply one cache directory per volume.

~~~sh
for pair in RomeoJuliet RomulusRemus ThelmaLouise
do
    cache="/tmp/fire-tucana-$pair"
    PYTHONPATH=src python3 scripts/tucana_fire_geometry.py "$cache" --pair "$pair"
    PYTHONPATH=src python3 scripts/fetch_tucana_particles.py "$cache" --pair "$pair" --headers-only
    PYTHONPATH=src python3 scripts/fetch_tucana_particles.py "$cache" --pair "$pair"
    PYTHONPATH=src python3 scripts/check_tucana_particles.py "$cache" --pair "$pair"
done
PYTHONPATH=src python3 scripts/score_tucana_sources.py
for pair in RomulusRemus ThelmaLouise
do
    cache="/tmp/fire-tucana-$pair"
    PYTHONPATH=src python3 scripts/fetch_tucana_particles.py "$cache" --pair "$pair" --stride 1 --headers-only
    PYTHONPATH=src python3 scripts/fetch_tucana_particles.py "$cache" --pair "$pair" --stride 1
    PYTHONPATH=src python3 scripts/check_tucana_particles.py "$cache" --pair "$pair" --half-gyr
done
PYTHONPATH=src python3 scripts/check_tucana_source_cadence.py
PYTHONPATH=src python3 scripts/check_thelma_force_resolution.py /tmp/fire-tucana-ThelmaLouise
~~~
