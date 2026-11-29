# A fast counterpart and its third host in FIREbox

The independent FIREbox volume contains a dwarf that passes the registered Tucana-like distance and stellar-mass cuts and exceeds Tucana's nominal projected velocity. The catalogue assigns it to **a third halo**. Its position and speed would be misleading if one knew only its distances to the two selected large galaxies. The catalogue provides a present-day comparison in one simulated volume. [Public FIREbox catalogue and data dictionary, Feldmann](https://zenodo.org/records/22214967) · [Selection committed before opening halo rows](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/7afaf9e)

We searched 199,492 catalogue haloes in the periodic 22.1-Mpc box. Main halo masses span $0.5$–$3\times10^{12}\,M_\odot$ in the registered pair selection, with separations of 500–1,100 proper kpc. Five pairs qualified, including pairs that share a member. Only one passed the requirement that no third main halo more massive than the lighter member lie within 2 Mpc of the pair midpoint. The isolated pair is approaching at just 2.7 km/s. It is one structural analogue with substantially different pair kinematics from the Local Group. We used physical positions, wrapped displacements, catalogue peculiar velocities and one contribution from the Hubble flow. [Selection and units in source code](../scripts/check_firebox_tucana.py)

| Primary assignment and selection | Distance and mass matches | $B\geq134.4$ km/s | $B\geq181.65$ km/s |
|---|---:|---:|---:|
| Heavier primary, all pairs | 25 | 3 | 1 |
| Heavier primary, isolated pair | 6 | 0 | 0 |
| Heavier primary, all pairs, higher stellar-mass floor | 12 | 0 | 0 |
| Lighter primary, all pairs | 24 | 8 | 6 |
| Lighter primary, isolated pair | 5 | 0 | 0 |
| Lighter primary, all pairs, higher stellar-mass floor | 10 | 5 | 4 |

The primary stellar aperture is $0.1R_{\rm halo}$. The stellar-mass interval is $10^5$–$10^7\,M_\odot$. The higher floor of $6.26\times10^5\,M_\odot$ equals ten initial baryonic particle masses. For both assignments the dwarf is within 250 kpc of 855 kpc from the observer halo and 1,323 kpc from the primary. $B$ is the relative *velocity component along the observer-to-primary direction*. The 10-kpc alternative stellar aperture is reported separately in the machine-readable results. These counts are clustered by host and should not be converted into a Local Group probability. [Full counts and individual IDs](../results/tucana_followup/firebox.json)

With the heavier galaxy assigned to M31, the sole nominal-speed match is **halo 9661**. It lies 1,092 kpc from the primary and 1,093 kpc from the observer, close to the edges of the distance cuts. Its stellar mass is $1.51\times10^5\,M_\odot$, just 2.4 initial gas-particle masses. It is 404 kpc from catalogue host 3, whose virial radius is 507 kpc and mass is $7.15\times10^{12}\,M_\odot$. The projected 233.07 km/s consists of 26.87 km/s of host 3's motion relative to the primary plus 206.20 km/s of the dwarf's motion relative to host 3. This is an exact decomposition of the present velocity. It identifies a third host and an internal velocity component; reconstructing a past acceleration would require the history. The post-selection host-ID check uses the catalogue's AHF assignment. [Catalogue data](https://zenodo.org/records/22214967) · [Individual decomposition](../results/tucana_followup/firebox.json)

Swapping the two assigned galaxies gives six nominal-speed matches. All six belong to that same third halo in the primary stellar aperture. Thus one environment generates multiple apparent counterparts. In the list of 16 external bright groups used for the real local volume, the nearest centre to Tucana is NGC 253 at **3.14 Mpc** under the nominal distance estimates. This comparison covers the listed groups only. It provides no evidence for an analogous massive third host near the real Tucana today, and it cannot rule out past preprocessing by smaller galaxies. [Observed group catalogue and scope](../results/group_flow/neighbors.json) · [External-group distance comparison](../results/tucana_followup/firebox.json)

The registered FIREbox catalogue is limited to redshift zero. We used it to test two-host position/velocity matching and misidentification. The complementary time-dependent source test uses the separate FIRE-2 paired zooms. Our request to the published TNG50 API returned HTTP 403 without a data credential. The official prepared TNG50 host cutouts cover only ±400 comoving kpc per coordinate, so they do not supply a complete exterior source budget. [FIREbox release](https://zenodo.org/records/22214967) · [TNG50 MW/M31 samples](https://www.tng-project.org/data/milkyway%2Bandromeda/)

## Reproduction

The script verifies the released catalogue's MD5 and reads its header and unit conventions. Supply an existing path or a destination with an existing parent directory.

~~~sh
PYTHONPATH=src python3 scripts/check_firebox_tucana.py /tmp/FIREbox_z0_catalog.txt.gz
~~~
