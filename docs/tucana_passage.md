# Could Tucana have passed close to Andromeda?

**杜鹃座矮星系今天相对仙女座运动得有多快？** 把两者的速度投到地球望向仙女座的同一方向，哈勃自行和光谱给出 **182 公里/秒**的速度差。这只是一个方向上的差，已经足以排除“杜鹃座如今几乎停在仙女座身边”这一预测。按公布的误差彼此独立计算，单侧 95% 下限为 **134 公里/秒**。即使允许各项误差任意相关，主测量也给出保守下限 **59 公里/秒**。这一步用不到太阳绕银河系运动的速度，也用不到仙女座在天空中横移的速度。[观测与误差结果](../results/tucana_passage/bounds.json)

**它以前能从仙女座附近飞到今天的位置吗？** 我们让轨道朝任意方向，允许杜鹃座今天仍在往外飞，也允许它已经折返。采用 2023 年提出这种起源时使用的两种球形暗物质晕，在 110 亿年内飞出距仙女座中心 30 万秒差距（约 98 万光年）的范围并符合今天的观测，在四套预先指定的测量组合下都过不了检验。在引力更复杂的模拟里，回推过去 60 亿年，杜鹃座离仙女座最近的样本仍有约 252 万光年，靠近银河系的轨道则有少数。更早的多星系相互作用，以及杜鹃座停止形成新恒星的原因，仍待解释。[原有预测](https://arxiv.org/html/2207.02229#S3.SS3) · [两种暗物质晕](../results/tucana_passage/extended_halo.json) · [多星系积分](../results/tucana_passage/moving_hosts.json)

![Hubble's sky motion for Tucana compared with comotion, and the minimum central mass for a passage within three possible time windows](../figures/tucana_passage.png)

The left panel shows one sky component, positive toward M31, with the central 68% error range under independent measurement errors. The right panel gives the smallest *enclosed-mass ceiling along the flight* compatible with the central data and an outward crossing of 300 kpc within the indicated lookback time. Either current direction of radial travel is allowed. The dashed line is the registered comparison mass of four trillion solar masses. The horizontal masses on this panel are orbital requirements, independent of any mass measurement of M31. [Numerical mass brackets and example orbits](../results/tucana_passage/return_envelope.json)

## The historical prediction and the data

In 2023, Santos-Santos, Navarro and McConnachie proposed that M33 could have helped eject Tucana from the M31 system about 11 Gyr ago. A distant dwarf on their nearly radial orbit would be moving very slowly at its farthest point today. Before Tucana's proper motion was measured, they predicted east and north motions of $(+20.6,-75.4)$ microarcseconds per year. In 2025, Bennet, Patel and colleagues measured $(+13.5,-22.4)$ with Hubble, with an uncertainty of 7.4 in each component. Their four-host integrations already favored no recent close passage for Tucana. They used fixed primary masses and discussed the limitations of extrapolating back through the assembly of the galaxies. Our calculation asks which part of that inference survives without knowing M31's transverse motion, across a class of central forces, and when the host masses vary. [Pre-HST forecast, Table 1 and §3.3](https://arxiv.org/html/2207.02229#S3.SS3) · [HST Tables 2–6 and §IV.6](https://arxiv.org/html/2509.11299v2#S4.SS6)

The primary observables are the HST paper's heliocentric distance $855\pm36$ kpc, its adopted spectroscopic speed $+194\pm4$ km/s, and the two HST motions. M31's heliocentric radial velocity is $-301\pm1$ km/s. Its distance, needed for the gravitational calculation, is $776.2^{+22}_{-21}$ kpc. We used the larger distance error on both sides. The alternative inputs are $887\pm49$ kpc and the reanalyzed $180.0\pm1.3$ km/s systemic velocity. We report these as separate calibrations. The sky centers come from a pinned Local Volume Database revision. We selected Tucana because our earlier flow fit missed its measured motion and the published forecast offered an external prediction. All scientific comparisons here reuse public measurements. [Input values, tables, revisions and checksums](../results/tucana_passage/measurements.json) · [Savino et al. on the M31 distance](https://arxiv.org/abs/2206.02801) · [Taibi et al. on Tucana spectroscopy](https://arxiv.org/abs/2001.11410)

## A velocity component the observer cannot change

Let $\mathbf n$ be the unit line of sight from the Sun to M31. Let $(\mathbf d,\mathbf e,\mathbf f)$ denote the line of sight, east and north at Tucana. For Tucana's distance $D$, heliocentric radial velocity $w$, and proper motions in mas/yr, its velocity in km/s is

$$
\mathbf v_T=w\mathbf d+4.7404705 D_{\rm kpc}(\mu_{\alpha *}\mathbf e+\mu_\delta\mathbf f).
$$

M31's measured radial velocity $w_H$ fixes $\mathbf n\cdot\mathbf v_H$. Consequently

$$
B=\mathbf n\cdot\mathbf v_T-w_H=\mathbf n\cdot(\mathbf v_T-\mathbf v_H),
\qquad |\mathbf v_T-\mathbf v_H|\ \geq\ |B|.
$$

Any velocity added to both galaxies cancels. Both unknown M31 transverse components drop out of the dot product. Choosing them to equal Tucana's projected tangents attains equality, so the bound is sharp. In Tucana's sky basis $\mathbf n=(-0.31453,0.37839,0.87057)$. Looking along the great circle toward M31, comotion would require $\mu_\parallel=-62.37$ µas/yr. Hubble gives $-15.16$ µas/yr. The 47.21 µas/yr difference would have to be removed from this one sky component to restore exact comotion at the central distances and radial velocities. [Projection, signs and unrestricted Cartesian cross-check](../scripts/validate_tucana_passage.py)

| Tucana measurements | Central $B$ (km/s) | 5th percentile, independent | 5th percentile, adverse PM correlation | 95% box lower bound, arbitrary correlations |
| --- | ---: | ---: | ---: | ---: |
| HST paper inputs | 181.65 | 134.41 | 119.71 | 59.40 |
| Substitute 180 km/s spectroscopy | 186.05 | 138.80 | 124.06 | 66.05 |
| Substitute 887 kpc distance | 179.46 | 130.13 | 114.86 | 47.22 |
| Substitute both | 183.87 | 134.58 | 119.30 | 53.86 |

The percentile columns use Gaussian measurement draws, including the product of distance and proper motion. The adverse column gives the most dispersed projected PM at fixed distance when $\rho=+1$. Distances and spectroscopy are independent of PM in that column. The last column uses marginal Gaussian errors only. Taking $\pm2.6383$ standard errors on each of the six measurements gives simultaneous coverage of at least 95% by the union bound, even if all their errors correlate. Since $B$ is affine in each coordinate separately, its minimum on this box occurs at a vertex. These are per-calibration statements and assume the quoted errors cover the true astrometric zero point. Independent Gaussian quadrature reproduced all twelve simulated 5th percentiles to within 0.09 km/s. [All uncertainty calculations](../results/tucana_passage/bounds.json) · [Quadrature results](../results/tucana_passage/validation.json)

As a cross-check, applying the identical projection to the other five HST objects gives $B=43,55,123,187,31$ km/s for Aquarius, Cetus, Leo T, Pegasus and Pisces respectively. A large speed in one component alone does not diagnose an ejection or an encounter. Tucana has a specific historical prediction against which to test it. The older forecast misses the measured north component by 53.0 µas/yr, or 7.16 **measurement** standard errors for a fixed prediction. Model uncertainty is absent from that number. [Original forecast](https://arxiv.org/html/2207.02229#S3.SS3) · [All six measured components](../results/tucana_passage/bounds.json)

## From a speed to an orbit constraint

Write $R=|\mathbf r_T-\mathbf r_H|=1323.25$ kpc, $\hat{\mathbf r}$ for the unit vector from M31 to Tucana, $\eta=\mathbf n\cdot\hat{\mathbf r}=-0.78982$, and $s=\sqrt{1-\eta^2}=0.61334$. Let $u$ be the present outward radial velocity about M31, $v_t$ the magnitude of the tangential velocity, and $L=R v_t$ the specific angular momentum. Then $B\le\eta u+s v_t$. If Tucana is moving outwards, $\eta u$ is negative and $v_t$ has to be at least **296.16 km/s** at the central measurements. This is why a near-radial outbound history is hard to reconcile with the sky data.

**A single outward flight.** Suppose the orbit has passed outward through some radius $b$ and is still on the same outward leg. Between $b$ and $R$, assume only a central Newtonian acceleration $-G M(<r,t)/r^2$ with $0\le M(<r,t)\le M$. Angular momentum is conserved for evolving spherical profiles as well. Integrating $\ddot r\ge L^2/r^3-GM/r^2$ in radius and dropping the nonnegative launch radial speed squared gives

$$
2GM(1/b-1/R)\ \ge\ (R^2/b^2-1)v_t^2-u^2 .
$$

For $B>0$, $\eta<0$ and $b\le|\eta|R$, substituting $v_t\ge(B-\eta u)/s$ produces a nonnegative quadratic coefficient and a positive linear coefficient in $u$. The minimum for $u\ge0$ is attained at zero. Thus

$$
M\ \ge\ \frac{R(R+b)}{2Gb}\left(\frac{B}{s}\right)^2 .
$$

With $b=300$ kpc this is **73.01 trillion solar masses**. A point-mass ellipse with turning radii $b$ and $R$ attains equality as the limiting grazing orbit. Direct integration gives 300.000 kpc at its other turning point and 303.726 kpc with 1% less mass. The independent-error 5th percentile is 39.77 trillion. Across the four simultaneous error boxes the lower bounds are 7.00, 8.66, 4.53 and 5.90 trillion respectively. These use the enclosed mass at the radii visited. A virial mass defined at a smaller radius requires specifying the halo profile. [Other crossing radii, uncertainties and direct integrations](../results/tucana_passage/bounds.json) · [Independent trajectory checks](../results/tucana_passage/validation.json)

**A flight that has turned back.** If there has been one outer turning point $a\ge R$ since crossing $b$ outwards, integrate the same radial inequality from any point on either leg to $a$. This gives

$$
|v_r(r)|^2 \ \le\ 2GM(1/r-1/a)-L^2(1/r^2-1/a^2).
$$

A point mass $M$ gives equality on both legs and the shortest flight at fixed $L,a$. Parametrize $L^2=2GM ap/(a+p)$. Reaching $b$ requires $0\le p\le b$. Setting $A=(a+p)/2$, $e=(a-p)/(a+p)$ and $\cos E=(a+p-2r)/(a-p)$ gives the comparison time from $r$ to the outer turn

$$
t_K(r;a,p)=\sqrt{A^3/(GM)}\,(\pi-E+e\sin E).
$$

For a deadline $T$ keep only $t_K(b;a,p)+t_K(R;a,p)\le T$. The largest positive sightline component at a pair $(a,p)$ on the returning leg is bounded by

$$
|\eta|\sqrt{\frac{2GM(a-R)(R-p)}{(a+p)R^2}}
+s\,\frac{\sqrt{2GM ap/(a+p)}}{R}.
$$

At fixed $p$, the time and both speeds increase with $a$. For the time, substituting $r=p+(a-p)\cos^2\phi$ gives an integral with increasing integrand and upper endpoint. At fixed $a$, time increases with $p$ because the radial speed decreases. We bisect for the latest permitted apocenter and bracket the maximum across intervals of $p$. On each interval the smaller $p$ bounds the radial term above and the larger $p$ bounds the tangential term above, both evaluated at an apocenter bounded at the smaller $p$. Rescaling radii by $R$ shows that decreasing $R$ increases the velocity scale, allowed dimensionless time and $b/R$. This supplies an upper bound on cells of the observational distance box. An independent continuous optimization integrates radial flight times by quadrature. [Bound implementation](../scripts/tucana_return_bound.py) · [Independent numerical check](../scripts/validate_tucana_passage.py)

Even a radial comparison orbit from rest at $R$ takes 11.98 Gyr to fall to $b$ at $M=4\times10^{12}M_\odot$. The outbound half of a returning excursion takes at least this long. Allowing 13.8 Gyr and including the observed velocity gives a returning $B$ ceiling of **31.15 km/s** at this mass. The outward ceiling is **42.52 km/s**. In all four simultaneous error boxes, the smallest lower margin of observed over allowed is 2.32 km/s for the outgoing case and 25.23 km/s for the returning case. The numerically bracketed minimum mass ceiling at the central observations is **18.709–18.722 trillion solar masses** for 13.8 Gyr, **22.478–22.495 trillion** for 11 Gyr and **40.696–40.705 trillion** for 6 Gyr (endpoints rounded outward). For each upper endpoint a point-mass orbit and an orientation attain the observed component within the allotted time. They have been integrated with an independent adaptive solver. The full finite-time velocity bound was developed after the simpler mass and radial-time tests were specified. [Mass brackets and complete uncertainty margins](../results/tucana_passage/return_envelope.json) · [Reconstructed comparison orbits](../results/tucana_passage/validation.json)

The central-force comparisons cover a single uninterrupted outward flight and an excursion with one outer turn since the last outward aperture crossing. A static bound spherical orbit with repeated passages can be examined from its most recent pericenter. External torque, encounters with other hosts, arbitrary mass assembly with additional radial reversals, and early cosmological accelerations require extra physics. Treating 13.8 Gyr as an available flight time makes the assumed spherical model as permissive in age as possible.

## The extended halos actually used in the 2023 forecast

Minimum-mass timing arguments for Andromeda satellites have a direct precedent. Watkins, Evans and van de Ven minimized over unknown velocities for And XII and And XIV using Keplerian orbits. McConnachie et al. later scanned the dwarf tangential velocities that could bring isolated galaxies close to either primary. Here the velocity datum is the component along the *host's* sightline, the clock starts at a finite outward crossing, and the force bound also applies to extended or evolving spherical profiles. The established timing method and earlier HST non-encounter inference both predate this application. [Earlier timing calculation, §6](https://arxiv.org/abs/1211.2638) · [Earlier velocity and encounter scan](https://arxiv.org/abs/2012.01586)

The original paper used Navarro–Frenk–White (NFW) profiles with $M_{200}=2.8$ and $3.0$ trillion solar masses and concentration 7.8. We extend them beyond the virial radius with the standard NFW mass law. For example, at $H_0=70$ km/s/Mpc the heavier halo encloses **6.06 trillion** solar masses at Tucana. To apply the outward condition exactly, replace $GM(1/b-1/R)$ by $\Phi(R)-\Phi(b)$. To bound an inbound flight, first limit the apocenter by the time needed to reach it from $b$ in the force of a central point mass $M(<a)$. That minimum time increases with $a$ because $a^3/M(<a)$ grows. The resulting largest $M(<a)$ is a valid enclosed-mass ceiling for the whole excursion. [Published halo choices](https://arxiv.org/html/2207.02229#S3.SS3) · [Extended-halo calculation](../scripts/tucana_extended_halo.py)

For the heavier halo and $H_0=70$, the observed central geometry permits at most **43.21 km/s** outward and **38.56 km/s** after a return within **11 Gyr**. Both fall far below the measured 181.65. Scanning $H_0=67$–74 for the virial-radius conversion keeps the respective upper limits below 43.60 and 39.70. In each of the four registered 95% boxes both legs remain excluded for 11 Gyr. The weakest outgoing margin is 1.02 km/s and the weakest returning margin 18.10 km/s. Allowing **13.8 Gyr** increases the conservative returning upper limit to 67.42 km/s at the central data. Our extended-profile comparison then leaves part of the conservative measurement box unresolved. [All extended-halo results including alternative spectroscopy](../results/tucana_passage/extended_halo.json)

An additional historical reduction gave $216.7^{+2.9}_{-2.8}$ km/s before Taibi et al. reanalyzed the spectroscopy. Adopting 2.9 km/s on both sides and the longer distance gives the smallest central component in our checks, **172.32 km/s**. Even the simultaneous box gives **40.99 km/s**. For this combination the energy-only outbound margin crosses zero. We therefore bounded flight time in the part of the box still allowed. For an outward speed $u$ the measured component imposes $v_t\ge(B+|\eta|u)/s$. Substitution in the energy inequality bounds $u$ from above in each distance cell. Inside today's radius, at $x=r/R$, the squared radial speed is at most $u^2+2[\Phi(R)-\Phi(xR)]-v_t^2(x^{-2}-1)$. Integrating the reciprocal of an upper speed on each radial interval bounds travel time from below. Both tested force laws have decreasing circular speed outside 300 kpc, so the potential difference at fixed $x$ decreases with $R$. For the long-distance, high-velocity combination, **every surviving outgoing cell takes at least 12.25 Gyr in the largest extended halo** and 16.10 Gyr at the four-trillion point-mass ceiling. The inbound 11 Gyr margin is also positive. Thus the 11 Gyr rejection survives this opposite spectroscopic shift. The untruncated halo's more permissive 13.8 Gyr window remains unresolved for parts of the extreme error boxes. [Gregory et al. measurement](https://arxiv.org/abs/1902.07228) · [Reanalysis by Taibi et al.](https://arxiv.org/abs/2001.11410) · [Timed bounds for both distance scales](../results/tucana_passage/extended_halo.json)

This gives a target for an independent astrometric measurement. Holding the central distances and spectroscopic velocities fixed, the 11 Gyr extended-halo ceiling of 43.6 km/s requires a great-circle proper motion **at or below −51.0 µas/yr**. The present measurement is −15.2 µas/yr. A shift of at least 35.8 µas/yr in that component would reopen this particular velocity test. A kinematically allowed value would still require an orbit through the aperture. [HST input row](../results/tucana_passage/measurements.json) · [Projection and halo ceilings](../results/tucana_passage/extended_halo.json)

## Moving hosts, observational errors and cosmological history

We integrated fully moving Milky Way and M31 centers, then repeated with the LMC and M33 also gravitating. The design crosses three MW masses (0.75, 1 and 2 trillion solar masses), three M31 masses (1, 2 and 4 trillion), two M31 proper-motion measurements and two Tucana input calibrations. Each of the 72 configurations uses the **same 1,024** standardized low-discrepancy measurement draws plus a separate central orbit. We compared closest approach to a common physical aperture of 300 kpc. The moving models have finite Plummer masses, fixed profiles, no dynamical friction, a massless Tucana, and no live halo response. We held M33's distance and the LMC state fixed and sampled independent component errors for the varied measurements. [Design recorded before these integrations](../results/tucana_passage/moving_hosts_design.json) · [Updated M31 proper motion](https://arxiv.org/abs/2508.01127) · [Inputs and sources](../scripts/tucana_moving_hosts.py)

| Past 6 Gyr | M31 | Milky Way |
| --- | ---: | ---: |
| Configurations with a sampled passage inside 300 kpc | 0 of 72 | 32 of 72 |
| Closest approach among all sampled orbits | 772.26 kpc | 64.82 kpc |
| Closest approach among central orbits | 1323.25 kpc | 593.83 kpc |
| Most encounters in one two-host configuration | 0 of 1,024 | 32 of 1,024 |
| Most encounters in one four-host configuration | 0 of 1,024 | 6 of 1,024 |

The MW crossings in four-host models occur only at the high MW mass of two trillion. Conditional finite-sample counts have no interpretation as a measured cosmic probability. In our fiducial four-host model the central nearest MW approach was 671 kpc 2.30 Gyr ago. Bennet et al. found 635 kpc 2.35 Gyr ago with their different force profiles and primary assumptions. Step halving on representative, extremal and near-threshold orbits gave identical encounter labels. Twelve adaptive integration comparisons on selected paths agreed in separations within 0.0026 kpc at the finer leapfrog resolution. [All runs, threshold samples and convergence results](../results/tucana_passage/moving_hosts.json) · [HST paper's orbital parameters](https://arxiv.org/html/2509.11299v2#S3.SS4)

We also repeated two four-host mass setups with the two positive-kinetic-energy expansion histories from the earlier Andromeda XVIII experiment. We used identical present positions and velocities for each paired backward integration. At a lookback of 6 Gyr the positive-minus-negative history changed Tucana's distance from M31 by a median of **+0.995** and **+1.009 kpc** for the fiducial and high masses respectively. The largest change across the two ensembles was **1.145 kpc** rounded up. No 300 kpc classification changed. Halving the time step changed the paired 6 Gyr contrasts by less than 0.000016 kpc on the checked orbits. These are predicted historical distances in two specified cosmologies. The observed present state was imposed in both. [Paired distance outputs](../results/tucana_passage/moving_hosts.json) · [Definition and physical checks of the histories](physical_history_audit.md)

Finally, the earlier regular-flow model's 219–227 km/s error concerns a *predicted transverse velocity in the Tucana sky plane*. Changing to the independently published 306 km/s solar apex leaves fiducial misses of 203 and 211 km/s. Across 120 choices of local mass, neighboring forces, distance and center geometry the residual spans 184–224 km/s with that apex, or 201–240 km/s with the original one. This helps locate why the simple flow fit failed. The directly observed $B$ instead compares Tucana and M31 along the same sightline and needs no solar apex. [Observer and environmental sensitivity](../results/tucana_passage/flow_frames.json) · [Courteau and van den Bergh](https://arxiv.org/abs/astro-ph/9903298)

## Source checks and reproduction

The Cartesian reconstruction of the six HST phase points agrees with the rounded Galactocentric positions in Table 3 within 2.3 kpc per coordinate and with the velocities within 0.73 km/s. For Tucana, the distance to M31 from the sky positions is 1323.25 kpc, matching the tabulated 1323. For **Cetus** the same calculation gives 674.05 kpc where HST Table 2 lists 754. The earlier Santos-Santos paper independently quotes 674 kpc. We retained the printed entry in the input file for audit. It does not enter the Tucana analysis or any of the six sightline velocities. [HST Table 2](https://arxiv.org/html/2509.11299v2#S2.SS3) · [Earlier Cetus distance](https://academic.oup.com/mnras/article/520/1/55/6986280) · [Six independent comparisons](../results/tucana_passage/validation.json)

Recomputing Tucana's Cartesian coordinates from Santos-Santos Table 1 gives $(471,-362,-653)$ kpc to the nearest kpc. Table 2 prints the last two components in the opposite order. The Table 1 sky position reproduces the paper's approximate 1345 kpc separation, orbital-plane offset of 6.6 degrees (we get 6.66), and both comotion forecast components to 0.03 µas/yr. The listed Table 2 position used literally gives 1526 kpc. This localizes the discrepancy to the displayed coordinates for the checks we could repeat. [Original tables and plane comparison](https://arxiv.org/html/2207.02229#S2) · [Reconstruction](../results/tucana_passage/validation.json)

The protocol was committed before the initial bound calculations, after the forecast and the HST paper were known. The moving-host and expansion designs were recorded before their simulations. The finite-time velocity optimization, the untruncated NFW follow-up, and the checks on published Cartesian tables are exploratory extensions. [Recorded protocol](../results/tucana_passage/protocol.json) · [Moving-host design](../results/tucana_passage/moving_hosts_design.json)

Run the following in the repository root with the project dependencies installed. The resolved measurement table and numerical results are included. The first command optionally rebuilds the input table, downloading the checksum-verified public sources if the local cache is empty.

```bash
export PYTHONPATH=src
export OPENBLAS_NUM_THREADS=1
python3 scripts/tucana_measurements.py
python3 scripts/tucana_passage.py
python3 scripts/tucana_return_bound.py
python3 scripts/tucana_extended_halo.py
python3 scripts/tucana_flow_frames.py
python3 scripts/tucana_moving_hosts.py
python3 scripts/validate_tucana_passage.py
python3 scripts/plot_tucana_passage.py
python3 -m pytest -q tests/test_tucana_passage.py
```

Regenerating the measurement table, six derived JSON files and the figure reproduced their SHA-256 hashes. All **198 repository tests** passed with the validation extra installed. [Run record and output hashes](../results/tucana_passage/reproduction.json) · [Targeted regression tests](../tests/test_tucana_passage.py)
