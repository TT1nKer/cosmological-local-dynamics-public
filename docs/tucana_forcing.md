# How much extra gravity would a past Tucana–Andromeda passage require?

**一部分额外引力必须发生在远处。** 如果杜鹃座在过去 110 亿年内进入过仙女座周围 30 万秒差距，那么按哈勃观测中心值和采用的暗晕模型，至少相当于 **93 公里/秒**的额外推动，必须发生在两者相距 **100 万秒差距以上**的时候。近距离弹射再强，也无法独自提供这段远处的作用。把测量误差按独立高斯分布传播，这个远距离门槛的单侧 95% 下限约为 **31 公里/秒**。这里的距离是杜鹃座到仙女座的距离，施力者可以在别处。[计算前公开的预测](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/32e533d) · [按距离列出的结果](../results/tucana_forcing/outer_radius_costs.json)

**整个过程需要多少推动。** 杜鹃座矮星系今天的运动，给“它曾经靠近仙女座”这个假说开出了一张可以核算的账单。若它在过去 110 亿年进入过仙女座周围 30 万秒差距，采用哈勃观测中心值、下述扩展暗晕和膨胀历史，其他引力对两者相对运动的累计推动至少相当于 **127.8 公里/秒**。允许仙女座的横向速度自由时，我们构造了一条使用 **158.1 公里/秒**就能实现的三维轨道。若最近 40 亿年没有这种额外引力，更早阶段至少要提供 **260.8 公里/秒**。观测误差会移动这些门槛。这个条件可以检验具体的历史解释，杜鹃座本人是否有过这次遭遇仍取决于它真正受到的力。[哈勃原始测量](https://arxiv.org/html/2509.11299v2) · [门槛与误差](../results/tucana_forcing/thresholds.json) · [三维轨道](../results/tucana_forcing/passage_witnesses.json)

**独立宇宙学模拟给出了反例。** 在 FIRE-2 三组模拟中，我们按事先登记的条件找到 75 组位置近似的矮暗物质晕与主星系组合。3 组的投影速度达到了杜鹃座观测的单侧 95% 下限，3 组曾进入 300 kpc，两组名单没有重叠。最快的一个达到 213 公里/秒，过去 110 亿年与主星系最近仍相距 674 kpc。它今天离另一大星系仅 182 kpc，真实杜鹃座离银河系中的观测者约 855 kpc。两项从第一组模拟推广到另外两组的登记预测都失败了。三个模拟星系群的计数不能当作杜鹃座的遭遇概率。[数据发布](https://arxiv.org/html/2508.06608) · [事前预测](../results/tucana_forcing/fire_holdout_protocol.json) · [逐项结果](../results/tucana_forcing/fire_holdout_scores.json)

![Left, the impulse that must be delivered beyond a specified separation. Right, projected velocities and actual historical minimum separations of the 75 position-selected FIRE pairs.](../figures/tucana_forcing.png)

## Observed coordinates and force model

Use physical host-centred separations in a fixed, nonrotating coordinate system. Let $\mathbf n$ be the current Sun-to-M31 unit vector, $\mathbf r$ the dwarf position minus the host position, and $s=t_0-t$ proper lookback time. Define $x=-\mathbf n\cdot\mathbf r$. Small $x$ is the direction needed to approach the host on the backward orbit. The present scalars are

$$
X=x(0)=D_H-D\,\mathbf n\cdot\mathbf n_T,\qquad
B=x'(0)=(\mathbf v_T-\mathbf v_H)\cdot\mathbf n .
$$

Both are observable from the dwarf's distance, line-of-sight velocity and proper motion plus the host's distance and line-of-sight velocity. The unknown host transverse velocity has zero projection, and the shared solar velocity cancels. Tucana gives $X=1045.12$ kpc, $B=181.65$ km/s, and $|\mathbf r|=1323.25$ kpc. A real visit inside the sphere of radius $b=300$ kpc must first reach the plane $x=b$. This fixed physical aperture differs from the host's time-varying virial radius. [Measurements and frames](tucana_passage.md) · [Catalog input](../results/tucana_passage/measurements.json)

Take $\mathbf r''= -g_c(s,r)\mathbf r/r+(\ddot a/a)\mathbf r+\mathbf f(s)$ in the nonrelativistic weak-field local model. The optional homogeneous term uses a specified growing scale factor with $a(0)=1$. Dots denote forward-time derivatives. The differential environmental acceleration $\mathbf f$ acts on the dwarf relative to the host. It can change direction or depend on the orbit. Assume the central inward acceleration is bounded by a nonnegative, locally Lipschitz, nonincreasing $g(r)$ outside $b$. The halo represents mass in excess of the homogeneous component when that component is included. A larger monopole or unresolved asymmetric host can change which acceleration is assigned to the environment. The proof makes no assumption about a particular galaxy supplying it.

## A causal lower bound

Before the first plane crossing, $r\ge x\ge b$. Thus $g_c(s,r)x/r\le g(x)$. With $F=\mathbf n\cdot\mathbf f$, $y=x/a$ and $\lambda(s)=\int_0^s a^{-2}(u)\,du$, the exact homogeneous term cancels, giving

$$
y_{\lambda\lambda}\ \ge\ -a^3g(ay)-a^3F,\qquad
y(0)=X,\qquad y_\lambda(0)=B+H_0X .
$$

Let $w_*(X,b,T)$ be the supremum of the initial physical backward speeds for which the scalar comparison orbit $x''=-g(x)+(\ddot a/a)x$ reaches $b$ by $T$. Define the signed contribution of the extra force through elapsed time $s$ by

$$
C(s)={1\over\lambda(s)}\int_0^s a(u)\,[\lambda(s)-\lambda(u)]F(u)\,du,\qquad C(0)=0.
$$

If a visit occurs by $T$, with first plane contact at $s_p$, then

$$
\boxed{\quad \int_0^T |\mathbf f|\,ds
\ \ge\ \int_0^{s_p}[F]_+\,ds
\ \ge\ \int_0^{s_p}a[F]_+\,ds
\ \ge\ \sup_{0\le s\le s_p} C(s)
\ \ge\ [B-w_*(X,b,T)]_+ .\quad}
$$

The integral of acceleration has speed units. An arbitrarily strong force pointing mostly in the wrong direction can still supply too little of the required component. All force terms common to dwarf and host drop out.

**Proof.** Integrate the differential inequality twice in $\lambda$. The environmental contribution is exactly $-\lambda C(s)$. Set $J=\sup_{0\le s\le s_p}C(s)$ and start an unforced comparison trajectory $z$ with its initial canonical momentum reduced by $J$. The remaining integral kernel is nonnegative, and $-a^3g(ay)$ is nondecreasing in $y$ at fixed time. The integral inequality therefore gives $y\ge z$ up to the first contact of either trajectory. More explicitly, the positive part of $z-y$ is bounded by a constant times its convolution with $\lambda-\lambda'$, using local Lipschitz continuity on the traversed interval. Iterating the bound gives zero. At contact by the actual orbit, the comparison orbit must have hit the plane by then, hence $B-J\le w_*$. The other inequalities use $0<a\le1$ and $0\le(\lambda-\lambda')/\lambda\le1$. This proof allows any number of radial reversals. An immediate helpful impulse saturates the scalar threshold when it is positive. For smooth forces it is the limiting projected cost. The nonzero transverse displacement of a real target can raise its three-dimensional cost.

For the halo and background cases evaluated here, $(\ddot a/a)b<g(b)$ throughout the horizon. At $x=b$ a first grazing minimum with zero velocity is impossible. The critical trajectory can therefore be located by reaching the plane at the deadline. All proofs use only the field at $x\ge b$. The numerical solver gives the force a regular extension below the plane for its trial steps. [Scalar integration and independent reverse shooting](../scripts/passage_forcing.py)

For a recent interval of length $d$ free from extra forces, advance the unforced lower comparison through $d$, then restart the same comparison with scale normalized to $a(d)$. The canonical position and momentum at $d$ for the true orbit dominate those of the comparison orbit, because the monotone differential inequality also orders the integrated force term before $d$. A physical velocity impulse $J$ at epoch $d$ corresponds to $a(d)J$ in canonical momentum. This gives the delayed cost $[w_d-w_*(x_d,b;d,T)]_+$, using the physical state of the comparison orbit at $d$. A different constraint, a cap $F\le A$ at every time, is tested by shooting a scalar orbit with constant helpful acceleration $A$ throughout.

## Where the extra acceleration must act

For every intermediate radius $b\le d<X$, passage of the inner aperture requires a first crossing of the exterior plane $x=d$. Until that instant $r\ge x\ge d$. Apply the theorem to the exterior plane. This localizes part of the force requirement to large **physical primary–dwarf separations**, independent of how strong the encounter could be at smaller radii.

$$
\int_{\{0\le s\le T:\ |\mathbf r(s)|\ge d\}} [\mathbf n\cdot\mathbf f(s)]_+\,ds
\ \ge\ [B-w_*(X,d,T)]_+ .
$$

Each row below counts acceleration only while the two galaxies are at least that far apart. The subsets overlap. Adding the rows would double-count force. The comparison only needs a central force ceiling **outside the stated radius**. An arbitrary modification of the orbit, impulse or halo profile strictly inside that radius cannot supply an exterior shortfall.

| Count forces at separations of at least | Nominal lower cost | One-sided 95% lower value, independent errors |
| --- | ---: | ---: |
| 300 kpc | 127.60 km/s | 80.11 km/s |
| 600 kpc | 114.40 km/s | 66.94 km/s |
| 800 kpc | 104.04 km/s | 56.60 km/s |
| 900 kpc | 98.49 km/s | 51.05 km/s |
| **1000 kpc** | **92.71 km/s** | **31.29 km/s** |
| 1025 kpc | 91.24 km/s | 0 km/s |

These rows use flat matter–$\Lambda$ with $H_0=67.4$ and $\Omega_m=0.315$, the NFW envelope and an 11 Gyr deadline. With $(70,0.30)$ the 1000 kpc result is 93.29 km/s. The scalar threshold predicted with the expanding-coordinate comparison agrees with independent Cartesian shooting at the exterior plane within $10^{-7}$ km/s. The preregistered numerical prediction of more than 50 km/s succeeded for both backgrounds. At 1000 kpc 3.41% of independent error draws in the continuous error model place today's projected position inside the testing plane and contribute a zero lower bound. At 1025 kpc that probability rises to 20.8%. We integrate the geometric atom explicitly before evaluating the 5th percentile and also check with 262,144 quasi-random draws. An additional force source can act remotely or accompany the dwarf. Its identity is unconstrained. [Frozen exterior prediction](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/32e533d) · [All radii and numerical checks](../results/tucana_forcing/outer_radius_costs.json)

A supplementary mass inversion asks how strong the exterior spherical field would have to be if other forces acted only inside 1 Mpc. In the Planck background a point mass of **$1.405\times10^{13}\,M_\odot$** is just sufficient for the projected comparison to reach the exterior plane. For any spherical profile with a global enclosed-mass ceiling lower than this, localizing every extra force inside 1 Mpc still fails at the central astrometry. At fixed NFW scale radius the entire force normalization must instead increase by a factor of **2.34**. These are necessary conditions for that proposed history, conditional on the background and measured central values. [Mass-sensitivity calculation](../results/tucana_forcing/outer_radius_costs.json)

## What Tucana costs

The source's untruncated NFW profile uses $M_{200}=3\times10^{12}\,M_\odot$, $c=7.8$ and $H_0=70$ km/s/Mpc to set its scale radius. Treating today's heavy profile as a ceiling permits a less massive progenitor. The two rolling backgrounds are the previously constructed positive-kinetic-energy controls. Their age is 13.39 Gyr. Each has the same present expansion rate. A static field supplies the separate force-control comparison. [Historical halo hypothesis](https://arxiv.org/html/2207.02229) · [Background construction](matched_cosmological_histories.md)

| Physical time available | Static lower bound | Expanding lower bounds | Constructed 3D cost in the positive control | Minimum peak extra acceleration in that control |
| --- | ---: | ---: | ---: | ---: |
| 6 Gyr | 212.55 km/s | 217.76–217.85 km/s | 244.05 km/s | 82.25 km/s/Gyr |
| 11 Gyr | 121.74 km/s | 127.81–127.82 km/s | 158.09 km/s | 29.37 km/s/Gyr |
| 13 Gyr | 102.21 km/s | 101.43–101.44 km/s | — | — |
| 13.8 Gyr | 95.72 km/s | beyond both background ages | — | — |

At 11 Gyr the positive expanding control gives **127.82, 183.29 and 260.84 km/s** for quiet intervals of zero, two and four Gyr. This establishes the cost of moving the perturbation earlier. The difference between the two tested expansion histories is below 0.01 km/s at 11 Gyr, far smaller than the measurement errors. These data cannot distinguish the two histories. The 3D example starts at 299 kpc, evolves in the stated central and homogeneous fields, then receives a smooth directed pulse over the last 50 Myr. It matches the actual 3D separation and $B$ while leaving M31's transverse velocity free. Its large peak acceleration makes it a mathematical upper bound on the least possible impulse. Identifying a nearby mass capable of supplying that waveform requires separate evidence. [Constructed trajectories](../results/tucana_forcing/passage_witnesses.json)

Conventional spatially flat matter–$\Lambda$ cosmologies give the same scale with the same physical halo. For $(H_0,\Omega_m)=(70,0.30)$ the 11 Gyr lower and constructed upper costs are 128.35 and 158.62 km/s. For $(67.4,0.315)$ they are 127.60 and 157.91 km/s. In the latter case a quiet recent 4 Gyr gives 260.48 km/s and the independent-error lower 5th percentile with unrestricted timing is 80.11 km/s. The background parameters are varied while the NFW scale radius is held fixed to isolate the background effect. [Standard-background calculations](../results/tucana_forcing/standard_backgrounds.json) · [Planck background parameters](https://arxiv.org/abs/1807.06209)

A supplementary test fixes M31's two velocity components as well. For fixed present radial and tangential speeds $v_r,v_t$, choose the strongest measured plane with $b<X\le R$ and $B(X)=-v_rX/R+v_t\sqrt{1-X^2/R^2}$. This maximizes $\mathbf n\cdot\mathbf v$ over normals at fixed $X$ and gives a lower bound on the total vector impulse. A smooth two-component shooting solution supplies the upper bound by matching all three spatial and velocity components. With the 2023 host-motion choice the 11 Gyr bracket is **154.72–188.77 km/s**. With the 2025 supergiant measurement it is **140.27–194.70 km/s**. Each bracket fixes that input's central values. [Six-dimensional solutions](../results/tucana_forcing/full_velocity.json) · [M31 supergiant measurement](https://doi.org/10.1051/0004-6361/202555477)

**Uncertainty.** For the observed HST values with independent Gaussian quoted errors, the one-sided 95% lower values on the required impulse are 170.04 km/s at 6 Gyr and 80.33 km/s at 11 Gyr. Varying only the unknown east–north proper-motion correlation between its two extremes gives 65.67 to 102.39 km/s for the 11 Gyr lower value. The six-variable symmetric 95% simultaneous Bonferroni box gives 88.38 km/s at 6 Gyr and zero at 11 Gyr. A supplementary directional allocation of the same 5% tail budget, applied to the six Gaussian marginals with arbitrary dependence, returns 111.62 and 22.44 km/s respectively. Its probabilities were chosen after the symmetric-box calculation. For any fixed such allocation the union bound gives the advertised coverage. These analyses condition on the quoted marginal scales and omit unmodelled common calibration offsets. The four alternative distance and spectroscopic choices yield nominal 11 Gyr costs of 127.5 to 132.2 km/s. Applying the same sightline method to Leo T gives 120.81 km/s nominally at 6 Gyr and 70.96 km/s at the independent 5th percentile. [Full sweep](../results/tucana_forcing/thresholds.json) · [Directional error allocation](../results/tucana_forcing/directional_errors.json)

**Prospective numerical check.** For another aperture, halo normalization, quiet interval and horizon, the registered projected transition was 264.5352845 km/s. The independent Cartesian integrator recovered 264.5352845. A 263.04 km/s impulse missed the 275 kpc aperture, ending at 288.97 kpc, and a 266.04 km/s impulse crossed after 8.4601 Gyr of lookback, inside the 8.5 Gyr deadline. The solvers use distinct physical state equations and share the same input cosmology and assumed NFW model. Analytical free-motion and Kepler limits and 64 manufactured 3D paths were also checked. Of these, 53 underwent at least three radial reversals before contact. [Frozen prediction](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/e2b7f9b) · [Independent tests](../results/tucana_forcing/validation.json)

## How much the nearby galaxies supply

The moving-group calculation resolves the Milky Way, M33 and Large Magellanic Cloud separately, including the acceleration of M31 by each. With 6 Gyr of motion, present HST central values and a $4\times10^{12}\,M_\odot$ point-mass envelope for these softened host models, the positive expanding control requires **233.41 km/s**. The lower-mass host configuration supplies **39.78 km/s** of maximum signed effective impulse. Doubling the two big host masses supplies **79.76 km/s**, of which 63.09 comes from the Milky Way, 10.73 from M33 and 5.95 from the LMC at the same epoch. All 1024 common error draws fall short in each of six configurations. Their repeated use allows paired comparisons. They represent 1024 sampled astrometries in prescribed models. Extrapolation to arbitrary massive neighbours or to the full 11 Gyr falls outside these runs. [Forces by source and time](../results/tucana_forcing/moving_sources.json)

For a saved orbit, the same signed effect can be reconstructed from positions and today's speed without differentiating noisy velocities. Let $g_{\parallel}=g_c(s,r)x/r$ refer to the specified central component. Two integrations of the exact relative equation give

$$
C(s)=B+H_0X+{X-x(s)/a(s)\over\lambda(s)}
-\frac{1}{\lambda(s)}\int_0^s [\lambda(s)-\lambda(u)]\,a(u)g_\parallel(u)\,du .
$$

For the refined moving-source controls this independently reconstructs the directly summed force to within 0.00032 km/s at all retained epochs and draws tested. With only positions and an assumed central field, the answer is a **residual relative to that field**. It includes host-model errors and halo-centre tracking noise alongside actual environmental gravity.

## Blind tests using all three FIRE-2 Local Group pairs

We extracted the actual main progenitors of 327 distinct resolved dark-matter halos from three baryonic cosmological simulations. Swapping the observer and primary hosts gives 369 eligible assignments. Selection, including thresholds on peak halo mass and low-resolution contamination, was fixed before reading the first sample. A geometry match has $|X-1045|\le250$ kpc and $|R-1323|\le250$ kpc. The measured velocity cut of 134.4 km/s is Tucana's one-sided lower reference. Physical velocity includes both the catalog peculiar motion and $H_0\mathbf r$. Released host-frame velocities independently verify this conversion. A passage requires a real, non-phantom snapshot within 300 physical kpc. Six and eleven Gyr are fixed lookback horizons. A fixed aperture at early times can greatly exceed the host's virial radius. [First-sample registration](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/9ae8c79) · [FIRE tree definitions and license](https://arxiv.org/html/2508.06608)

| Pair | Distinct halos / assignments | Actual 11 Gyr passages | Passages with positive predicted floor | Geometry matches | Geometry matches with $B\ge134.4$ | Passages among geometry matches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Romeo–Juliet, discovery | 97 / 102 | 11 | 4 | 13 | 0 | 1 |
| Thelma–Louise, held out | 127 / 146 | 8 | 0 | 27 | 1 | 0 |
| Romulus–Remus, held out | 103 / 121 | 15 | 2 | 35 | 2 | 2 |

All six positive-floor passages satisfy the signed-maximum condition. The measured inputs for that comparison include the past simulated positions via the reconstruction identity, so this agreement also checks the geometry and implementation. The present-day predictions below were registered separately and historical labels came from the untouched simulation volumes. At 11 Gyr the snapshot labels agree with piecewise-linear segment checks in all three volumes. At 6 Gyr, one of the 121 Romulus–Remus assignments changes label under interpolation. Short passages between stored positions remain possible.

- **First empirical forecast failed.** In Romeo–Juliet, evaluating $C$ only at plane contact would incorrectly reject four actual passages, with deficits of 6.9–19.0 km/s. We predicted at least one held-out passage with a floor above 10 km/s, a deficit of at least 5 km/s and a prior maximum above the floor. The two held-out pairs contain 23 passages, two with a positive floor. The two floors are 58.5 and 53.7 km/s. Their endpoint values are 71.1 and 50.5, with prior maxima of 99.8 and 131.4. Neither meets all the frozen criteria. One illustrates the sign of the effect at a smaller deficit. Dropping alternate snapshots changes the late peak by at most 0.032 km/s for the six positive-floor encounters across all volumes.
- **Second empirical forecast failed.** We predicted at most one high projected speed among the two held-out geometry samples. **Three of 62** exceeded 134.4 km/s. Their projected speeds were 139.9, 140.9 and 213.1 km/s. Their minimum physical primary distances were 900.8, 895.1 and 673.7 kpc over 11 Gyr. Thus the fastest object exceeds even Tucana's central measured speed and never enters the aperture at stored times. A large speed is compatible with these cosmological simulations.
- **Observed after unblinding.** All three fast examples lie within 304 kpc of the observer-side primary today. The observed Tucana distance is 855 kpc. The broad joint $X,R$ cuts can admit such geometries because $D_{\rm obs}^2=R^2+L^2-2LX$ for a host-pair separation $L$. Requiring also $|D_{\rm obs}-855|\le250$ leaves 20 of the original 75 position matches. The largest $B$ is then 80.3 km/s. This extra cut is exploratory and shares the same data. All 75 are dark halo assignments in three paired environments, without a requirement for Tucana's stellar content or quenching history. These counts cannot determine the galaxy's encounter probability.

[Forecast frozen before opening both held-out samples](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/3c979f1) · [Every forecast and counterexample](../results/tucana_forcing/fire_holdout_scores.json) · [Catalog extraction](../scripts/fetch_fire_passage_tracks.py) · [Orbit reconstruction](../scripts/check_fire_passage_forcing.py)

## Prior work and publication assessment

Santos-Santos, Navarro and McConnachie proposed a Tucana–M33 ejection near M31 about 11 Gyr ago using APOSTLE. Bennet, Patel and coauthors measured Tucana's proper motion and showed that their integrations disfavor a recent M31 passage. Banik and Zhao already discussed Tucana's large velocity in a Local Group timing model. Particularly close prior work by Banik and colleagues explicitly computed a minimum instantaneous effective kick for NGC 3109 to reach a target distance within a Hubble time. Cosmological damping, pericentre exclusions, scans over kicks, and supercomoving variables all have precedents. [Tucana proposal](https://arxiv.org/html/2207.02229) · [HST orbital analysis](https://arxiv.org/html/2509.11299v2) · [Local Group timing and Tucana](https://arxiv.org/abs/1609.04377) · [Minimum impulse for NGC 3109](https://academic.oup.com/mnras/article/503/4/6170/6169725) · [Timing with missing velocities](https://arxiv.org/abs/1211.2638) · [Supercomoving variables](https://academic.oup.com/mnras/article/297/2/467/988380) · [Impulsive orbital transfer theory](https://ntrs.nasa.gov/citations/20100024385)

The candidate original contribution is the signed maximum-over-time **necessary bound for arbitrary noncentral forcing**, applied to a finite aperture using measured host-sightline coordinates with an unknown host transverse velocity. It localizes necessary forcing outside intermediate radii, supplies both a lower and a constructive upper cost for real astrometry, plus a position-only residual for archived tracks. We did not find this exact result or the numerical Tucana brackets in the compared papers. The comparison principle and the Green function underlying it are elementary. The defensible research product is a candidate methods note with a resolved application and two failed population forecasts. A priority claim or a discovery about Tucana's actual history would require further evidence. A discriminating follow-up is a blind test matched on both host distances in independent simulated environments with resolved luminous tracers and forces from the underlying matter distribution.

## Reproduction and data credit

Run from the public repository root with NumPy, SciPy and Matplotlib. Each script below reads the archived inputs. The FIRE analyses use extracted main branches stored with the result.

```bash
python3 scripts/measure_passage_forcing.py
python3 scripts/check_passage_forcing.py
python3 scripts/check_forcing_errors.py
python3 scripts/check_standard_background_forcing.py
python3 scripts/check_outer_passage_forcing.py
python3 scripts/construct_forced_passage.py
python3 scripts/check_full_velocity_forcing.py
python3 scripts/measure_external_forces.py
python3 scripts/check_fire_passage_forcing.py --pair RomeoJuliet
python3 scripts/check_fire_passage_forcing.py --pair ThelmaLouise
python3 scripts/check_fire_passage_forcing.py --pair RomulusRemus
python3 scripts/summarize_fire_holdout.py
python3 scripts/plot_passage_forcing.py
python3 -m pytest -q tests/test_passage_forcing.py
```

To rebuild a FIRE extract from the release, install the optional acquisition packages `h5py` and `requests`, then run `python3 scripts/fetch_fire_passage_tracks.py --pair RomeoJuliet --cache tmp/fire/RomeoJuliet` (use the appropriate pair name and separate cache directory for the other samples). Source URLs and SHA-256 digests of each snapshot/clock are stored with each selection. The extractor discovers the HDF5 layout and fetches only the selected subtrees. The circulated NPZ files are selected coordinates, snapshot IDs, phantom flags and snapshot clocks derived from the FIRE-2 data under CC BY 4.0. Credit for the simulations belongs to the FIRE collaboration. They used the GIZMO code and FIRE-2 physics model. Our selections, arithmetic, plots and interpretations are independent. [Wetzel et al. DR1](https://arxiv.org/abs/2202.06969) · [Wetzel et al. DR2](https://arxiv.org/abs/2508.06608) · [Garrison-Kimmel et al., Local Group](https://doi.org/10.1093/mnras/stz1317) · [Garrison-Kimmel et al., SF histories](https://doi.org/10.1093/mnras/stz2507) · [GIZMO](https://doi.org/10.1093/mnras/stu2422) · [FIRE-2](https://doi.org/10.1093/mnras/sty674) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
