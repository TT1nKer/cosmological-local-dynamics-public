# First-pass escape from an initially stationary warm cluster

19 November 2026. We applied the original radial impulse A to a spherical collisionless equilibrium with a nonzero radial velocity dispersion already present. The steady-state construction keeps the old density, exterior escape barrier, static tracer orbit and clock calibration. Primary width choices and decision rules were [committed](../../results/equilibrium_escape_windows/protocol.json) before the first integration. All outcomes use the full gravitational field of the evolving matter, including the population initially on circular orbits.

## Constructing the equilibrium

Use $R=0.4$, $G=M=\alpha=1$, $K=R^{-3}$ and $\eta=0.05$. Inside the original sphere, the target enclosed mass and total potential (including the external tide) are

$$
m_0(r)=Kr^3(1+\eta-\eta r^2/R^2),\qquad
\Phi_0(r)=C+Ar^2/2-Br^4/4,\quad
A=K(1+\eta)-1,\quad B=K\eta/R^2.
$$

Assign fraction $f=0.70$ of the total mass to a continuum of eccentric orbits, with mass $f\,dm_0(a)$ in guiding label $a$. The pericentre and apocentre are $a(1-e)$ and $a(1+e)$, where $e=e_0(1-a^2/R^2)$. At every label occupy all radial phases uniformly in **time** and all spatial orientations uniformly in rotation, including azimuth within the orbit plane. This is an invariant phase-space measure in the constructing potential. The orbital time measure has been used in equilibrium inference. [Han et al.](https://arxiv.org/abs/1507.00769)

The equilibrium density of the eccentric component can be computed without following particles for many periods. Set $x_\pm=a^2(1\pm e)^2$, $x_3=2A/B-x_--x_+$ and $j=Bx_-x_+x_3/2$, the squared specific angular momentum. The radial energy equation for $x=r^2$ is $\dot x^2=2B(x-x_-)(x_+-x)(x_3-x)$. If $m=(x_+-x_-)/(x_3-x_-)$ and $\nu^2=B(x_3-x_-)/2$, its solution is

$$
x=x_-+(x_+-x_-)\operatorname{sn}^2\!\left(\mathcal K(m)\theta/\pi\mid m\right),\qquad
\dot\theta=\pi\nu/\mathcal K(m).
$$

Here $\mathcal K$ is the complete elliptic integral. The quadrature uses uniform $\theta$ on $[0,2\pi)$. Let $m_e(r)$ denote the time-averaged enclosed mass of these orbits. Place $d(m_0-m_e)$ on rotationally distributed circular orbits at each radius. These orbits are also invariant and the sum generates exactly $m_0$. This closes the Vlasov–Poisson problem with the specified external tide. The construction is a stationary measure with a circular component and a particular family of eccentric actions. It demonstrates finite dispersion in equilibrium without assuming a smooth isotropic distribution function. The analytic stationarity argument is separate from long-time stability under finite perturbations.

The circular **density**, as well as its enclosed mass, must be nonnegative. Use eccentric anomaly $u\in[0,\pi]$, for which $r/a=q=\sqrt{1+e^2-2e\cos(2u)}$ and the time density is $[2\mathcal K(m)\sqrt{1-m\sin^2u}]^{-1}$. At fixed $u$, $|q_e|\le1$ implies $\partial_a r\ge1-2e_0$; the endpoints are 0 and $R$. Also $a/r\le1/(1-e_0)$. Consequently

$$
\frac{m_e'(r)}{m_0'(r)}\le
\frac{3f(1+\eta)}
{(3-2\eta)(1-e_0)^2(1-2e_0)\sqrt{1-m_{\rm max}}},
\qquad
m_{\rm max}=\frac{4R^2e_0}{2A/B-3R^2(1+e_0)^2}.
$$

For the largest primary width the right side lies below 0.889. The residual density is strictly positive everywhere in the interior. Calibrating the radial second velocity moment at $p=R\sqrt{0.32}$ gives $e_0=0.00374411,0.01248075,0.03745284$ for respective dispersions 0.3%, 1% and 3% of the local circular speed. This calibration includes the zero radial velocities of the circular component. Independent integration in eccentric anomaly recovers the target dispersions to absolute error below $10^{-12}$, and reconstructs the total local density to relative error below $7\times10^{-13}$ at the tested radii. Direct DOP853 orbit integrations over 27 reference periods check the elliptic positions and velocities to absolute error below $1.1\times10^{-11}$ in scaled coordinates.

## Live dynamics and controls

Represent each quadrature phase as a material sheet with its own initial radius and angular momentum. Relabel the circular residual by its mass quantiles to use the same integration rule for all sheets. At time zero add the old A radial velocity impulse, evaluated at each particle's **physical** initial radius. Angular momenta stay unchanged; every component responds to the newly computed total enclosed mass. Uniform time phases are used only to set the initial state. They are never reset during a run. The control evolves the same initial distribution without the impulse. Tracers are massless.

Each clock window contains 384 inward test launches, with the original $p^2/R^2=0.32$, $\epsilon=10^{-5}$ and deficit $0.375\epsilon$. Compute the scaled work $W=\Delta E/\epsilon$ until the first outward crossing, and compare with the independently computed surface energy. Zero escapes means zero **sampled** phases above $W=0.375$. No control subtraction or clock adjustment enters a classification.

For the adopted fine controls at 0.3%, 1% and 3%, neither window had an escape. The maximum absolute scaled work across the two windows stayed below 0.006, versus the registered control ceiling 0.0375. The nonzero radial second moment of the unforced source changes by less than 0.006% at stored diagnostic times for these fine runs. Finite sampling/integration produces a small field residual in the numerical realization of the analytic steady state.

The low-width calculations invert sheets with monotone radii and sum the masses on a spatial grid. A second force calculation at 1% directly inverts every source sheet at each target radius. At 3% an individual sheet folded in both fine monotone solvers. Their truncated trajectories are excluded. The replacement carries each radial mass cell forward as a line segment and sums all oriented inverse branches. For continuous $r(a)$ with fixed endpoints this gives $M(r)=\sum_i\mathrm{sign}(r'(a_i))m_0(a_i)$ in the interior. At turning nodes opposing contributions cancel; the implementation uses half-open intervals. In a manufactured source with 42 negatively oriented cells this agrees with an independent positive cell-mass integral at all 257 grid radii to $6.7\times10^{-16}$. This method permits folds while retaining total mass. Fine-scale caustics and individual count changes require resolution checks.

## Fixed windows and exploratory timing scan

| Initial radial RMS at the reference pericentre | Escapes in 17, of 384 | Escapes in 25, of 384 | Peak scaled work, 17 / 25 |
|---:|---:|---:|---:|
| 0, cold anchor | 0 | 101 | 0.176 / 0.563 |
| 0.3% | 0 | 105 | 0.168 / 0.590 |
| 1% | 0 | 122 | 0.110 / 0.701 |
| 2%, supplementary | 20 | 152 | 0.381 / 1.087 |
| 3% | 144 | 160 | 0.839 / 1.347 |

The registered expectation at 0.3% and 1% was borne out. The table uses the fine reference runs. At 3%, the old window 17 is already open. Across the tested numerical resolutions of the 3% model the counts ranged from 144 to 148 in window 17 and 159 to 162 in window 25, with both open throughout. The combined refinement (1,792 radial cells, 32 eccentric phases and source step 0.0015) gave 146 and 160. Changes in the peak scaled energy are much smaller than its distance from threshold. Lower-width counts remained 0/105 and 0/122 under the primary refinements using the smooth inverse. Each integer refers to the stated launch grid.

An exploratory scan of windows 1 through 28 revealed a **shift in timing**. At 1% every window from 11 through 20 had zero sampled escapes; at 3% the zero interval was 6 through 13. In both cases adjacent tested windows had escaping launches. A second scan with finer phase or spatial resolution recovered the same endpoints. This is a shift for a specific orbit, impulse and threshold. The experiment does not determine a universal damping rate or imply that the 3% source ejects particles continuously.

After seeing those two scans, we [committed an intermediate forecast](../../results/equilibrium_escape_windows/intermediate_forecast.json) for a new 2% equilibrium. We interpolated the individual energy changes linearly in the variance between the 1% and 3% cases, retaining the old launch clock. The predicted quiet interval was 9–17 and the predicted counts at 17 and 25 were 0 and 130. The new model gave a quiet interval of **9–16**, with **20 and 152** in the two reference windows. Its unforced control had zero escapes in all 28 windows. Radial refinement gave 23 and 153 and the direct force gave 19 and 154. The variance interpolation anticipated the beginning of closure, missed the reopening by one reference period, and underestimated the late count. The 2% result sits close to the energy threshold and its exact counts are more sensitive than the binary classification.

We also started the live source **without** an impulse, advanced it for 9.906 simulation time units (5.375 reference periods to time-step precision), and only then added the radial velocity impulse at the actual particle positions. The clock for the tracers restarted at the impulse. The maximum enclosed-mass offsets at that instant were $1.39\times10^{-8}$ and $1.19\times10^{-7}$ of the total mass for 1% and 3%, respectively. Using the same folded-cell force route, immediate application gave 0 / 124 at 1% and 144 / 160 at 3%. The delayed runs gave **0 / 123** and **143 / 160**, preserving the respective binary outcomes. Numerical phase quadrature and force interpolation can change individual labels near threshold.

![Shift of the escape-count window and energy margins in equilibrium models](../../figures/equilibrium_escape_windows.png)

These results establish that the cold closure and reopening at the two original epochs can survive pre-existing radial velocity dispersion in an exactly stationary family. At the largest tested width the quiet interval persists at earlier epochs. The equilibria are deliberately tangentially supported and use a continuous distribution of guiding radii. Other distributions of orbital energies and angular momenta, including more nearly isotropic clusters, could have different timing. No astronomical data are fitted.

## Reproduction and record

Run from the repository root with Python, NumPy, SciPy, Matplotlib and a C++17 compiler.

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/check_equilibrium_windows.py --suite --workers 2
OPENBLAS_NUM_THREADS=1 python3 scripts/audit_equilibrium_windows.py --package
```

To verify the archive, redo the independent orbit, density and folded-mass tests, and regenerate the figure without evolving the sources again, omit `--package` from the second command. The archive includes complete per-phase work in the successful production runs. The exploratory fine 3% single-inverse mesh and direct runs stopped at source steps 20,975 and 21,027 (step size 0.002); they never supplied a reported post-fold count. A regression replay of the earlier radial-only 0.3% experiment reproduced all 768 archived energy changes exactly. [Result summary and checks](../../results/equilibrium_escape_windows/checks.json) · [All phase-resolved work](../../results/equilibrium_escape_windows/work.json.gz) · [Steady initialization and experiment driver](../../scripts/check_equilibrium_windows.py) · [Independent audit](../../scripts/audit_equilibrium_windows.py)

The [follow-up dynamics study](escape_response_dynamics.md) derives the moving gravitational response and prospectively tests a 2.5% equilibrium.
