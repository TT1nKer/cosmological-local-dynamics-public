# When a self-gravitating sphere hides and then reveals an internal oscillation

19 November 2026. Can two physically evolving sources that give the same early escape counts be distinguished by later counts, even when the clock phase of each launch is discarded? The [preceding inverse experiment](escape_inverse.md) constructed such a first-order ambiguity by prescribing a time-dependent potential. Here we generate both potentials by moving gravitating matter. A small departure from uniform density separates the counts after differential shell frequencies accumulate a measurable relative phase.

## A source that realizes the prescribed perturbations

Set total mass and the outward tidal coefficient to one, radius $R=0.4$, and $K=R^{-3}$. Label the matter shells by their equilibrium radii $a$. Give each shell isotropically oriented circular orbits with squared specific angular momentum $j(a)=m(a)a-a^4$. A radial velocity impulse changes no angular momentum. Before shell crossing the exact characteristic equation is $r_{tt}=j(a)/r^3-m(a)/r^2+r$. An ordered pushforward of this ensemble generates precisely the enclosed mass $m(a)$ at $r(a,t)$ and solves spherical Vlasov–Poisson with the fixed external tide in the measure sense. The source has zero initial radial velocity dispersion at fixed label. There is no ongoing prescribed force inside the sphere other than the static tide.

For a uniform ball, $m=Ka^3$. The shell scale $q=r/a$ obeys

$$
q_{tt}=(K-1)/q^3-K/q^2+q,\qquad \Omega^2=K-4.
$$

Every shell has the same linear frequency. Suppose a smooth spherical potential profile $g$ is regular at the centre and vanishes with its first derivative at the outer edge. Start at $r=a$ and give each shell initial radial velocity $\epsilon\Omega\xi(a)$ with $\xi(a)=-g'(a)/(3K)$. To first order the shell displacement is $\epsilon\xi(a)\sin(\Omega t)$. At fixed radius the enclosed mass perturbation is $-\epsilon m'(a)\xi(a)\sin(\Omega t)$. Integrating its gravitational field inward from the fixed edge yields exactly $\epsilon g(r)\sin(\Omega t)$ as the leading potential perturbation. The choice $g(0)$ is physically fixed by the potential at the exterior boundary.

**Realization.** On each fixed finite time interval, and for sufficiently small impulse, each of the smooth radial profiles used in the ambiguity construction is the linear response of a self-gravitating cold sphere. The scaled shell ODE is smooth at equilibrium, including the limiting centre label since $g'(a)/a$ is regular. Smooth dependence on the impulse and the label gives $\partial_a r=1+O_T(\epsilon)>0$. The edge remains fixed. This supplies self-consistency during the experiment. There is no assumption that all shells keep identical frequencies at finite amplitude for infinite time. The distinction between the two sources lies entirely in their initial velocity preparations. Their unperturbed density and exterior barrier agree.

## A density gradient gives each depth a different clock

Take $m(a)=Ka^3[1+\eta(1-a^2/R^2)]$. This leaves the total mass fixed and raises the central density by a fraction $\eta$. Set $k(a)=m(a)/a^3$ and $\omega(a)^2=k(a)-4$. The exact scale equation replaces $K$ above with $k(a)$. Choose $\xi(a)=-a^2g'(a)/m'(a)$ and keep the initial velocity $\epsilon\Omega\xi(a)$. This holds the initial time derivative of the potential fixed across backgrounds for each preparation. At later times,

$$
\epsilon^{-1}\partial_t\delta\Phi(r,t)
=-\Omega\int_r^R g'(a)\cos[\omega(a)t]da+O_T(\epsilon).
$$

For a static critical tracer with pericentre $p$, let $t_p(a)$ be its transit time from $p$ to $a$ and $T$ its pericentre time. It lies inside shell $a$ for $|t-T|\le t_p(a)$. Changing the order of the work and shell integrals gives the following linear prediction for its energy gain:

$$
W_p(T)=-2\Omega\int_p^R
g'(a)\frac{\sin[\omega(a)t_p(a)]}{\omega(a)}\cos[\omega(a)T]da .
$$

A tracer starting below the exterior barrier by $\epsilon d$ has outgoing excess $\epsilon(W_p(T)-d)+O_T(\epsilon^2)$ for each fixed transverse passage. The positive first-pass classification is robust to later spherical mass rearrangement: the inward force anywhere cannot exceed that of the entire mass at the centre. Along an outbound segment, integrating this force bound gives a velocity floor from the exterior effective potential when the outgoing energy exceeds its maximum. A negative classification refers only to this pass.

For $\eta=0$, the clock cosine factors out. The two preparations have equal response magnitudes at all pericentres in the continuum design, so counts over a clock period lose their relative sign. For $\eta>0$ the clock factor remains inside the integral. The product $\eta T$ controls the leading relative phase shift for small $\eta$, since $\omega(a)=\Omega+\eta K(1-a^2/R^2)/(2\Omega)+O(\eta^2)$. Transit weights and the small higher-order frequency correction also change. This suggests comparable separation after roughly twice the time when the gradient is halved. It does not assert a universal onset time.

A related *ideal* inverse follows from the formula. When $\omega$ varies strictly monotonically over the penetrated radii, changing variable from $a$ to frequency makes $W_p$ a cosine transform. In the linear model a full signed time series for a single penetrating orbit determines the weighted radial derivative almost everywhere wherever its transit weight is nonzero. The experiment below tests the forward count prediction. Stable inversion from noisy time windows, and access to a signed time series from observations, remain open.

## Nonlinear test and prospective prediction

We reused the two preparations designed in the preceding inverse experiment. The shell solver receives their initial velocities only. It evolves their radii with velocity Verlet and reconstructs enclosed mass by inverting the evolving shell positions. Independent Cartesian RK4 tracer integration uses this mass field. The predictor uses only equilibrium transit quadratures and initial velocities. Both use massless incoming tracers at a fixed deficit $d=0.375$, $\epsilon=10^{-5}$, eight depths and 96 equally spaced launch clocks per group. Clock labels refer to the predicted static pericentre time, so tracers with different journey times start at the appropriate surface time. Window $n$ covers reference times from $n$ to $n+1$ in units of $2\pi/\Omega$ after the impulse. Each bin has its own known incoming population.

The table shows the depth with $p=R\sqrt{0.32}\approx0.566R$. This depth was selected for the prospective test after the 5% experiment exhibited a large contrast there.

| Central density increase | Reference window | Escapes, preparation 1 | Escapes, preparation 2 |
|---:|---:|---:|---:|
| 0 | 1 | 33/96 | 33/96 |
| 0 | 12 | 33/96 | 33/96 |
| 5% | 1 | 35/96 | 35/96 |
| 5% | 12 | 18/96 | 39/96 |
| 2.5% | 1 | 35/96 | 35/96 |
| 2.5% | 12 | 33/96 | 37/96 |
| 2.5% | 24 | 20/96 | 38/96 |

All eight depths have matching counts between uniform preparations in both sampled windows. In the 5% case, refining from 600 to 1,200 radial cells and halving both time steps preserved every count in the two windows. After seeing the 5% result, we recorded the entire 2.5% forecast and announced the focal pair of counts **before** its nonlinear run. All 48 recorded counts matched the subsequent simulation (eight depths, three windows, two preparations). For that case the largest absolute work discrepancy divided by $\epsilon$ was 0.00106, on a characteristic response scale of one. The clocks were deterministically sampled. These figures measure agreement between two calculations of the same model and carry no observational sampling confidence.

The theoretical curve at 5% suggested a temporary closure at this depth. A second forecast selected windows 17 and 25 after inspecting that curve and before integrating those windows. With four times as many sampled clocks, the live calculation gave **0 versus 159 out of 384** in window 17 and **101 versus 164 out of 384** in window 25, matching the separately recorded integers. For preparation 1 the largest sampled scaled kick was 0.1754 in the quiet window and 0.5627 in the reopened window, compared with the fixed deficit of 0.375. Zero is the observed count on the sampled clock grid.

![Comparison of the escape counts over time at the two imposed density gradients](../../figures/live_escape_modes.png)

Lines give the linear count predictions at successive reference windows. Open circles show 96-clock windows independently integrated in the live mass field. Squares denote the later 384-clock checks rescaled to the same vertical axis. The dashed line gives the uniform example at this depth.

## Scope and verification

The source explicitly starts in an engineered radial velocity field. A galaxy with a finite spread of velocities can damp or mix differently. Testing the late separation after widening the source's velocity distribution is the most discriminating next experiment. Pointwise equality of leading responses in the uniform ambiguity construction also does not establish an exactly identical population at all finite amplitudes.

For an order check write $v=q-1$, $q_{tt}=f(q,k)$ and $P=a\partial_a v$. The energy tube with $|v|\le d_q=0.0003$ gives $|v|\le D=\epsilon\max |b|/\sqrt{c}<d_q$, where $q_t(0)=\epsilon b(a)$ and $c$ is a lower bound for $-f(1+v,k)/v$. Let $C_2$ bound $|f_{qq}|$ on the tube and $Y^2=(\omega P)^2+P_t^2$. The differentiated ODE gives $Y'\le(C_2D/\Omega)Y+2K\eta D/(1-d_q)^3$. Hence

$$
\partial_a r \ge 1-D-
\frac{e^{C_2DT/\Omega}}{\Omega}
\left(\epsilon\max|a b'(a)|+\frac{2K\eta D T}{(1-d_q)^3}\right).
$$

Evaluating this sufficient continuum inequality in ordinary floating point gives a lower bound above 0.9776 throughout the runs. The minimum measured adjacent-shell spacing relative to its initial value exceeded 0.9899. The floating-point evaluation is separate from the fixed-time small-amplitude argument. The outer slope of the interpolated radial profile was subtracted at all radii so that the outer shell is exactly stationary.

A first trial integrating straight across the surface kink gave occasional discrepancies between work and endpoint kinetic energy. The production solver locates the first outward step and uses the conserved smooth interior continuation over its terminal substep. Its mechanical energy then equals the energy at the surface. On every production launch the mechanical and work classifications agree. The largest difference in the two scaled excesses is below $6.1\times10^{-9}$.

Cold circular shells and their radial perturbations are established. Contemporary Vlasov–Poisson calculations explicitly distinguish long-lived oscillations and macroscopic damping for other equilibrium families. Phase mixing has also been used for Galactic-potential inference from the shape of a stellar phase-space spiral. Here the proposed observable is the time dependence of first-pass escape counts from two distinct initial preparations. These targeted literature comparisons leave priority for this particular result open. [Landry, Shapiro and Teukolsky](https://adsabs.harvard.edu/pdf/1995MNRAS.276..847L) · [Straub](https://arxiv.org/abs/2405.01235) · [Widmark, Laporte and de Salas](https://arxiv.org/abs/2102.08955)

The [radial velocity dispersion experiment](warm_escape_windows.md) tests the two fixed clock windows with warm-only controls and matched radial spreads.

From the repository root, run `OPENBLAS_NUM_THREADS=1 python3 scripts/check_live_escape_modes.py`. [Solver and quadrature](../../scripts/check_live_escape_modes.py) · [Recorded gradient forecast](../../results/live_escape_modes/forecast.json) · [Recorded window forecast](../../results/live_escape_modes/window_forecast.json) · [All launches and checks](../../results/live_escape_modes/checks.json)
