# Why the escape window moves in a stationary warm sphere

We examine the same stationary spherical cluster, the same radial impulse A and the same massless first-pass tracers as in the [equilibrium experiment](equilibrium_escape_windows.md). Only the distribution of stellar orbits changes. Dispersion means the radial RMS speed of the *source stars* at the reference pericentre, divided by the local circular speed. Each of 28 windows contains 384 possible tracer launch phases. A phase escapes when its energy gain in units of the impulse exceeds 0.375. The equilibrium mass profile, the static exterior barrier and the inward launch energy are held fixed.

The 1%, 2% and 3% nonlinear scans were already known. We [registered 2.5% and the evaluation rules](../../results/escape_response_dynamics/protocol.json) in `3e93b95`. In `d6524b3` we committed both the [numerical forecast](../../results/escape_response_dynamics/forecast.json) and [all 10,752 signed predictions](../../results/escape_response_dynamics/forecast_work.json.gz). Only then did we start the finite-impulse 2.5% source/tracer runs. No count, threshold, frequency, phase offset or timing parameter was fitted to nonlinear simulations. A variance interpolation of the older 2% and 3% signed work was recorded in the same commit as a separate benchmark.

## From the equations of motion to an escape forecast

Write the radial orbit in the known equilibrium potential as $r_0(a,t)$, with $j$ its squared specific angular momentum and $a$ the mass label. A phase stream carries $w_\ell\,dm_0(a)$, including the circular residual with its own map from label to radius. For an initial radial velocity increment $\epsilon U(r)$ write $r=r_0+\epsilon\xi+O(\epsilon^2)$. Differentiating the enclosed mass $M(<r)=\sum_\ell w_\ell\int \mathbf1_{r_\ell(a)<r}\,dm_0(a)$ and the radial acceleration gives

$$
\begin{aligned}
\delta M(r,t)&=-\sum_\ell w_\ell\int m'_0(a)\,\xi_\ell(a,t)\,
                  \delta_{\rm D}(r-r_{0\ell}(a,t))\,da,\\
\ddot\xi_\ell&=\left[-3j_\ell/r_{0\ell}^4-\Phi''_0(r_{0\ell})\right]\xi_\ell
                 -\delta M(r_{0\ell},t)/r_{0\ell}^2,\\
\xi_\ell(0)&=0,\qquad \dot\xi_\ell(0)=U(r_{0\ell}(0)).
\end{aligned}
$$

Here $G=1$ and the static potential includes the external tide. The negative sign in $\delta M$ means that an outward displacement removes material from the enclosed sphere. In a warm equilibrium a star samples the field at different radii as it moves and contributes its own displacement at those same moving radii. This is the explicit coupling between velocity dispersion and the time-dependent gravitational force.

Define $H=-\delta M/r^3$, so the perturbing radial force per unit impulse is $rH$. Along the static critical tracer orbit, let $\tau_p(r)$ be the one-way time from its pericentre $p$ to radius $r$. For a tracer whose unperturbed pericentre time is $T$, the incident and outgoing legs sample each layer at different times. The first-order work is

$$
 W(T)=\int_p^R r\,[H(r,T+\tau_p(r))-H(r,T-\tau_p(r))]\,dr.
$$

This follows by integrating force times radial displacement on the two legs. The entry deficit is $0.375\epsilon$; perturbing the tracer trajectory in the work term first affects $\Delta E$ at order $\epsilon^2$ for a regular transit. The exterior is static with the same mass; an above-barrier tracer on its first outward crossing can pass the exterior saddle. The production calculation sums this integral on the full evolving spherical field for every clock. The leading order is in impulse amplitude, with the background dispersion retained at its specified finite value.

A numerical cross-check sets the eccentricity to zero. Shell displacements then oscillate at $\omega_c^2(r)=M_0(r)/r^3-4$ in these units. Comparing the coarse tangent solution against the independent analytic cold-shell transit integral at all 10,752 phases gives RMS 0.00174 and largest absolute discrepancy 0.00289 in scaled work.

## Which part of the dynamics advances the clock?

1. **The free orbital clocks barely change.** At fixed guiding radius the eccentric orbit's exact radial frequency is $\pi\sqrt{B(x_3-x_-)/2}/\mathcal K(m)$, with the roots and elliptic parameter given in the [equilibrium construction](equilibrium_escape_windows.md). From 1% to 3% the largest fractional frequency change on 10,001 guiding radii is $7.25\times10^{-6}$ or less. At the reference label the change is negative. This comparison alone cannot rule out all effects of redistributing orbit weights.
2. **Fixing the radii at which perturbed gravity acts almost removes the timing shift.** In the linear equations we retain each unperturbed eccentric orbit, its initial kick and its time-dependent tidal coefficient. We deposit each mass displacement at its initial radius and use the corresponding gravitational force at that radius for feedback. The tracer samples this same modified Eulerian field. With all other inputs and the numerical resolution fixed, the quiet intervals at 1%, 2.5% and 3% are 14–22, 14–22 and 14–23. Allowing the gravitational response to follow each moving orbit gives 11–20, 7–15 and 6–13 on this grid. This intervention changes both deposition and sampling together. Their separate contributions are unresolved.
3. **Large local work contributions cancel and recover.** Divide the transit into 24 radial intervals and take the complex first clock harmonic $z_i=2\langle W_i e^{-i\phi}\rangle$ in each. At 2.5% on the finest tangent grid, $\sum|z_i|$ changes from 4.44 at window 1 to 4.23 at 11 and 3.46 at 25. The surviving fraction $|\sum z_i|/\sum|z_i|$ is respectively 17.9%, 0.60% and 38.5%. Near the middle of the gap the layers remain active but their work cancels almost completely. Later the contributions add more coherently despite the smaller sum of individual amplitudes. The minimum peak moves from window 16 at 1% to 11 at 2.5% to 9 at 3%. The harmonic describes the cancellation; the escape classifications use the full waveforms. For example, at window 15 the finest first-harmonic amplitude is 0.400 while the actual signed work peaks at 0.377.
   A separate bookkeeping pass through the **fully nonlinear tracer orbits** assigns all four Runge–Kutta work increments to their instantaneous radial bins. It gives surviving fractions **17.8%, 0.92% and 37.9%** at the same windows. The corresponding sums of local amplitudes are 4.46, 4.24 and 3.59. Bin sums recover the signed work for every tracer to $7.0\times10^{-15}$; the recorded total for every phase is bit-identical to the original fine nonlinear run. This directly checks that the cancellation survives both finite-amplitude source evolution and deflection of the tracer trajectories.
4. **Local phases and magnitudes both matter.** As a diagnostic, combine the 2.5% bin phases with the 1% magnitudes at the same window, then do the converse. On the common fine grid both artificial combinations give their smallest net harmonic at window 14. The complete 1% and 2.5% responses have their minima at 16 and 11. At 3% the two hybrids give 12 and 22, while the complete response gives 9. These swaps are algebraic decompositions of a measured harmonic and do not describe self-consistent sources.

### A local sign calculation

A simple approximation explains why fine radial features can advance relative to broad ones. Freeze the coefficients in a patch large compared with an epicycle, approximate the background excursions by $b\cos(\kappa t+\theta)$, and consider a Fourier component of wavenumber $k$. Here $\kappa^2=3j_c/r^4+\Phi''_0$ is the free epicyclic frequency squared, $D=M'_0/r^2=4\pi\rho_0$, and $\kappa^2-D=\omega_c^2$. A spatially coherent field sampled at two times separated by $u$ picks up the phase average

$$
\left\langle e^{ik[r(t-u)-r(t)]}\right\rangle_\theta
  =J_0(2kb\sin(\kappa u/2)).
$$

Average also over excursion amplitudes, including zero for the circular component. For small $kb$, the factor is $1-x(1-\cos\kappa u)+O(\langle(kb)^4\rangle)$ where $x=k^2\sigma_r^2/\kappa^2$ and $\sigma_r^2=\kappa^2\langle b^2\rangle/2$ in the patch. The displacement Green function is $\sin(\kappa u)/\kappa$. Its causal frequency transform, multiplied by the phase average and closed with self-gravity, gives to this order

$$
 1=D\left[\frac{1-x}{\kappa^2-\omega^2}
              +\frac{x}{4\kappa^2-\omega^2}\right],\qquad
 \omega^2 \simeq \omega_c^2 + \frac{3D}{3\kappa^2+D}\,k^2\sigma_r^2 .
$$

The leading correction is positive on this cold collective branch and depends on radial scale. Thus different spatial components can shift their relative phase as dispersion increases, even when the bare orbital frequencies barely move. This local argument neglects curvature changes across an excursion, gradients and finite boundaries. The sign alone cannot predict an earlier minimum for any chosen waveform. The spherical displacement equation, actual impulse profile and tracer work determine the direction and size for this experiment. Linear response of stellar clusters has an established literature. Fouvry and Prunet study an isotropic isochrone cluster and a different mode and observable. [Fouvry & Prunet (2022)](https://arxiv.org/abs/2105.01371)

## Prediction versus nonlinear simulation at 2.5%

| Calculation | Cells / eccentric phases | Zero-count interval | First reopened window | Count in 15 | Count in 17 | Count in 25 | Peak in 15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Frozen dynamics forecast | 2,048 / 48 | 7–14 | 15 | 13 | 102 | 157 | 0.376756 |
| Live, fine | 896 / 16 | 7–15 | 16 | 0 | 103 | 162 | 0.374762 |
| Live, radial refinement | 1,344 / 16 | 7–15 | 16 | 0 | 102 | 160 | 0.369874 |
| Live, combined refinement | 1,792 / 32 | 7–14 | 15 | 23 | 104 | 160 | 0.380886 |
| Live, finest | 2,048 / 48 | 7–14 | 15 | 19 | 106 | 161 | 0.378913 |

All four independently evolved resolutions reproduce the onset of closure. Both jointly refined runs reproduce the forecast reopening and the binary classification in all 28 windows. Two lower-resolution runs put reopening one window later. The frozen calculation itself flagged the boundary: its four tangent grids gave window-15 peaks between 0.3713 and 0.4077 with a 0.375 threshold. The two highest tangent resolutions predicted 0.37665 and 0.37676 there. Exact counts are integers on a fixed grid of launch times; a small energy error can switch several labels near a maximum. For example the highest resolution has 19 escaping phases in window 15 against 13 predicted. At windows 17 and 25 the finest simulation exceeds the forecast by four phases each.

Across all 10,752 clocks, the finest nonlinear solution disagrees on 110 individual escape labels (1.02%). Its signed-work RMS error relative to the RMS live signal is 6.63%. At this resolution the dynamics forecast misses by an average of 2.71 counts per window, compared with 4.93 for the preregistered variance interpolation; the dynamics forecast has the smaller mean count error on each of the four grids. The interpolation predicts reopening at 16. Fine and finest unforced controls have zero escapes in every window; maximum absolute scaled work is respectively 0.00446 and 0.00109. In the finest window-15 control it is 0.00094. All comparisons use signed total work with the original threshold and no control subtraction. The independent mechanical energy at the surface and the integrated work give identical escape decisions in the verification runs.

![Prospective peak work, threshold detail at window 15, and radial cancellation](../../figures/escape_response_dynamics.png)

The controlled result concerns the first transit of the specified tracer family in a spherical cluster supported mainly by tangential motion, with a static exterior tide and a specific impulse profile. It explains the moving window in a self-consistent collisionless example. The direction of motion of a cancellation minimum depends on the relative phases and weights in the work integral; extrapolation to another impulse, an isotropic cluster or an observed star cluster would require a fresh prediction.

## Reproducing the test

The archived [forecast](../../results/escape_response_dynamics/forecast.json), [signed data](../../results/escape_response_dynamics/verification.json.gz) and [audit](../../scripts/audit_escape_response.py) suffice to regenerate the comparisons and the figure with Python, NumPy, SciPy and Matplotlib. Run from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1
python3 scripts/audit_escape_response.py
```

For fresh source and tracer integrations a C++17 compiler is required. These commands reproduce the inputs of the audit and the forecast refinements. The original protocol and forecast commits fix the chronology of the held-out test.

```sh
python3 scripts/predict_escape_response.py --level coarse --sigmas 0 .025
python3 scripts/predict_escape_response.py --level fine --sigmas .01 .02 .025 .03
python3 scripts/predict_escape_response.py --level fine --sigmas .01 .025 .03 --locked
python3 scripts/predict_escape_response.py --level high --sigmas .025
python3 scripts/predict_escape_response.py --level extra --sigmas .025
python3 scripts/check_equilibrium_windows.py --levels fine refined --sigmas .025 --modes control A --route sheet --scan
python3 scripts/check_equilibrium_windows.py --levels radial combined --sigmas .025 --modes A --route sheet --scan
python3 scripts/check_equilibrium_windows.py --levels fine --sigmas .025 --modes A --route sheet --scan --work-bins 24
python3 scripts/audit_escape_response.py --package
```

The [tangent integrator](../../scripts/linear_orbit_response.cpp) advances the unperturbed orbits and their first variations with velocity Verlet. It uses inverse monotone *unperturbed* stream maps for the perturbed mass. The finest predictor uses 2,048 radial cells, 48 eccentric phases plus the circular component and step 0.001. The [independent finite-source solver](../../scripts/evolve_warm_escape_source.cpp) advects gravitating mass cells at finite impulse, retains multiple branches of folded sheets and drives live tracers through the resulting force. The two computations share the equilibrium specification, kick and launch clocks. They calculate the perturbed forces and the tracer work by different methods.

The [equal-energy impulse experiment](escape_reversal.md) uses the same equilibria to test whether the timing shift can reverse.
