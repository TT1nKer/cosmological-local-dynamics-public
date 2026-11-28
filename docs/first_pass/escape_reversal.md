# Reversing the dispersion dependence of a first-pass escape window

The question is whether changing just the radial velocity kick can delay both the onset of a quiet interval and its reopening as stellar radial dispersion increases. The previous impulse A gave closure at windows 11 and 6 and reopening at 21 and 14 for the 1% and 3% equilibria, respectively. Here each of those equilibria is reused unchanged. Varying dispersion across the family changes its orbital population, while its density, mass, size and exterior escape barrier stay fixed. The same physical kick acts on every equilibrium. Tracer launches, deficit and clock are exactly those of the [previous experiment](escape_response_dynamics.md).

## Predicting a sign change

For the linear displacement dynamics define $B_{is}(n,\phi)$ as the signed work per unit impulse on a tracer launched at phase $\phi$ in clock window $n$, for initial stellar dispersion $s$ and unit radial basis kick $i$. It is obtained by propagating stellar displacements in their own perturbed gravitational field and integrating the radial force along the static critical tracer orbit. With a common velocity kick $U(r)=\sum_i c_i U_i(r)$, linearity gives

$$
W_s(n,\phi)=\sum_i c_iB_{is}(n,\phi),\qquad
P_s(n)=\max_\phi W_s(n,\phi).
$$

A window closes when $P_s(n)\le0.375$ on the 384 sampled clocks. An initially open window followed by at least two closed windows and then an open window defines the primary gap. Times are in units of the original clock. The coefficients affect how contributions from different radii add. They can therefore change the location of the work minimum, even with the same orbital frequencies and the same escape threshold.

The design uses nine smooth basis functions in $x=(r/R)^2$ with centres $x_i=0.26+0.09i$, width $h=0.065$ and $i=0,\ldots,8$. The actual radial kick is

$$
\Delta v_r(r)=30\epsilon r(1-e^{-(1-x)/0.10})\sum_i c_i
            \exp[-(x-x_i)^2/(2h^2)].
$$

It vanishes at the centre and surface. The search normalizes $\int U^2 dm_0$ to the value for impulse A. At every radius the equilibrium has zero mean radial streaming, so the cross term in the kinetic energy increment vanishes in the continuum. Thus all dispersions receive the same kinetic energy as they received under A.

To target a delayed minimum, one search constructs the first clock harmonic $Z_{is}(n)=2\langle B_{is}(n,\phi)e^{-i\phi}\rangle$. A deep cancellation in the cool model at one epoch and in the warm model at a later epoch imposes two complex conditions $\sum_i c_i Z_{is}(n)=0$. Five real ring weights can meet four real conditions, up to an overall scale and sign. Generic sparse and full nine-ring impulses were also examined. All candidates were ranked with signed work and the escape threshold, first on a subset of phases and then on all 384 phases for the shortlist. Single-harmonic cancellation alone does not establish closure.

The protocol was committed in `0f3480c`. A first coarse-grid candidate, retained in `3162c30`, predicted a gap of 17–27 at 3%. At higher resolutions its work stayed above threshold throughout. We recorded that failure in `a7a3ed3` before running a nonlinear source with either new kick, and kept it as a negative control. The subsequent selection used the two finer endpoint grids simultaneously. No intermediate-width data entered the choice of coefficients. [Protocol](../../results/escape_reversal/protocol.json) · [Rejected coefficients](../../results/escape_reversal/coarse_candidate.json) · [Resolution failure](../../results/escape_reversal/coarse_candidate_check.json)

The selected pulse has five nonzero components and reverses radial direction at approximately 0.678, 0.821, 0.899 and 0.950 times the cluster radius. The common specific kinetic energy increment is $5.57906\times10^{-10}$ in simulation units. The high-grid construction cancels the first harmonic to floating-point precision at window 13 for 1% and 22 for 3%. The selected pulse was frozen in `d75ba79` before the five direct forecasts. [Velocity profile and search statistics](../../results/escape_reversal/profile.json)

The measured effect need not depend on achieving a perfect zero of this harmonic. Write $G_{ij}=\int U_i U_j\,dm_0$. For any change in the nine-ring coefficients with $\|\delta c\|_G\le f\|c\|_G$, the triangle and Cauchy–Schwarz inequalities bound the change of each signed-work sample by $f\|c\|_G\sqrt{B^T G^{-1}B}$. Applying this separately to every phase on both design grids gives two witnesses. For any $f<0.04978$, window 12 remains quiet at 1% and open at 3%, while window 23 remains open at 1% and quiet at 3%, in both discretized linear responses. This is a deterministic work-sign bound within the chosen span. Finite-amplitude sources and the other windows undergo separate tests. [Calculation](../../scripts/check_reversal_design.py) · [Witness bounds](../../results/escape_reversal/design_checks.json)

Linear response in stellar systems is established. What is tested here is the sign of the change in a particular threshold-crossing time under a deliberately designed impulse. [Fouvry & Prunet, *Linear response theory and damped modes of stellar clusters*](https://arxiv.org/abs/2105.01371)

## Forecast fixed before the simulations

Commit `7b49d5c` contains all 53,760 signed phase forecasts. We pushed that commit to the default branch before launching the live-source verification. A clock window is an interval of one reference period populated by 384 launch phases; the statistic is the number above threshold at the first outward passage. At 1%, 1.5%, 2%, 2.5% and 3%, the predicted closing windows are 6, 5, 6, 18 and 18; the predicted first reopened windows are 19, 20, 26, 28 and 27. The preregistered endpoint comparison thus expects a delay of 12 windows at closure and 8 at reopening. It makes distinct, testable predictions at three intermediate widths without requiring strict monotonicity across all five. The lower-resolution predictor also delays both endpoints, although at 2% and 2.5% its quiet interval continues to the edge of the 28-window scan. This motivates a separately recorded 40-window check at those two widths.

Two individual epochs illustrate the sign. At window 12 the high-grid peak signed work is 0.0525 (1%) versus 0.6701 (3%); at 23 the order reverses, 0.6894 versus 0.0724. Each comparison straddles the fixed threshold of 0.375. [Frozen signed forecast](../../results/escape_reversal/forecast_work.json.gz) · [All predicted counts, peaks and intervals](../../results/escape_reversal/forecast.json)

## Nonlinear outcomes

| Initial radial RMS | Frozen close / reopen | Live, 896 cells / 16 eccentric phases | Live, 1,792 / 32 | Live, 2,048 / 48 |
|---:|---:|---:|---:|---:|
| 1% | 6 / 19 | 6 / 19 | 6 / 19 | 6 / 19 |
| 1.5% | 5 / 20 | 5 / 20 | 5 / 20 | — |
| 2% | 6 / 26 | 6 / 27 | 6 / 26 | 6 / 26 |
| 2.5% | 18 / 28 | 18 / 29 | 18 / 28 | 18 / 28 |
| 3% | 18 / 27 | 18 / 27 | 18 / 26 | 18 / 26 |

A dash denotes an unrun grid. The finest 2.5% entry uses the extension. In the 40-window check, both finer grids give 6/26 at 2% and 18/28 at 2.5%, with a single quiet interval in each case. All eight matched unforced controls remain below threshold in all 28 windows; the largest absolute control work is 0.00674 against 0.375. [Primary audit](../../results/escape_reversal/checks.json) · [40-window verification](../../results/escape_reversal/extension_checks.json) Reopening is the first open window after the gap. The 2.5% fine case has zero escapes through window 28; its window-29 reopening comes from the separate 40-window replay. The 1% to 3% delay is 12 windows at closure on all three grids and 7–8 at reopening. At 1.5%, 2% and 2.5% both edges move successively later on both common grids. Across all five dispersions, moving from 1% to 1.5% advances closure by one window, and moving from 2.5% to 3% advances reopening. A single monotonic dispersion law over 1–3% would be inconsistent with these runs.

Across the five widths on the common 1,792-cell grid, 299 of 53,760 phase classifications differ from the signed-work forecasts (0.56%). Relative RMS errors in signed work are 2.62%, 3.03%, 3.87%, 4.58% and 6.31% in order of increasing dispersion. Clock phases were fixed deterministically; these are empirical grid errors.

The rejected coarse candidate supplies an independent negative control. The finer tangent forecast predicted every window open at 3%, with minimum peak 0.4449. The nonlinear control kept every window open, with minimum peak 0.4393 at window 17 and at least 66 escaping phases in every window.

On the finest endpoint grid, actual escape counts are 0 versus 125 at window 12, and 123 versus 0 at 23. The small residual work at the targeted troughs and a one-window timing error at the hottest reopening are retained. The experiment tests existence in this stationary spherical model with a designed radial impulse and a sampled first-passage threshold. The design search does not estimate how frequently real perturbations or other cluster distribution functions produce a reversal.

![Work, the selected radial kick, and the predicted and observed quiet intervals](../../figures/escape_reversal.png)

## Mechanism checks

In the fine-grid linear intervention that deposits each orbit's perturbed mass and samples its feedback at the orbit's initial radius, the 1% and 3% gaps are 6–19 and 7–19. Both reopen at 20 and both have their minimum at 14. With normal radial transport the same grid predicts 6–19 and 19–27, with minima at 13 and 23. The intervention preserves the background eccentric orbits and their tidal coefficients. It ties both perturbing-mass deposition and gravitational sampling to a fixed radius, so it cannot separate their individual effects.

In the fine nonlinear calculations we measure the fraction of the summed local first-harmonic work amplitudes that survives their vector addition across 24 radial intervals. At window 12 that fraction is 1.48% (1% dispersion) versus 15.48% (3%). At window 23 it is 15.02% versus 1.82%. The net oscillatory work therefore cancels at different epochs in the two equilibria. The full signed energy changes at those clocks give escape counts 0 versus 127, then 119 versus 0, out of 384 per width and window. These independent finite-impulse work measurements check the proposed cancellation mechanism directly. At the two endpoints, summing the nine signed basis responses and propagating the completed impulse in a separate tangent run agree to a maximum absolute difference of $3.84\times10^{-15}$ in scaled work.

## Reproduction

From the repository root, use Python, NumPy, SciPy, Matplotlib and a C++17 compiler. The signed archive and JSON summaries contain all 384 phases of each forecast and live verification window. To regenerate the audit and figure using the archived runs:

```sh
export OPENBLAS_NUM_THREADS=1
python3 scripts/audit_escape_reversal.py
python3 scripts/extend_escape_reversal.py --verify
```

To repeat the impulse choice, compute the response of each of nine basis kicks on the two endpoint equilibria. The deterministic search uses seed 20261119. Its output in `tmp/escape_reversal/two_grid.json` can be compared to the committed coefficients. The following commands reconstruct the production analysis with the frozen profile:

```sh
python3 scripts/reverse_escape_tangent.py --level fine --columns --sigmas .01 .03
python3 scripts/reverse_escape_tangent.py --level high --columns --sigmas .01 .03
python3 scripts/design_escape_reversal.py --level high --check-level fine --name two_grid
python3 scripts/check_reversal_design.py --package
python3 scripts/reverse_escape_tangent.py --level fine --tag final --sigmas .01 .015 .02 .025 .03
python3 scripts/reverse_escape_tangent.py --level high --tag final --sigmas .01 .015 .02 .025 .03
python3 scripts/reverse_escape_tangent.py --level fine --tag final --locked --sigmas .01 .03
python3 scripts/reverse_escape_tangent.py --level high --tag selected --proposal results/escape_reversal/coarse_candidate.json --sigmas .03
python3 scripts/run_escape_reversal.py --workers 4
python3 scripts/audit_escape_reversal.py --package
```

The supplementary extension has its own prospectively frozen forecast in `cc6e865`. To reproduce the 40-window check:

```sh
python3 scripts/reverse_escape_tangent.py --level high --tag extended --sigmas .02 .025 --last-window 40
python3 scripts/check_equilibrium_windows.py --levels combined refined --sigmas .02 .025 --modes reversal --route sheet --scan --last-window 40
python3 scripts/check_equilibrium_windows.py --levels fine --sigmas .025 --modes reversal --route sheet --scan --last-window 40
python3 scripts/extend_escape_reversal.py --package
```

During production the local batch process was interrupted after writing the complete 28-window nonlinear fields for the three finest primary runs and the rejected-profile control. We recovered the tracer measurements from those four fields. The [replay routine](../../scripts/replay_escape_field.py) rejects an incorrect frame count or byte length, checks for finite mass values, records the SHA-256 of the field, and compares direct surface energy with integrated work for every launch. The original solver stdout diagnostics for these four runs are unavailable. The archived results identify those four replays. The 40-window rerun of the refined 2% case permits a separate check of its first 28 windows. Other incomplete source fields were excluded.

The original protocol, rejected resolution-dependent solution, selected coefficients and numerical forecast have separate Git records. The nonlinear runs use conservative mass accumulation across all branches of each folded sheet and independently integrate the tracer through the evolving field. In the fine runs the integrator assigns work at each Runge–Kutta stage to one of 24 radial intervals. This can be checked against the predicted cancellation on unperturbed tracer paths.
