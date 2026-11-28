# Does radial velocity dispersion preserve the two escape windows?

19 November 2026. We tested the [cold-source window prediction](live_escape_modes.md) by giving the gravitating matter a bounded distribution of radial velocities. The two epochs, tracer angular momentum, energy and launch clocks were held fixed. All reported escape counts use the full time-dependent gravitational field. The ensembles have deliberately imposed initial conditions.

## Registered experiment

The [protocol](../../results/warm_escape_windows/protocol.json) was committed before the first warm run. Use the 5% central-density enhancement, impulse amplitude $\epsilon=10^{-5}$, $p^2/R^2=0.32$, and initial energy $B-0.375\epsilon$. Count outward crossings with energy above the exterior escape barrier. Windows 17 and 25 each cover one reference period; the 384 launches uniformly sample the original clock within each window. A zero refers to these sampled phases. A surviving closure/reopening requires zero followed by a positive count, agreement under refinement, and threshold margins larger than the measured change in the maximum work.

At initial radius $a$, $m_0(a)=Ka^3[1+\eta(1-a^2/R^2)]$, $K=R^{-3}$, $R=0.4$, $\eta=0.05$ and $v_c^2=m_0(a)/a-a^2$. Add a uniform radial velocity of mean zero and standard deviation

$$
\sigma_r(a)=s\,v_c(a)\frac{1-a^2/R^2}{1-0.32}.
$$

Thus $100s$ is the percentage of circular speed at the reference pericentre. It is a local normalization, rather than a global RMS or percentage of the imposed kick. The perturbation is regular at the centre and vanishes at the edge. The primary preparation keeps the cold angular momentum $j_c(a)=a^2v_c^2$ (here $j$ always denotes **squared** specific angular momentum). The other inputs are the two old mean impulses A and B and a warm-only control with zero mean impulse. The potential is determined by the evolving total enclosed mass.

## Primary results

| Radial dispersion at reference depth | A at 17, of 384 | A at 25, of 384 | Maximum scaled work, 17 / 25 |
|---:|---:|---:|---:|
| 0 | 0 | 101 | 0.176 / 0.563 |
| 0.03% | 0 | 101 | 0.172 / 0.560 |
| 0.10% | 0 | 102 | 0.141 / 0.537 |
| 0.22% | 0 | 100 | 0.324 / 0.614 |
| 0.24% | 7 | 91 | 0.399 / 0.649 |
| 0.30% | 65 | 106 | 0.664 / 0.779 |
| 1.00% | 179 | 179 | 8.123 / 6.544 |

These are production fine-grid values for the radial-only preparation. The two intermediate widths resolve a change in the window-17 classification between 0.22% and 0.24%. They do not establish monotonicity or a universal critical dispersion. The scaled escape threshold is 0.375. At 0.30% halving the fine time increment changed one boundary-phase label in window 25 (105 rather than 106). The distinction between a closed and an open window survives separate spatial, temporal and velocity-quadrature refinements.

The warm-only control already ejects 145/384 and 79/384 at 0.30%, and 179/384 in both windows at 1%. Adding radial kinetic energy to a circular-orbit equilibrium with unchanged angular momentum excites a collective readjustment. It can hide the original response. At 0.30% subtracting the matched control work at each launch phase leaves a maximum below threshold in window 17 and above it in window 25. That subtraction diagnoses the effect of the preparation and has no interpretation as a measured escape count. At 0.10% the unforced control ejects zero in both windows. Preparation B remains open at both epochs throughout the primary scan.

## A transfer prediction

Symmetry of the initial spread cancels the linear-in-width mean perturbation. At fixed times the leading warm-background force is expected at order $s^2$, whereas the deliberately imposed coherent signal is of order $\epsilon$. We tested the resulting competition by predicting scaled work with the cold A waveform plus the matched unforced waveform at $s=0.0003$, multiplied by $(s/0.0003)^2\epsilon_0/\epsilon$. This approximate template ignores changes in the induced coherent waveform and higher orders. Its first window-17 threshold is near $s=0.00233$ at the original amplitude. This motivated the two intermediate widths.

Before computing a fourfold stronger impulse we recorded predictions for widths 0.44% and 0.48%, twice the two original widths. With direct stream-to-stream forces the lower width gave **0 / 106** escapes in windows 17 / 25, and the upper gave **5 / 103**. The template predicted **0 / 97** and **8 / 87**. It transferred the open/closed distinction; the integer errors reach 16. This is a finite test of the proposed scaling, without a precision determination of a critical exponent. [Supplementary forecast](../../results/warm_escape_windows/supplement.json)

## Controlling the initial velocity distribution

At fixed local density and radial velocity marginal, the first supplementary preparation changes the mean squared angular momentum to give instantaneous pressure balance. Write $F=m_0'(a)$, $w=v_r$ and $D=j-j_c(a)$. In the unperturbed potential $\dot w=D/a^3$ and $\dot D=-j_c'(a)w$ at radius $a$. The radial momentum equation for zero mean radial velocity gives $\langle D\rangle=a^3(F\sigma_r^2)'/F$. This moment condition alone allows substantial transients. At 0.30% it gave A counts 157 / 127 and control counts 140 / 147 on the fine mesh.

A second preparation also balances the leading mixed moment. At zero coherent impulse,
$$
\partial_t [F\langle wD\rangle]=
-\partial_a[F\langle w^2 D\rangle]+F\big[\langle D^2\rangle/a^3-j_c'(a)\langle w^2\rangle\big].
$$
Since $j_c'(a)=a^3\kappa^2$, choose $\operatorname{Var}(D)=a^6\kappa^2\sigma_r^2$, $\operatorname{Cov}(w,D)=0$, with the same Jeans mean. For $z$ uniform on $[-1,1]$, take $w=\sqrt3\sigma_r z$ before adding the coherent kick and add either sign of $a^3\kappa\sigma_r\sqrt{3(1-z^2)/2}$ to $D$, with equal weights. This preserves the radial marginal exactly. The mixed-moment residual begins at fourth order in width for this symmetric control. These moment constraints do not construct an exact stationary distribution. The test directly evolves the resulting gravitational field. [Prediction recorded before the balanced runs](../../results/warm_escape_windows/balanced_prediction.json)

At 0.30% dispersion, balancing both moments restored the A window pattern: **0 / 105 of 384** on the fine grid. The warm-only control gave 0 / 0; its peak scaled work was below 0.0001 in both windows. At 1% the balanced A preparation gave **0 / 122**, compared with **179 / 179** for radial spread alone. The balanced warm-only control still gave 0 / 0 at 1%. Thus two sources with the same radial velocity distribution and coherent kick can give different qualitative outcomes. In these preparations the background response to how the velocity spread is established matters at least as much as the width itself.

![Window counts with dispersion and with different tangential preparations at the same radial dispersion](../../figures/warm_escape_windows.png)

## Force calculation and checks

Each quadrature node in the initial radial velocity carries a continuous radial mass profile. Streams at different velocity nodes may interpenetrate. Each stream's characteristics conserve its assigned squared angular momentum. At each spatial radius, summing the enclosed mass over streams gives the evolving source force. The fixed outer edge is populated by stationary edge labels with zero dispersion. A positive Jacobian within each stream is required to invert radius to initial mass label. The code checks all adjacent labels at every source step and stops on a fold. This is a numerical check, not a continuum existence proof.

The source advances with velocity Verlet. One force route reconstructs a common radial mass grid while treating the reference stream's enclosed mass exactly at its own label. The independent route inverts every other stream directly at each target radius. Both tabulate the resulting full mass for the previously validated Cartesian tracer solver. The latter classifies at the first outward crossing and independently compares work with mechanical energy. Width zero reproduces both archived cold count pairs. A preliminary linear mesh interpolation failed this check for the reopened cold count (114 instead of 101); the error, fix, and pilot outputs are retained. The production primary grid-inversion results at 0.30% and 1% also have direct-force checks. Each primary coarse/fine classification was compared with the threshold margin. The fine run used 1,024 radial cells, nine Gauss–Legendre velocity nodes, source step 0.002 and tracer step 0.0005. The balanced preparations use two squared angular momenta per velocity node. Actual phase labels are shared across all comparisons.

Some supplementary runs using the common force mesh developed severe sheet compression or folded, particularly for the stronger impulse and the balanced preparations. Those failures prompted direct evaluation of inter-stream forces for these comparisons. Strong-impulse and balanced results cited here use the direct route. The single Jeans-mean-only run at 1% with impulse A developed a very small minimum spacing on the fine common mesh; a direct-force rerun recovered the same 196 / 194 counts with a minimum relative spacing of 0.908, and replaces the compressed run in the production archive. Stronger or broader perturbations may require a solver that continues through folds of individual sheets. The fourfold-amplitude template captures only the qualitative boundary shift in this tested range.

The added physical assumption is a cold angular-momentum law in the primary runs, followed by the two explicitly specified alternative angular-momentum preparations. An exact stationary warm stellar distribution, random survey selection and self-gravity of the escaping component would be different tests. These counts describe synthetic tracer launches. A study comparing shell, Vlasov and N-body solvers illustrates why controlling phase-space sampling is important in self-gravitating collisionless systems. [Phase-space structure analysis of self-gravitating collisionless spherical systems](https://doi.org/10.1051/0004-6361/201833460)

The [stationary orbit-superposition experiment](equilibrium_escape_windows.md) subsequently tested the same fixed windows with velocity dispersion present in a self-consistent equilibrium before the impulse.

## Reproduce

From the repository root with a C++17 compiler, NumPy, SciPy and Matplotlib:

```sh
OPENBLAS_NUM_THREADS=1 python3 scripts/check_warm_escape_windows.py --suite --workers 2
OPENBLAS_NUM_THREADS=1 python3 scripts/summarize_warm_escape_windows.py --package
```

To verify the archived results and regenerate the figure without running the orbits, execute the second command without `--package`. Per-run working files are stored in `tmp/warm_escape_windows/runs/`. [Counts, peak work and diagnostics](../../results/warm_escape_windows/checks.json) · [All phase-resolved work values](../../results/warm_escape_windows/phase_work.json.gz) · [Initial interpolation check](../../results/warm_escape_windows/interpolation_pilot.json)
