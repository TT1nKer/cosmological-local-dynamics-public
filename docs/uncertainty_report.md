# Retention under evolving masses and external forces

Executed cycles 3–4, 2026-11-06. This report separates analytical sufficient
conditions, measured numerical coverage, and physical interpretation.

## 中文摘要

这两轮把问题从“某一条理想轨道是否束缚”推进到：**当初始状态、质量和外界引力
都有指定误差时，能否保证整个允许集合在给定时间内留在指定区域？**

在同一组 1,024 个模拟样本上，组合误差场景的可确认数量由简单独立上界的 73 个
增至 266 个。更重要的改进来自把能量与角动量合并，并保留扰动力对半径的依赖。
在完整邻近天体引力模型的长时间场景中，可确认数量由 33 个增至 658 个；这说明
之前的大量“无法判断”来自上界过于保守，并不意味着实际不稳定。

三组实验共检查 47,722 个正候选不等式，全部通过 128 位 Arb 区间算术复核。
1,842 条扰动检验轨道没有违反对应判据，另有 18 条独立积分器交叉检查。
这些是模型内的数学和数值结果，不能解释成真实星系的留存比例。邻近天体路径、
未来最小距离、质量误差和质量损失预算仍是给定条件；尚未由观测或自洽模拟推出。

目前最有价值的成果是一个可复现、能明确表达“不知道”的充分判据工具。
尚未证明方法原创性，也没有完成与现有天体物理软件的性能比较。

## Defined experiment and population

The reference model is a smooth spherical Plummer excess mass in the earlier
flat dust+Lambda background. Scale s=.05, mass m=1.0156590782315549, and the
retention radius is 1 in reference units. For a reference mass of 10^12 solar
masses, one length unit is 1.11391 Mpc and one time unit is 17.52836 Gyr.
These conversions do not imply that the mock is a calibrated galaxy model.

The same 1,024 states are used throughout, with seed 20261107. Positions are
sampled from the isolated Plummer mass distribution conditional on .25<r<.8.
Velocity directions are isotropic; `(v/v_escape)^2` has Beta(3/2,9/2)
distribution. This follows the established isolated Plummer distribution
function, as documented by [galpy](https://docs.galpy.org/en/stable/reference/dfplummer.html).
Adding cosmological acceleration and tides makes this initial population
nonequilibrium. Counts characterize this designed population only.

Every positive result means containment in a specific annulus, entirely inside
r=1, for all histories and initial states satisfying the declared budget.
Failure means **unproved**, not escape. A trajectory crossing r=1 means exit
from the requested region within the finite horizon, not asymptotic escape.

## Evolving mass and tides

The first experiment uses nominal K0=diag(-.015,-.015,.03). Mass uncertainty,
total negative mass variation, independent state-error balls, tidal amplitude,
and integrated tensor variation are budgeted separately. Relative energy
referenced to the outer sphere cancels the harmful overestimate associated
with monotone mass growth. An inner exclusion can limit work from mass loss.

Two sufficient conditions were implemented: one bounds tensor variation, the
other bounds force amplitude without a frequency restriction. Their union is
useful because neither uniformly dominates. The `separate` baseline deliberately
bounds absolute energy and the future barrier independently; it is not claimed
to be an optimal or published algorithm.

| Scenario | Separate baseline | Relative energy + variation | Amplitude bound | Union |
|---|---:|---:|---:|---:|
| Ideal | 837 | 837 | 837 | 837 |
| Up to 50% monotone growth | 588 | 837 | 837 | 837 |
| Up to 5% total mass loss | 360 | 447 | 447 | 447 |
| Up to 10% total mass loss | 34 | 92 | 92 | 92 |
| 1% state errors | 817 | 817 | 817 | 817 |
| ±10% initial mass | 664 | 773 | 773 | 773 |
| Slow rotating tide | 815 | 815 | 755 | 815 |
| Fast rotating tide | 715 | 715 | 755 | 755 |
| Small combined budget | 501 | 626 | 605 | 626 |
| Moderate combined budget | 73 | 266 | 206 | 266 |
| Moderate budget, T=5 | 33 | 165 | 23 | 165 |

Except for the final row, T=1. The moderate budget has initial mass at least
.9m, mass at most 1.3m, total loss at most .05m, position and velocity ball
radii 1% and 2% of their nominal norms, tidal norm .03, and tensor variation
bound .12T. All configurations are in `scripts/run_uncertainty.py` and
`results/uncertainty/summary.json`; these are chosen stress budgets, not measured
errors. A denser search on 48 near-margin cases gained 12 classifications and
lost none. Reported coverage is therefore a lower estimate of what these
conditions can establish, not a globally optimized maximum.

![Coverage under specified uncertainty](../figures/uncertainty_coverage.png)

## Full companion force and two useful refinements

The next experiment sets K0=0 and uses the full differential point-companion
force in the accelerated host frame. No quadrupole truncation is used. A
companion of reference mass ratio mu, always farther than d, gives the sharp
uniform bound on the candidate sphere r<=b:

`|f| <= epsilon_b r`, with `epsilon_b=mu(2d-b)/[d²(d-b)²]`.

Using the full angular momentum instead of an arbitrary component improves
rotation invariance and coverage. Combining energy and angular momentum in
`G=E-L²/(2b²)-Phi(b)+alpha_cap*b²/2` gives a further refinement. The largest
improvement comes from retaining r in the work estimate: high speeds near
the centre coincide with small differential force there. The resulting
first-crossing proof avoids taking these maxima at unrelated positions.
The complete argument is in [the derivations](uncertainty_derivations.md).

| Scenario (mu,d,T) | Sharp force, separate work/torque | Joint G, square-root bound | Joint G, radial work bound |
|---|---:|---:|---:|
| Isolated (0,10,1) | 878 | 878 | 878 |
| Far companion (1,10,1) | 872 | 872 | 876 |
| Near companion (1,3,1) | 608 | 638 | 830 |
| More massive companion (10,5,1) | 426 | 455 | 793 |
| Near companion, longer (1,3,5) | 33 | 40 | 658 |
| Near companion + state/mass errors | 481 | 497 | 738 |
| Same errors + possible mass loss | 81 | 89 | 311 |

All rows have 1,024 states. The error scenario uses independent 1% position
and velocity balls and mass range [.9m,1.1m]. The evolving scenario allows mass
up to 1.3m and total negative variation .05m. The radial comparison dominates
on these measured grids; this is not a theorem that it dominates every other
possible comparison. The simpler companion experiment also compared Hessian
and sharp force bounds; full results are preserved in `results/companion/`.

![Companion comparison](../figures/companion_coverage.png)

## Attempts to falsify the result

| Evidence | Executed outcome | What it establishes |
|---|---|---|
| Rotating tensors with varying mass | 640 trajectories, no certificate violations | Challenges frequency, torque, mass loss and growth |
| Trace-free tensors injecting positive energy | 236 trajectories, no violations | Challenges the amplitude-only estimate |
| Full companion force, comoving and flyby paths | 704 trajectories, no violations | Checks the nonlinear force envelope without multipole truncation |
| Added maximal joint-work and energy-work forcing | 262 trajectories, no violations | Targets weak positive margins and newly covered states |
| Independent Radau integrations | 18 cases, no exit disagreements; maximum radial-extremum difference 9.57e-10 | Numerical cross-check, not a global solver error bound |
| Arb arithmetic on fixed positive candidates | 30,131 + 9,038 + 8,553 = 47,722; all strictly positive | Encloses arithmetic in the stated sufficient inequalities |
| SymPy Cartesian differentiation | Joint work/torque identity vanishes exactly | Independent algebraic consistency check |

The 704 companion trajectories are reused for 1,408 checks against the two new
annulus families; they are counted once above. Most recently added stress
trajectories deliberately select small positive margins and gains over the
older bound. The maximal instantaneous joint-work force is a mathematical
disturbance, not an independently evolving point companion.

The largest recorded energy-work residual in the full companion batch is
1.80e-8; in the new targeted batch it is 9.00e-10. The smallest positive new
candidate margin is 4.945e-4. These residuals support the numerical checks but
are not certified trajectory-error bounds. Arb separately recomputes the
inequalities at 128-bit precision with exact binary64 inputs. It does not
machine-check the proof or validate the astrophysical assumptions. See the
[official arithmetic documentation](https://python-flint.readthedocs.io/en/latest/arb.html).

## Interpretation, prior art and next decision

The data support a narrower conclusion than a new binding law: correlated
energy, torque and spatial force bounds substantially reduce avoidable
conservatism in this model. There is still no observation-based error budget,
self-consistent halo response, or independent software performance comparison.
The companion distance bound is an assumption about its entire future, not
something inferred merely from its present separation.

Energy/angular-momentum forbidden regions are established celestial mechanics;
[Petit, Laskar & Boué (2018), §2.1](https://arxiv.org/html/1806.08869v1) gives a
modern primary exposition of the Hill framework. Their global invariants and
no-close-encounter conclusion differ from the driven tracer containment proved
here. General disturbance/barrier methods, Boosted Potential, and tidal heating
also predate this work. These distinctions justify a focused comparison,
not an originality claim.

The next concrete question is whether a physically specified **decaying**
environment can recover an all-future bound without exact symmetry. The work
and torque estimates suggest using an integrated force budget instead of
epsilon*T. This is a hypothesis at the endpoint of this report, not an executed
infinite-time result. Broader applicability still needs self-consistent
environmental inputs and comparison with established methods.

**Subsequent result:** this next question was executed in
[cycle 5](recession_report.md). Its all-future conclusion has stronger
recession assumptions than the finite-time conditions reported here.

## Reproduction

Install `.[test,validation]`, then run, in order:

```bash
python scripts/run_uncertainty.py > results/uncertainty_run.log 2>&1
python scripts/validate_uncertainty.py > results/uncertainty_validation.log 2>&1
python scripts/run_companion.py > results/companion_run.log 2>&1
python scripts/run_coupled.py > results/coupled_run.log 2>&1
python scripts/plot_uncertainty_comparison.py
python -m pytest -q
```

Recorded main runtimes were 270.9 s, 3.4 s, 136.2 s and 86.0 s respectively.
Scripts do not use network access. Raw states, all candidate margins, budgets,
challenge results and validation intervals are retained, including negative
and unproved outcomes.
