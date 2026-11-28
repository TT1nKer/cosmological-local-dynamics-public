# Second cycle: mass profiles, tidal uncertainty, and limits of future-fate proofs

Executed locally on **2026-11-06**. This follows the [first report](report.md).
Model derivations and their assumptions are in
[environment_derivations.md](environment_derivations.md).

## 中文摘要

- 21 组质量模型都找到了“同能量、不同命运”的轨迹对；但上轮那组具体初值很脆弱。保持总质量不变、仅将点质量改为小尺度 Plummer 分布，出发位置的引力改变约 **0.0624%**，就会使原本束缚的那条轨迹逃逸。这说明需要区分效应本身与某组初值的稳健性。
- 三维潮汐扫描的 288 个指定状态中，**10 个确认束缚、123 个确认逃逸、155 个未判定**。把其中 32 个未判定样本延长到四倍时长后，仍全部未判定。不能将它们当作永远束缚。
- 据此增加了有限时长判据：明确限制潮汐误差，并估计这段时间内最多损失多少角动量。在一个已记录的状态上，即使允许任意方向、范数不超过 `1e-4 H_Lambda²` 的恒定对称潮汐误差，仍得到 `Delta tau=60` 的束缚充分条件；12 个不同扰动方向的数值挑战全部通过。
- **31 项测试通过。** 这是理想化模型中的方法实验，尚未完成区间数值验证、现实环境校准或原创性证明。潮汐束缚判断与一般屏障证明均有明确前人工作。

## Evidence and experimental design

**Established ingredients:** finite-mass Plummer/Hernquist profiles, a linear
tidal acceleration tensor, nonautonomous energy accounting, and centrifugal
barriers. **Derived here:** explicit sufficient conditions used by this code,
including a finite-horizon torque budget. **Measured here:** the tables below,
independent-coordinate controls, and tolerance tests. **Interpretation:** which
direction might yield a useful research contribution; that is not established
by the experiments alone.

All experiments keep the first cycle's reference mass, length and time units.
For `M_ref=10^12` nominal solar masses, `R_ref=1.11391 Mpc` and one unit of tau
is `17.5284 Gyr`. Thus tau=20 and 80 are roughly 351 and 1,402 Gyr. These are
long model integrations, not realistic forecasts that a fixed halo and tide
will persist for those durations.

The common launch radius is `.49`, radial velocities are `±.05`, and J denotes
**squared** angular momentum. The extended-profile scale is
`s=.01,.03,.05,.1,.2`. For each shape we either keep total excess mass equal
to one or match enclosed excess mass at `.49` to one. Background matter is
not counted twice. No observational data or self-consistent mass evolution
are used.

## 1. The phase effect survives; the original example is fragile

At the original `J=.46`, selected outcomes are:

| Profile and normalization | Total mass / M_ref | Inward launch | Outward launch |
|---|---:|---|---|
| Point mass | 1 | Escape | Bound |
| Plummer s=.01, equal total mass | 1 | Escape | Escape |
| Plummer s=.05, equal enclosed mass at launch | 1.015659 | Bound | Bound |
| Hernquist s=.01, equal enclosed mass at launch | 1.041233 | Bound | Bound |

The compact Plummer example has `M_enc(.49)=.9993755854`. Its launch gravity
is only 0.06244% smaller than the point-mass value. Nevertheless, the original
outward orbit was already very close to a separatrix. Sensitivity at that
chosen state does not imply a large generic effect throughout a halo.

To test whether the mechanism itself disappears, vary J with radius and
radial-speed magnitudes held fixed. Each of 42 launch families was first
sampled at 41 broad-grid J values. All showed one bound-to-escape transition
on that grid. Refinement kept certified endpoints; an unresolved midpoint
stopped refinement rather than being assigned a fate. Maximum final bracket
width was `1.73e-9` in J. These are numerical brackets, not interval-arithmetic
proofs of unique transitions or of every intervening parameter value.

| Profile | Inward transition J, approximately | Outward transition J, approximately |
|---|---:|---:|
| Point | .457789034 | .460223591 |
| Plummer s=.01, equal total mass | .457529808 | .459962972 |
| Plummer s=.05, equal enclosed mass | .460442558 | .462799216 |
| Hernquist s=.01, equal enclosed mass | .461653083 | .463973815 |

All **21 configurations** retain an observed interval between the transitions.
The inferred widths range from `.0014994` to `.0031634` in J. At the midpoint
of each interval, both opposite-velocity states were independently integrated
in Cartesian coordinates: all **42** classifications agree with the radial
solver. Eighteen tighter boundary measurements have overlapping baseline
brackets. This supports the limited conclusion that the opposite-fate
mechanism is not an artifact of a singular point centre. It does not establish
a universal law for every mass profile or launch family.

![Profile-dependent phase windows](../figures/profile_sensitivity.png)

Source data: [profile_pair.csv](../results/environment/profile_pair.csv),
[phase_boundaries.csv](../results/environment/phase_boundaries.csv),
[Cartesian controls](../results/environment/profile_cartesian_controls.csv).

## 2. General tides expose a coverage problem

Use fixed, inertial acceleration tensors
`K=diag(-k/2,-k/2,k)` or `diag(-k,0,k)`, with `k=.01,.03,.1`, in units of
`H_Lambda²`. Two profiles are used: point mass and Plummer s=.05 matched at
launch. Inclinations are 0, 15, 30, 45, 60 and 90 degrees. Triaxial cases use
azimuths 0, 30 and 60 degrees; axial cases need one azimuth by symmetry.
Both radial-velocity signs are included. This yields 288 deliberately chosen
outer-orbit states, **not a population sample or a universal success rate**.

E decreases exactly according to `E'=-alpha' r²/2`, but full L is generally
not conserved. The general sufficient condition uses a forbidden sphere
based on the largest eigenvalue of K. The axial condition additionally uses
exact Lz. Escape is established by an outward radial comparison using the
smallest eigenvalue. An energy above a saddle is never used as proof of escape.

| Profile | Tide | Bound | Escape | Unresolved at tau=20 |
|---|---|---:|---:|---:|
| Point | Axisymmetric | 4 | 23 | 9 |
| Point | Triaxial | 0 | 69 | 39 |
| Matched Plummer | Axisymmetric | 6 | 8 | 22 |
| Matched Plummer | Triaxial | 0 | 23 | 85 |
| **Total** | | **10** | **123** | **155** |

The scalar energy condition remains useful for deeper orbits: a separate
smooth-core positive control certifies a triaxial orbit launched at r=.2 and
keeps it inside its forbidden sphere on continuation. The table's poor outer
coverage is not an impossibility theorem for tidal binding criteria.

A deterministically spaced subset of 32 unresolved IDs was rerun to tau=80
with tighter tolerances; all remain unresolved. Every certified-bound grid
state and 24 additional states were rechecked more tightly: **zero label
disagreements among 34 cases**. Baseline maximum energy-work residual is
`4.27e-10`; maximum Lz drift in exactly axial runs is `1.74e-10`. These checks
are reassuring, but ordinary floating-point guards are not rigorous numerical
error enclosures.

![Tidal classification coverage](../figures/tidal_coverage.png)

Source data: [tides_grid.csv](../results/environment/tides_grid.csv),
[long_continuations.csv](../results/environment/long_continuations.csv),
[convergence](../results/environment/tides_convergence.csv).

## 3. Losing a proof is different from losing confinement

For matched Plummer, perturb `K0=diag(-.015,-.015,.03)` to
`K=diag(-.015-delta,-.015+delta,.03)`. Launch the outward member in the
equatorial plane at azimuth .4 radians. At delta=0 the Lz certificate proves
future confinement. For every tested nonzero delta the infinite-future
classifier returns unresolved.

At `delta=1e-8`, however, the maximum Cartesian position difference from the
unperturbed orbit through tau=60 is only `7.96e-7 R_ref`; maximum radius changes
from `.6215891078` to `.6215891122`. The lack of a strict conserved Lz removes
one proof, without a corresponding abrupt finite-time trajectory change.
The experiment does not establish the asymptotic fate for nonzero delta.

Data: [symmetry_control.csv](../results/environment/symmetry_control.csv).

## 4. A useful response: finite-horizon bounds under tidal uncertainty

For a known current state and a future constant symmetric perturbation D with
`||D||_2<=epsilon`, the angular-momentum loss before crossing radius b satisfies
`|Delta Lz|<=epsilon b² T`. Combine the resulting lower bound on |Lz| with
the axial energy barrier, and account for the unknown perturbing potential
both at the current state and at b. A positive gap then forbids crossing for
the entire duration T for **every D in the specified ball**. See the proof in
[§7 of the derivations](environment_derivations.md#7-executed-refinement-bounded-torque-over-a-finite-horizon-d).

The tested current state is the nominal axial orbit at tau=2. This is a
conditional future forecast from a fixed state, not a claim that all uncertain
past histories produce that state.

| Tidal uncertainty bound epsilon | Tested horizons certified, Delta tau | Longer tested horizon not certified |
|---:|---|---|
| `1e-6` | 1, 10, 20, 60, 100 | None in this grid |
| `1e-5` | 1, 10, 20, 60, 100 | None in this grid |
| `1e-4` | 1, 10, 20, 60 | 100 |
| `1e-3` | 1 | 10, 20, 60, 100 |
| `.01` | None in this grid | 1, 10, 20, 60, 100 |

For epsilon=`1e-4`, T=60, the chosen sphere is `b=.7224383445`, and the
energy separation is `6.43198e-4`. Twelve trace-free symmetric perturbations
with different directions and spectral norm `1e-4` were then integrated for
the full duration. All stayed inside; the largest sampled radius was
`.6216078564`, and the maximum work residual was `1.84e-13`. Sampling challenges
the implementation; the inequality supplies the universal statement within
the idealized ODE. The bound includes constant symmetric perturbations even
without the trace-free restriction used in these twelve challenges.

This is a sufficient, generally conservative bound. It covers neither
arbitrary time-varying tides nor uncertainties in the supplied state, halo
profile or cosmology. In physical units T=60 is about 1,052 Gyr; that duration
illustrates the mathematics and is not a realistic fixed-environment forecast.

Data: [robust_horizons.json](../results/environment/robust_horizons.json),
[horizon grid](../results/environment/robust_horizons.csv).

## Prior art, criticism, and the next decision

Tidal binding and saddle energy are explicit ingredients of
[The Boosted Potential](https://arxiv.org/abs/2107.13008v2). Self-consistent
adiabatic NFW stripping and a structure–tide degeneracy are addressed by
[Stücker et al.](https://arxiv.org/abs/2207.00604v2). General uncertain-system
barrier methods also predate this work:
[Prajna & Jadbabaie](https://web.mit.edu/~jadbabai/www/papers/hscc04_2.pdf),
and recent [finite-time converse theory](https://arxiv.org/abs/2402.17167v2).
Thus neither adding a tidal potential nor proving finite-time avoidance is
itself an original contribution. We have not benchmarked those implementations
or proved equivalence to their most effective criteria.

The strongest new understanding **for this project** is a practical distinction:
the phase mechanism persists across tested profiles, individual boundary
examples are sensitive, and infinite-future certificate coverage can depend
discontinuously on exact model symmetry. A finite-time uncertainty budget is
a concrete way to make a weaker but useful statement without assuming that
near conservation is exact conservation.

**Decision:** stop enlarging the fixed point-mass basin map. The next valuable
test is to replace constant D by a justified bound on its accumulated change
and work, include state/mass uncertainty, and measure certificate coverage on
a physically defined mock population. Proceed to observational data only
after validating these inputs and comparing with established halo-unbinding
methods. This cycle does not justify a new-physics paper, an observational
claim, or a software-superiority claim. A methods contribution remains a
possibility requiring error-controlled numerics, realistic coverage and a
more complete prior-art comparison.

## Reproduction and verification

From the repository root:

```bash
python -m pytest -q
python scripts/run_environment.py > results/environment_run.log 2>&1
python scripts/run_robust_horizon.py > results/environment/robust_horizons.log 2>&1
```

The main second-cycle sweep took 115.4 seconds in this environment. The final
suite reports **31 passed**; it includes force differentiation, mass matching,
the point limit, angular minimization, work/torque checks, collision handling,
and an independent Radau radial comparison for an equatorial tidal orbit.
Both figures were visually inspected. The finite-horizon energy and torque
bounds are also checked against direct three-dimensional boundary states.

One pilot stopped because it encountered an unresolved midpoint near a
transition. The final script intentionally retains the last certified bracket
in that situation. A separate root-bracketing roundoff failure at the point
limit was fixed by using its analytic force-balance radius. These failures
and their corrections are recorded; no labels were silently filled in.
