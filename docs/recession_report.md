# All-future retention with an integrable external-force budget

Executed fifth cycle, 2026-11-06. Read this after the
[finite-time derivations](uncertainty_derivations.md).

## 中文摘要

本轮得到一个更直接联系宇宙膨胀的结果：在指定的牛顿宇宙学模型中，如果外部天体
以可保证的速度持续远离，外部引力的累计扰动有有限上限。因此，即使角动量不守恒、
外部引力不断变化，也可以对一部分初始状态证明**整个未来都留在固定区域内**。

在 1,024 个相同模拟样本中，一个双中心模型确认 858 个；加入 1% 位置和速度误差、
±10% 质量范围后确认 768 个。远离条件也由双中心运动方程给出充分条件，并分别通过
区间算术复核。六个场景共 4,941 个正候选全部通过算术检查；另外 120 条有限时长
检验轨道没有推翻判据。无限时间结论来自不等式证明，而不是这些轨道积分。

“加速膨胀使结构逐渐孤立”已有研究。这项工作的候选贡献是带明确初始条件、误差预算
和可复核数值结果的充分判据，尚未确立原创性。双中心近似没有星系形变或完整广义相对论；
不能把其中的无限时间结论直接升级为真实宇宙预言。

## Mathematical extension

Keep K0=0, the smooth core, and the joint scalar G from the preceding cycle.
Suppose that for each proposed sphere b there is a nonnegative envelope
epsilon_b(t) with

`|f(t,q,v)| <= epsilon_b(t) |q|`, for |q|<=b,

and a known finite integral `I_b >= integral_0^infinity epsilon_b(t) dt`.
All mass bounds and the total negative mass variation now refer to the whole
future. Set alpha_cap=1, the exact upper bound of this LCDM background.

The angular-momentum lower bound becomes
`ell=max(0,L_initial_lower-b² I_b)`. Define B=min(0,B_in) as before. The strict
condition

`G0 + Delta_m[h(a)-h(b)] + I_b*m_max/sqrt(2[m_max h(b)-B]) < B`

excludes a first crossing at any finite time. Therefore it proves a<r<b for
a>0, or 0<=r<b when a=0, for all future times on which the declared model
holds. A smooth core, bounded
mass and the bounded accumulated angular momentum exclude the central
singularity and provide continuation of the model solution. This is an
all-future sufficient condition; its failure does not prove escape.

## A recession envelope that can be integrated exactly

Suppose the companion has fixed mass mu and satisfies
`|R(t)|>=d exp(gamma t)`, with d>b and gamma>0. No fixed orientation or
angular-velocity assumption is required. The sharp point-companion force
envelope from the previous cycle gives

`I_b = mu/(gamma*d³) sum_{n=0}^infinity [(n+2)/(n+3)] (b/d)^n`.

Equivalently, with x=b/d,

`I_b = mu/(gamma*b³) [x³/(1-x)+log(1-x)+x+x²/2]`.

The positive series follows by expanding `(2-xu)/(1-xu)²` after the
substitution u=exp(-gamma*t). A finite series plus the geometric tail bound
is used for fast candidate selection. Arb independently evaluates the closed
expression, avoiding a shared truncation implementation. Independent numerical
quadrature tests the integral. The remaining integral after t is obtained by
replacing d with `d exp(gamma*t)`. This remaining tail is included in the
proof regardless of how long any numerical challenge is integrated.

For a prescribed comoving companion in this LCDM background,
`a(t)/a(0)>=exp(t)`, so gamma=1 is available. Merely observing a present
separation d does not establish this future condition.

## Derive recession from a closed two-centre surrogate

To avoid relying exclusively on prescribed trajectories, use reciprocal
Plummer-softened Newtonian interactions for the host and companion centres.
Their relative separation vector satisfies

`R''=-(M+mu) R/(|R|²+s²)^(3/2)+alpha(t)R`.

The tracer is massless and feels both softened potentials; the origin's
acceleration is subtracted consistently. The two centre masses interact,
but their profiles remain rigid. This is a closed softened two-centre model,
not a collisionless simulation of deforming halos.

For the radial separation D=|R|, centrifugal acceleration is nonnegative.
While D>=d and M<=M_max,

`D'' >= [alpha(0)-(M_max+mu)/d³] D`.

Choose gamma>0 with
`gamma² < alpha(0)-(M_max+mu)/d³`, and require `D'(0)>=gamma*d`.
The comparison with `d exp(gamma*t)` and a first-failure argument then gives
the desired distance envelope for all future time. The positive initial
radial speed and acceleration prevent D from first dropping below d.

Both inequalities are checked with Arb independently of tracer certificates.
The numerical experiments start at D=d with radial speed H(0)d and tangential
speed .4 H(0)d. Arbitrary orientation of the companion force remains allowed
by the tracer proof. A d=1, mu=1 example and an insufficient-radial-speed
example fail the recession-premise checks; such failures mean unproved
recession, not proven capture.

The point-force envelope remains a valid upper bound for softened forces:
the norm of their force Jacobian is at most 2mu/r³. It is no longer a sharp
bound for nonzero softening. The reciprocal treatment avoids imposing
point-centre acceleration on one member and softened acceleration on the other.

## Executed results

All rows use the same 1,024 conditional Plummer samples from the preceding
cycles, with candidate outer radii no greater than 1.

| Environment | mu | d | Guaranteed recession rate gamma | All-future positive states |
|---|---:|---:|---:|---:|
| Isolated | 0 | 3 | Irrelevant | 874 |
| Prescribed recession | 1 | 3 | 1 | 859 |
| Reciprocal pair | 1 | 3 | 0.833918 | 858 |
| More massive pair companion | 10 | 5 | 0.825801 | 843 |
| Pair + state and mass errors | 1 | 3 | 0.831659 | 768 |
| Slower prescribed recession | 1 | 3 | 0.1 | 739 |

These counts cannot be compared as identical-assumption guarantees to the
previous constant-envelope finite-time rows: recession is stronger information
about the allowed future environment. The isolated all-future count is slightly
lower than its finite-time counterpart because alpha_cap is now 1.

There are 4,941 positive candidates, all independently enclosed with Arb, plus
three positive pair-recession premise checks. Finite numerical challenges
select the twelve smallest positive margins in each non-isolated scenario,
using both the full softened companion force and a force maximizing
instantaneous joint work. All 120 trajectories respect the certificates
through tau=12. The maximum recorded energy-work residual is 8.26e-10.
The main run took 103.3 seconds. Finite trajectory agreement supports the
implementation; it is not the proof of the infinite-time conclusion.

![All-future coverage and the integrated tail](../figures/recession_coverage.png)

## Limits and scientific status

The mathematical result applies to the specified Newtonian cosmological model.
An exponentially receding companion eventually reaches distances where an
instantaneous Newtonian interaction is not a controlled global GR description.
The earlier single-centre geodesic checks do not repair that gap. Extending
the theorem to an appropriate relativistic tidal envelope, or supplying a
justified bound on the late-time remainder, remains necessary for that claim.

**Subsequent check:** [cycle 6](kottler_report.md) derives the exact tidal tensor
along outgoing Kottler geodesics in horizon-regular coordinates. The mass-related
tidal decay survives the cosmological horizon. The remaining gap is a controlled
finite-size, self-gravitating construction, not a necessary curvature divergence
at the horizon. This does not change the Newtonian scope of the counts above.

Halo deformation, dynamical friction, mass redistribution, multiple nearby
companions with unproved recession, and calibrated observational errors are
also outside the executed model. The exponential envelope is sufficient,
not necessary: a failed premise can leave many physically bound tracer orbits.

Cosmic isolation is established prior art, including
[Busha et al. (2003), §§II.2 and IV.1–IV.2](https://arxiv.org/html/astro-ph/0305211v1).
That work gives analytical binding criteria and numerical/asymptotic results.
The present specialization adds a stated disturbance integral and arithmetic
checks; it has not established priority for that construction or practical
superiority over existing astrophysical software.

## Reproduce

After the earlier mock-state experiment and installing `.[test,validation]`:

```bash
python scripts/run_recession.py > results/recession_run.log 2>&1
python scripts/audit_new_results.py > results/final_audit.log 2>&1
python scripts/plot_recession.py
python -m pytest -q
```

The final audit reruns scalar validation after stricter envelope-input and
first-crossing checks; it also explicitly selects actual exit events for an
independent Radau comparison. The original eighteen cross-check selections
happened to contain only non-exiting trajectories, so they did not by themselves
test exit-time accuracy. Results of this additional audit are stored separately.

The final audit validates **52,756** positive candidate inequalities with no
failures: it includes the earlier main batches, the new recession batch,
81 additional evolving-mass baseline candidates, and all 12 dense-search gains.
Eleven new Radau integrations include eight actual exits and three cases with
large prior work residuals. All exit outcomes agree; maximum exit-time
difference is 4.65e-10 and maximum radial-extremum difference is 2.18e-9.
The largest work residual in these tighter controls is 1.91e-13.
