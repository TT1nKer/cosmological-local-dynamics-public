# Internal structure evolution: what a mass budget cannot guarantee

Research date: 2026-11-06. This follows the [comparison-mathematics audit](comparison_followup.md).

**Subsequent physical-scope correction:** interpreting the global untruncated
Plummer scale histories below as mass-conserving source dynamics requires
infinite bulk kinetic energy. Their prescribed tracer equations remain valid.
The [finite-energy follow-up](finite_profiles.md) supplies finite-cutoff
versions, kinetic-floor controls, and a separate known self-consistent
benchmark. Consult that report before giving these histories a halo-evolution
interpretation; the original numerical record below is preserved.

**当前结论：此前的留存保证明确依赖固定内部形状；总质量不变并不足以推广到
会重新分布物质的星系晕。** 一个有意构造的临界轨道，在核心尺度增加 5% 后
逃逸；即使核心随后恢复原值，逃逸仍然发生。两种独立坐标和求解器给出一致结果。
这验证了模型适用范围的限制，不能据此宣称发现了新的物理机制。

我们把条件改写为“各半径以内的质量累计减少了多少”，并给出可验证的充分条件。
代价明显：同一批 1,024 个模拟初态，固定形状时有 874 个获得全未来保证；
允许一次 20% 的核心尺度扩张后只有 374 个。**其余状态是失去保证，不是被判定逃逸。**
以下轨道对照专门检验这一区别。这里没有观测拟合，也没有自洽的星系晕演化模拟。

后续配对实验进一步表明：对选出的同样 24 个初态，快速扩张安排在固定早期时刻时
全部留存；只把发生时机移到各自最靠近中心的时候，就有 20 个出现逃逸。
因此既有估计保守性，也有允许的演化历史本身带来的真实不确定性。

## Why this is the next discriminating assumption

The previous model is a rigid Plummer shape with a changing amplitude, not a
self-consistently responding halo. Its mass-growth sign argument remains
correct within that model. Reusing it after changing the core shape would be
an invalid extension, not a counterexample to the previous conditional theorem.

Du et al. (2024), §§II.1, III.1–III.2 and IV.3, distinguish stripping from
density evolution and discuss shell expansion and crossing. Their calibrated
tracks do not supply rigorous envelopes for every intermediate time or the
entire future. We therefore use prescribed profiles to test the missing
assumption before importing a fitted track into a guarantee.
[Primary paper](https://arxiv.org/html/2403.09597v2).

The closed-profile-cycle mechanism also has direct prior art. Pontzen &
Governato (2012), §3 equations (3)–(11), explain energy transfer under rapid
potential cycles, its phase dependence, and the different adiabatic limit.
Our near-barrier Plummer/de Sitter example checks a specific guarantee's
scope; it does not discover that mechanism.
[Primary paper](https://arxiv.org/html/1106.0499v2).

## Profile-independent relative potential

Use the existing dimensionless units, a **spherical excess** density, and
Newtonian dynamics

\[
\ddot{\mathbf q}=-\frac{m(r,t)}{r^3}\mathbf q
                  +\alpha(t)\mathbf q+\mathbf f(t,\mathbf q,\mathbf v),
\quad r=|\mathbf q|,\quad m(r,t)=M_{\rm enc}(r,t).
\]

Assume nonnegative enclosed excess mass, an upper bound `m(r,t) <= M`,
`0 < alpha(t) <= alpha_cap`, and `alpha' >= 0` over the stated interval.
The density, potential and histories must have sufficient regularity for
the derivatives and integrals below; our implemented Plummer histories are
smooth. This does not treat arbitrary sign-changing cosmological density
contrasts. Let `a < r(0) < b` (or `a=0`, with no inner boundary).

The shell theorem gives a gauge-independent potential depth

\[
D_b(r,t)=\Phi(b,t)-\Phi(r,t)=\int_r^b\frac{m(u,t)}{u^2}\,du.
\]

All exterior spherical shells cancel. For example, a thin shell of mass
`S(t)` at radius `R>b` adds `-S(t)/R` to the potential throughout the ball.
Removing it changes the absolute energy but contributes **zero** to `D_b`,
the force, or the relative work. A smooth shell supported outside `b` has
the same property. Conversely, internal redistribution can reduce `D_b`
even when the total mass is constant or grows.

With `L=|q cross v|`, define

\[
G_b=\frac12|v|^2-\frac{L^2}{2b^2}-D_b(r,t)
       -\frac12\alpha(t)r^2+\frac12\alpha_{\rm cap}b^2.
\]

Inside the ball, its kinetic term is
`K_w = v_r^2/2 + (1-r^2/b^2) v_t^2/2 >= 0`. Direct differentiation gives

\[
\dot G_b=-\int_r^b\frac{\partial_t m(u,t)}{u^2}\,du
          -\frac12\dot\alpha r^2+\mathbf f\cdot\mathbf w,
\quad \mathbf w=\mathbf v-\frac{\mathbf L\times\mathbf q}{b^2},
\quad |\mathbf w|^2\le 2K_w.
\]

For each radius, a sufficient input is a bound on its **total negative
variation**, not its endpoint change:

\[
V_-(u)\ge\int ( -\partial_t m(u,t))_+\,dt,\qquad
W(a,b)=\int_a^b\frac{V_-(u)}{u^2}\,du.
\]

Before leaving the annulus, the harmful profile work is bounded by `W(a,b)`.
If enclosed mass never decreases at any radius in the annulus, this work
vanishes. If every input is an all-future bound, the conclusion is all-future;
finite snapshots alone cannot establish these assumptions between outputs
or after the last output. No fixed-parametric-profile assumption is needed
in this identity.

## A sufficient inequality including nonradial forcing

Suppose `|f| <= epsilon(t) r` and `integral epsilon dt <= I` before exit.
For exact initial data, `ell=max(0,L(0)-b^2 I)` is a future angular-momentum
lower bound. Independent initial-state balls use the previously derived
`delta_L = r delta_v + |v| delta_r + delta_r delta_v` subtraction.
Let `D_upper(a,b)` bound the depth for all allowed profiles and times. Then

\[
B=\min\left\{0,-D_{\rm upper}(a,b)
 +\frac12\alpha_{\rm cap}(b^2-a^2)
 +\frac12\ell^2(a^{-2}-b^{-2})\right\}.
\]

For `a=0`, use `B=0`; there is no inner centrifugal boundary. Every first
exit requires `G_b >= B`. The total enclosed-mass upper bound also yields

\[
D_b(r,t)\le M(1/r-1/b),\qquad
r^2K_w\le Mr-(M/b-G_b)r^2
\le \frac{M^2}{4(M/b-G_b)}.
\]

The limit at `r=0` is taken continuously for a smooth core. This bound uses
enclosed mass rather than a Plummer reciprocal radius. In particular it
gives `A=M/b`, which is at least the earlier `M/sqrt(b^2+s^2)`; no claim of
a sharp orbital work bound follows.

Let `R_W` be the remaining harmful-profile-work allowance, and `X=G_b+R_W`.
Its initial upper bound is `x0=G_initial_upper+W`. Until `X` reaches `B`,

\[
\dot X\le\frac{M\epsilon(t)}{\sqrt{2(A-X)}},\qquad A=M/b.
\]

The same established nonlinear scalar comparison used in the previous
follow-up gives the sufficient condition

\[
\boxed{\quad x_0<B,\qquad
(A-x_0)^{3/2}-\frac{3MI}{2\sqrt2}>(A-B)^{3/2}.\quad}
\]

Because remaining allowances are nonnegative, a first boundary exit would
force `X >= G_b >= B`, contradicting the comparison. This is a specialized
barrier construction, not a new general theorem of dynamics. Nonpositive
margin leaves the trajectory unresolved.

## Implemented specialization: evolving Plummer cores

For `Phi(r,t)=-m(t)/sqrt(r^2+s(t)^2)`, write
`d_s(a,b)=(a^2+s^2)^(-1/2)-(b^2+s^2)^(-1/2)`. Require
`m(0)>=m0_min`, `m(t)<=M`, mass negative variation at most `Delta_m`,
known initial scale `s0`, and `s_min<=s(t)<=s_max`.

An expansion-leg list `(lo_j,hi_j)` bounds the **positive scale-variation
measure**: at almost every scale, the number of actual upward traversals
cannot exceed the number of listed intervals covering it. Timing is free;
contractions cost nothing directly, but a later re-expansion must be counted
again. Merely specifying `s_max` and endpoints does not establish this input.
The implemented work allowance is

\[
W=\Delta_m d_{s_{\min}}(a,b)
   +M\sum_j\left[d_{lo_j}(a,b)-d_{hi_j}(a,b)\right].
\]

Indeed, the harmful part of the relative derivative is bounded by

\[
(-\dot m)_+d_{s_{\min}}(a,b)
 +M(\dot s)_+s\left[(a^2+s^2)^{-3/2}-(b^2+s^2)^{-3/2}\right].
\]

The expression in brackets is largest at the inner radius; integrating each
upward scale traversal gives the displayed difference in `d_s`.
`D_upper=M d_smin` supplies the inner barrier, and
`m0_min d_s0(r_initial_upper,b)` supplies the initial-depth lower bound.
No generic torque is assigned to spherical internal redistribution: central
forces conserve the angular-momentum vector exactly. External nonradial
forcing is separately budgeted by `I`.

The concrete code is [profile_evolution.py](../src/cosmolocal/profile_evolution.py).
[validated_profiles.py](../src/cosmolocal/validated_profiles.py) independently
encloses the fixed candidate inequality in 128-bit Arb arithmetic using exact
binary64 inputs. It evaluates reciprocal square roots directly; the float
search uses a rationalized depth formula. Neither implementation proves the
physical input budgets or encloses the ODE trajectories.

## A stronger scope limitation from total mass alone

Without any restriction on internal shape, even a strictly constant positive
total mass cannot yield a nontrivial universal confinement guarantee for
nonzero-angular-momentum states in this model class. Smoothly expand a
Plummer core to a finite `S` with `M/S^3 < alpha_min`, then keep it fixed.
After the expansion, for some `kappa>0`,

\[
\ddot r=\frac{L^2}{r^3}+\left[\alpha(t)
     -\frac{M}{(r^2+S^2)^{3/2}}\right]r
\ge\frac{L^2}{r^3}+\kappa r.
\]

Writing `z=r^2`, one has

\[
\ddot z\ge2L^2/r^2+2\kappa r^2\ge4\sqrt\kappa\,|L|>0.
\]

Thus `z'` eventually becomes positive and `z` leaves every bounded interval.
The construction is a prescribed externally driven mass distribution; it is
**not** a claim that an isolated self-gravitating halo can expand this way
without an energy source. It rules out extending the current theorem to an
unrestricted shape class using only a total-mass history. The special `L=0`
case is not included in this argument.

## Executed numerical evidence

The [script](../scripts/run_profile_evolution.py) saves configuration inputs,
candidate labels, Arb checks, selected-state IDs, trajectory histories, and
independent radial-solver comparisons under [results/profile_evolution](../results/profile_evolution).

The counterexample has constant mass `1`, constant de Sitter tide `alpha=1`,
`r0=0.3`, `L^2=0.2`, and outward radial velocity `1.2887678929271322`.
The initial effective energy is `0.001` below the outer barrier at
`b=0.9197847369225757`. Its fixed-core all-future guarantee is strictly positive.
A C2 ramp changes `s=0.05` to `0.0525` over `0<=tau<=0.01`.
For the closed excursion, a second ramp restores `s=0.05` over
`0.60<=tau<=0.61`. Core expansion is **5%**, not a 5% change in total mass.

| History | Outcome | Time reaching `r=2` |
|---|---|---:|
| Fixed core | Analytically retained; challenge stays below `0.893` | — |
| 5% expansion, then fixed | Escape | 4.32364922286 |
| 5% expansion and return | Escape, despite identical endpoint profile | 4.35793742762 |

These exit trajectories are outgoing at `r=2>1`; their constant mass,
nonnegative centrifugal acceleration, and `alpha=1` imply positive radial
acceleration thereafter, so here the tail supports escape rather than merely
an arbitrary region exit. Cartesian DOP853 and independent radial Radau
agree on both exits to within `9e-12` in time. The fixed orbit's largest
sampled radial discrepancy is `9.04e-9`; its small-margin energy and work
residuals are below `5.4e-10`. These are numerical controls, not interval ODE
proofs. The state was chosen near the barrier; this example is not an estimate
of a typical galaxy's sensitivity.

The population comparison reuses exactly the previous 1,024 isolated-Plummer
conditional mock states (`s0=.05`, `M=1.0156590782315549`) in the evolving LCDM
background. The state set is not an equilibrium of the added cosmological
tide. Each initial candidate allows its declared profile variation at **any**
future time and orbital phase.

| Allowed core variation | Guaranteed / 1,024 |
|---|---:|
| Fixed | 874 |
| One upward traversal to `1.05 s0` | 766 |
| One upward traversal to `1.2 s0` | 374 |
| One upward traversal to `1.5 s0` | 119 |
| One upward traversal to `2 s0` | 6 |
| One upward traversal to `3 s0` | 0 |
| Two upward traversals to `1.2 s0` | 175 |
| One to `1.2 s0`, plus mass loss `0.01` and external impulse `I=0.01` | 300 |

The one-traversal allowance also covers an expansion followed by contraction.
All rows are conditional sufficient labels; the zero row proves no disruption
fraction. A changed core affects both the work and the admissible inner
barrier, and the uniform-over-phase work bound can be very conservative.

All **2,614** positive initial candidates pass the independent Arb check.
Twenty-four selected weak-margin positive candidates were challenged with
admissible expanding cores, repeated expansion where declared, and combined
mass loss plus work-maximizing nonradial forcing where declared. None leaves
its certified annulus. These finite challenges only try to falsify the
implementation; the all-future statement comes from the conditional inequality.

Among the 500 states losing their fixed-shape guarantee at `s_max=.06`, the
script selects six with the smallest original margins, followed by 18 evenly
spaced ranks among the rest. Three prescribed histories per state give
**71 retained, 1 escaping, 0 unresolved** outcomes. Retention uses an
Arb-positive terminal all-future inequality after the core stops changing;
it is not inferred from survival to `tau=8`. The one exit is state 142 under
late expansion, independently confirmed by radial Radau in the timing follow-up.
Selection is deliberate, not a random population sample.

### Matched timing and ramp duration

The preceding survival results do not establish robustness against every
allowed expansion time. [run_profile_timing.py](../scripts/run_profile_timing.py)
therefore locates the first pericentre of each unperturbed orbit and compares
the same amplitude with early and pericentre-centered expansion, separately
for two durations. The core increases from `.05` to `.06` once, then remains
fixed; mass stays constant. Each row uses the same 24 initial states.

| Expansion duration | Start-time rule | Retained | Escape | Unresolved |
|---|---|---:|---:|---:|
| `0.1` | Common early start `tau=.2` (reused control) | 24 | 0 | 0 |
| `0.1` | Centered on each unperturbed first pericentre | 14 | 10 | 0 |
| `0.002` | Common early start `tau=.2` | 24 | 0 | 0 |
| `0.002` | Centered on each unperturbed first pericentre | 4 | 20 | 0 |

There are **72 new timing challenges**, 24 baseline pericentre-location
integrations, and 24 reused early controls, counted only once. The 42 retained
timed trajectories have independently checked terminal inequalities. Four
additional radial-Radau controls cover a retained timed case, two timed exit
cases, and the earlier untimed exit. All agree on exit status.
See [raw outcomes](../results/profile_timing/challenges.csv),
[timing inputs](../results/profile_timing/pericentre_times.csv),
[paired differences and summary](../results/profile_timing/summary.json), and
[independent controls](../results/profile_timing/independent_radial_controls.csv).

For the rapid ramps, changing **only timing** changes 20 outcomes. Ten of
those also change under the slower matched ramps. Consequently the reduction
in sufficient coverage cannot all be attributed to proof conservatism:
these selected states have numerical escape witnesses inside the declared
one-expansion uncertainty family. The four surviving all tested histories
remain unresolved with respect to *every possible* admissible history.
The pericentre time is chosen separately for each tracer; this is neither
one common population evolution nor a feedback mechanism that tracks stars.
It gives no estimate of astrophysical escape probabilities and no new
potential-heating mechanism.

The largest absolute/relative work residuals are `1.81e-8`/`1.75e-8` in the
initial profile batch and `4.53e-9`/`4.50e-9` in the timing batch. The checks
use independent absolute and relative work ledgers. These finite-precision
errors and all saved controls must not be confused with interval propagation.
Terminal scalar checks treat the numerically computed endpoint as exact;
they do not enclose the endpoint error of the preceding integration. Thus
the retained/escape challenge labels are numerically controlled classifications
with analytical tail criteria, not rigorous end-to-end proofs for the exact
ODE solution. The initial-state inequalities have no such trajectory-propagation
step. Among positive-candidate challenges, the largest relative-work residual
is `2.22e-5` times its initial sufficient margin.

The 78-test suite passes, including shell-integral identities, zero-shape
reduction to the earlier guarantee, repeated-expansion accounting, and a
stale candidate rejected under an enlarged shape budget.

![Profile changes, escape counterexample, and conditional coverage](../figures/profile_evolution.png)

## Interpretation and next decision

The practical uncertainty is now the spatial and temporal structure of
enclosed-mass loss. A global mass change cannot distinguish harmless
exterior stripping from harmful internal dilution, while an unrestricted
profile-work allowance can erase most of the guarantee. Increasing the mock
sample or refining the previous fixed-core scalar formula would not resolve
this limitation.

The matched timing experiment demonstrates why the useful next comparison
must constrain correlations between orbital phase and profile evolution,
or obtain a defensible enclosed-mass variation
envelope from a self-consistent simulation. Fitted endpoint tracks cannot
simply be relabelled rigorous future bounds. The present extension supplies
an explicit interface and adverse examples, not that missing astrophysical
input. No original physical mechanism or submission-ready research paper
is established.

Reproduction:

```sh
python scripts/run_profile_evolution.py
python scripts/run_profile_timing.py
PYTHONPATH=tmp/validation python -m pytest -q
python scripts/update_manifest.py
```

The `validation` package extra can replace the local optional-library path.

Execution provenance: the first profile run wrote its final summary and
figures, but the tool reported exit code 143 for an unknown reason. Its log
and summary are preserved. A complete rerun under a subprocess wrapper exited
0, reproduced all saved CSV/JSONL/terminal-certificate bytes, and matched the
summary except runtime. The duplicate is not counted as new evidence; see
[execution audit](../results/profile_evolution/execution_audit.json).
The timing run has a separately recorded clean
[process exit](../results/profile_timing/execution.json).
