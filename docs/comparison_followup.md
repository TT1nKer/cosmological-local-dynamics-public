# Continuous follow-up: comparison with established barrier mathematics

Research date: 2026-11-06. This follows directly from the originality audit;
it is an internal research checkpoint, not a request for renewed authorization.

## 中文摘要

继续检查后的结论更明确：**我们用于累计扰动预算的证明，可以放进已有的通用势垒
证明框架中。** 非线性标量比较还提供了一个直接改进，在完全相同的物理假设、样本
和候选半径下，13 个场景合计新增 32 个“场景—初态”留存判定，没有丢失旧判定。
其中较长时间的近邻场景从 658 增至 676。这是工具改进，不是新物理发现，也没有
证明我们的特定函数构造具有文献优先权。

这一检查进一步收窄了投稿依据：仅有“时变环境 + 累计扰动预算 + 势垒”这一组合
还不足以构成新的通用定理。真正值得研究的是特定天体物理输入、可量化的实用收益，
或更强且不可直接归约的结果。继续增加同类理想化样本已不是主要信息来源。

## What the literature comparison actually establishes

[Prajna & Jadbabaie (2004)](https://web.mit.edu/~jadbabai/www/papers/hscc04_2.pdf),
§3.3 and Theorem 3, explicitly treat integral constraints within barrier
verification. We extended the earlier §3.1 reading to that section and checked
the proof. The public author PDF was cached and hashed after the web viewer
timed out. This is direct precedent for the general framework; it does not
claim the authors derived our Plummer function.

The alternative scalar integration below is a classical nonlinear-comparison
construction of Bihari type. [Bihari's 1956 paper metadata](https://doi.org/10.1007/BF02022967)
was checked at the publisher; its subscription full text was not read. The
specialized proof is supplied in full below and does not depend on an unread
theorem. The publisher also displays an online date in 2005; the journal issue
is from 1956. A search-supplied DML handle led to a different 1984 paper and
was rejected as a source for Bihari's original.

[Kolathaya & Ames, *Input-to-State Safety with Control Barrier Functions*](https://arxiv.org/html/1803.03035v2)
was inspected through its setup and definitions. Its controller design and
disturbance-dependent enlargement of safe sets are not an equal-assumptions
algorithmic baseline for our passive, fixed-boundary question. No performance
comparison to that implementation is claimed.

## Map the existing proof into a budget-augmented barrier

Retain exactly the model, initial-state balls and candidate annulus in the
[joint-work derivation](uncertainty_derivations.md). Let

\[
M=m_{\max},\quad A=Mh(b),\quad B=\min(0,B_{\rm in}),\quad
\ell=\max(0,L_{\rm initial,lower}-b^2I).
\]

Here `I` is the allowed cumulative force/r envelope, either `epsilon*T` or
the integrated recession bound. `B_in` uses the same angular lower bound ell
as before. All derivatives below are understood almost everywhere for the
absolutely continuous histories in the original model.

Define the nonnegative mass-loss work allowance rate

\[
w_m(t)=(-\dot m(t))_+[h(a)-h(b)],\quad
R_m(t)=W_m-\int_0^t w_m(u)du\ge0.
\]

For a=0 the smooth core makes h(a) finite. Also let

\[
R_I(t)=I-\int_0^t\epsilon_b(u)du\ge0,
\qquad X(t)=G_b(t)+R_m(t),\qquad X_0\le G_0+W_m.
\]

While the candidate annulus holds and `G <= B`, the preceding work proof gives

\[
\dot G\le w_m+\epsilon_b C(B),\qquad
C(B)=\frac{M}{\sqrt{2(A-B)}}.
\]

Consequently `Z=G+R_m+C(B)R_I` has nonpositive derivative on the pre-crossing
domain. Its initial upper bound is `G0+Wm+C(B)I`. At a first crossing `G=B`,
the nonnegative remaining budgets force `Z>=B`. Thus `Z(0)<B` excludes that
crossing. Radial boundary crossings also require `G>=B` by the earlier boundary
calculation. This is the original condition written as an ordinary barrier on
an augmented state, with time added as a state for the prescribed background.

This explicit mapping is stronger evidence of framework overlap than merely
finding papers with similar titles. It is not an equivalence claim for every
assumption or every theorem in the cited control literature. Construction of
a useful explicit G and physically justified budgets remains a distinct task.

## Integrate the state-dependent work bound

The quadratic estimate used previously is valid with G itself:

\[
r^2K_b\le Mr-(A-G)r^2\le \frac{M^2}{4(A-G)}.
\]

Before `X` reaches `B<=0`, we have `G<=X<B<A`. Therefore

\[
\dot X\le\epsilon_b\frac{M}{\sqrt{2(A-G)}}
          \le\epsilon_b\frac{M}{\sqrt{2(A-X)}}.
\]

The first inequality cancels the actual consumed loss allowance, rather than
assuming that mass loss occurs at a particular time. Multiplication by the
negative derivative of `(A-X)^(3/2)` reverses the inequality:

\[
\frac{d}{dt}(A-X)^{3/2}\ge-\frac{3M}{2\sqrt2}\epsilon_b(t).
\]

With `x0=G0+Wm`, a sufficient no-crossing condition is

\[
x_0<B,\qquad
(A-x_0)^{3/2}-\frac{3M I}{2\sqrt2}>(A-B)^{3/2}.\tag{1}
\]

Equivalently, the allowed cumulative force budget is

\[
I<I_{\rm nonlinear}=\frac{2\sqrt2}{3M}
 [(A-x_0)^{3/2}-(A-B)^{3/2}].
\]

This is also an explicit augmented barrier: subtract
`3M*R_I/(2*sqrt(2))+(A-B)^(3/2)` from `(A-X)^(3/2)`. The resulting function
is nondecreasing before crossing, positive initially under (1), and nonpositive
at a first `X=B`. This gives the same contradiction in standard barrier form.

For fixed candidate a,b and `x0<B`,

\[
I_{\rm nonlinear}=\int_{x_0}^{B}\frac{dx}{C(x)}
\ge\frac{B-x_0}{C(B)}=I_{\rm linear}.
\]

Thus the new comparison analytically dominates the old linear threshold with
identical assumptions. The inequality is strict when the interval has positive
length. At zero forcing both reduce to the same initial barrier condition.
The comparison is not claimed sharp for gravitational trajectories: the
maximizing radius and velocity used in the work estimate need not be dynamically
attainable together, and some nonnegative cosmological terms were discarded.

For all-future use, the whole-future mass and force budgets and alpha ceiling
remain necessary. The smooth-core and continuation qualifications are unchanged.
A failed condition remains unresolved, never an escape classification.

## Executed comparison

The script `run_nonlinear_comparison.py` reuses all 1,024 previous initial
states, the same 13 scenarios and the same radius grids. Every recomputed
linear label agrees with the saved historical baseline. Results are checkpointed
after each scenario. The new route is named `coupled_bihari`.

| Scope / scenario | Linear threshold | Nonlinear comparison | Added |
|---|---:|---:|---:|
| Finite, isolated | 878 | 878 | 0 |
| Finite, far equal-mass companion | 876 | 876 | 0 |
| Finite, near equal-mass companion | 830 | 830 | 0 |
| Finite, massive companion | 793 | 797 | 4 |
| Finite, near companion, longer horizon | 658 | 676 | 18 |
| Finite, uncertain state and mass | 738 | 739 | 1 |
| Finite, uncertainty plus mass loss | 311 | 314 | 3 |
| All future, isolated | 874 | 874 | 0 |
| All future, prescribed recession | 859 | 859 | 0 |
| All future, receding pair | 858 | 858 | 0 |
| All future, massive pair companion | 843 | 844 | 1 |
| All future, uncertain pair | 768 | 768 | 0 |
| All future, slow recession | 739 | 744 | 5 |

The 32 additions are **scenario-state labels**, not 32 newly observed objects
or a claim about distinct physical halos. All 10,057 positive nonlinear
candidates pass independent 128-bit Arb checks. The checker evaluates the
power gap in (1) directly, as well as the implied boundary separation; it
does not simply accept the floating-point search output.

Twenty-two selected new positives were challenged with a force maximizing
instantaneous joint work, with state errors and mass loss where applicable.
None violated its annulus. The largest recorded work residual is 5.60e-10.
These finite numerical challenges do not prove the infinite-time conclusion.
No extra independent trajectory solver is claimed for this batch; the exact
proof, scalar differential-equation controls and arithmetic enclosures serve
different purposes.

The clean reproduction records candidate-evaluation times of 13.05 seconds
for the linear route and 17.20 seconds for the nonlinear route, excluding
interval checking and trajectory integrations; total runtime is 55.48 seconds.
The first numerical run recorded 9.80 and 13.05 seconds, respectively. These
local timings are not a statistically robust speed benchmark; no claim of
being faster is made. The coverage gain is modest.

The first tool session reported exit code 143 despite having emitted complete
results and figures. Its cause is unknown. We preserved its summary/log and
reran the full experiment: the new subprocess exited with code 0, and all
numerical summary fields agreed exactly. See the [execution audit](../results/nonlinear_comparison/execution_audit.json).
These repetitions are not counted as extra scientific samples. All **71 tests
pass**, including a check that a stale positive label is rejected after its
declared forcing budget is increased.

![Same-assumptions scalar comparison](../figures/nonlinear_comparison.png)

Evidence: [summary](../results/nonlinear_comparison/summary.json),
[coverage](../results/nonlinear_comparison/coverage.csv),
[candidate inequalities](../results/nonlinear_comparison/certificates.csv),
[ball checks](../results/nonlinear_comparison/ball_validation.jsonl),
[trajectory challenges](../results/nonlinear_comparison/challenges.csv).

## Research decision

This comparison answers the immediate uncertainty without requiring an external
optimization package: our general budget argument belongs to established
barrier/comparison mathematics, and a standard refinement improves it. It does
**not** benchmark a generic SOS solver, settle priority of every specialized
inequality, or demonstrate astrophysical usefulness.

Do not spend the next effort merely refining this scalar bound or increasing
the sample count. The original-physics route remains unsupported. The strongest
next discriminator for an applied methods claim is whether defensible physical
budgets leave useful guarantees when a halo's shape and environment evolve;
a purely theoretical claim instead needs a precise result beyond the established
framework. This decision follows from the executed countercomparison, not
from reaching an arbitrary iteration count.
