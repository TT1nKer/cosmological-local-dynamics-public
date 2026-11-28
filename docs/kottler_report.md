# Does the cosmological horizon invalidate the tidal-decay mechanism?

Executed sixth cycle, 2026-11-06. This tests one precise limitation left by
the [recession experiment](recession_report.md); it does not change that
experiment's Newtonian classification counts.

## 中文摘要

精确的相对论检验说明：**穿过宇宙视界本身不会使局部外部潮汐发散，也不会破坏
这里检验的潮汐衰减机制。** 在 Schwarzschild–de Sitter 时空中，沿径向向外自由
落体的观察者测得的质量相关潮汐仍按 R^-3 衰减，并可有有限的累计作用。
背景宇宙常数产生的潮汐保持不变；两者必须分开。

我直接从视界处正则的度规计算了联络、曲率和平行移动标架，验证了上述表达式，
并跑了四个跨越宇宙视界的精确测地线例子。这是已知相对论结果的独立复核和应用，
不主张发现新物理。

真正尚未解决的问题因而更具体：如何把这一精确的单中心、无穷小测地线偏离结果，
接到有限大小、有自身引力的局部系统上，并控制非线性与速度相关修正。前一轮的
858/1,024 结果仍属于牛顿双中心近似，不能改写成“858 个已获完整 GR 证明”。

## Known geometry and independent calculation

Use geometric units c=G=1, signature -+++, and constant H=sqrt(Lambda/3).
For radial motion in Kottler spacetime, the known equations and freely falling
tidal eigenvalues are given in
[Vandeev & Semenova (2021), §§3–4](https://arxiv.org/html/2204.13203v1).
The journal publication predates its 2022 arXiv posting. These equations are
established results, not new formulas claimed here.

We independently calculate them from outgoing Eddington–Finkelstein coordinates:

`ds²=-f du²-2 du dR+R² dOmega²`, `f=1-2M/R-H²R²`.

For an outgoing radial timelike geodesic with conserved Killing parameter E,
write v=dR/ds and v²=E²-f. Then

`U=(1/(E+v),v,0,0)` and `N=(-1/(E+v),E,0,0)`

form the temporal and radial legs of a freely falling orthonormal tetrad,
completed by the usual normalized angular legs. Unlike static-coordinate
expressions, these have no 1/f denominator. At an outward horizon crossing,
v=E>0 and du/ds=1/(2E), which is finite.

`scripts/check_kottler_curvature.py` constructs Christoffel symbols and the
Riemann tensor from this metric. It verifies tetrad orthonormality, parallel
transport, the radial geodesic equation, and all nine spatial tidal components.
It also independently verifies Ricci=3H²g and the curvature invariant
`R_abcd R^abcd=24H^4+48M²/R^6`.

The resulting relative-acceleration tensor is

`A=H² I + (M/R³) diag(2,-1,-1)`.

The second term is the external mass's Weyl contribution, with spectral norm
2M/R³. Only this part decays. The background H²I persists and must still be
included in any local confinement argument. An integrable external tide does
not imply that freely falling neighboring particles remain close.

## An all-future curvature integral in the exact background

The proper-time radial equation is exactly `R''=-M/R²+H²R`. If R0 is beyond
the balance radius and `R'(0)>=gamma R0`, where
`gamma²=H²-M/R0³>0`, comparison gives `R(s)>=R0 exp(gamma s)`. Therefore

`integral_0^infinity ||A-H²I|| ds <= 2M/(3 gamma R0³)`.

This statement concerns exact local curvature along that radial geodesic,
including beyond the cosmological horizon. It supplies a relativistic example
of the integrable external-tide premise; it does not establish a finite-region
force law for a second self-gravitating object.

For the executed initial data R'(0)=H R0, the total integral is additionally
evaluated by independent quadrature in inverse radius. With
rho=HR, eta=MH and kappa=eta/rho0³, the dimensionless integral is

`2 kappa integral_0^1 u² / sqrt(1-2 kappa u²+2 kappa u³) du`.

Its dependence on kappa, rather than mass scale separately, explains why two
examples can have the same local tidal history while crossing the horizon at
different proper times. The calculation uses proper time throughout; an areal
radius derivative above c is not a locally measured relative speed.

## Executed controls

| Case | eta | Horizon-crossing proper time Hs | Total external-tide integral | Analytical upper bound |
|---|---:|---:|---:|---:|
| Fiducial companion | 8.9044e-12 | 7.38909 | .0247834 | .0251617 |
| Tenfold companion mass, larger initial separation | 8.9044e-11 | 6.88555 | .0537662 | .0556038 |
| Compact control | .001 | 1.20784 | .0247834 | .0251617 |
| Stronger control | .02 | .202872 | .0261441 | .0265657 |

The first two initial separations match the dimensionless distance scales used
previously, but the background is now exactly de Sitter and the observer is
a test geodesic. These are not the earlier reciprocal pair trajectories.
All four integrations pass through the cosmological horizon in regular
coordinates. The maximum scaled geodesic-energy residual is 9.02e-16.
All numerical integrals lie below the analytical upper bounds. The integrated
values and independent inverse-radius quadratures agree to floating-point
accuracy; this residual is not an interval enclosure. The full suite now has
**61 passing tests**, in addition to the separate symbolic curvature checks.

![Exact curvature across the horizon](../figures/kottler_curvature.png)

The fiducial and compact-control curvature histories coincide because their
initial kappa values coincide; one curve hides the other in the right panel.
Dots mark each trajectory's horizon crossing, not a discontinuity in curvature.

## What this resolves, and what it does not

It rejects the stronger concern that a cosmological horizon necessarily destroys
the local decaying-tide picture. Static-coordinate divergences are not tidal
singularities here. It leaves the important original limitation intact:
constructing a finite-size, self-gravitating local system in this background
requires controlled spatial-gradient, velocity and backreaction corrections.
Exact single-centre metrics cannot simply be superposed to supply that proof.

Publication potential remains a specialized-methods possibility rather than
an original-physics claim. The next useful theoretical target is an explicit
finite-region remainder bound that can be inserted into the accumulated
disturbance budget. A quantitative simulation-derived use case and external
algorithm comparison remain separate, unfinished requirements. No extra
population sweep was run because it would not answer the geometric question.

## Reproduce

```bash
python scripts/check_kottler_curvature.py > results/kottler_symbolic.log 2>&1
python scripts/run_kottler.py > results/kottler_run.log 2>&1
python -m pytest -q
```

The symbolic metric calculation took 4.7 seconds. Exact inputs, four summary
rows and 2,404 trajectory samples are in `results/kottler/`. No interval-
validated geodesic integration or finite-size GR confinement claim is made.
