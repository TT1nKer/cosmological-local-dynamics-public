# Phase information, sharp edges and a reference retaining mass rearrangement

Research date: 2026-11-14. This advances the fixed-width warm-source investigation;
it does **not** extend the certified physical horizon beyond T=1.

**Subsequent result:** the [physical energy/current bootstrap](energy_bootstrap.md)
now closes the unchanged-width source through T=2.6. It bypasses a uniform
reference-trajectory error estimate. The findings below remain the record
of the phase/edge investigation that preceded that closure.

## Findings and decisions

The interior linearized source has two positive oscillator modes. Retaining
their phase removes the artificial instability of an absolute-value scalar
comparison. However, the sharp spatial edges introduce a **first-order** mass
term that this interior linearization misses. An exact kinematic counterexample
establishes the obstruction, independently of any simulation or stream folding.

A modified reference retains the complete enclosed-mass rearrangement while
freezing the smooth radial coefficients. It has a convex, nonnegative crossing
potential and a conserved weighted energy for sufficiently regular solutions.
This gives a conditional all-time **mean-square** bound for that reference.
It does not give a uniform support bound for the reference or the physical source.

In full-period numerical controls, this reference reduces the global final-time
position difference from first-order to approximately second-order in the tested
perturbation scale. At the original widths on the edge-refined grid, the difference
at T=2.4 falls from .00332969 for the bulk formula to .000193289 for the new
reference, about 17 times smaller. These are differences between numerical
models, not certified errors against the physical continuum solution.

| Hypothesis | Test | Decision |
|---|---|---|
| Signed bulk modes remove the unstable scalar majorant | Explicit projection, positive eigenvalues, Arb bounds | True for the defined interior reference |
| Its mass remainder is uniformly quadratic up to the sharp edges | Exact uniformly shifted slab | False |
| Earlier folding was solely a staircase-particle artifact | Evolve an affine continuous mass reconstruction | Cannot dismiss it that way; negative slopes persist numerically |
| Retaining exact mass ranks repairs the leading edge discrepancy | Conditional force identity and four amplitude scales | Supported analytically at the force level and numerically at final time |
| The new reference proves physical confinement over a period | Required uniform transport/source enclosure | Not established |

## 1. Model and the interior modes

Keep the original main model: core mass .5, core radius .2, outer mass
M_s=.5, inner radius a=.35, width b=.1, and alpha=1. With normalized uniform
stream measure dnu, write dmu=M_s ds dnu and

$$
r_0(s)=a+bs,\quad m(s)=M_c+M_s s,\quad
j(s)=m(s)r_0(s)-\alpha r_0(s)^4.
$$

Initially R=r0, V=u(s)+eta, J=j(s)+zeta, where u=.015 sin(2 pi s),
eta is uniform on [-.005,.005], and zeta on [-.0005,.0005], independently.
J is the **squared** specific angular momentum. Outside the core,

$$\ddot R=\frac{j+\zeta}{R^3}-\frac{M_c+F_R(R)}{R^2}+\alpha R,$$

where F_R is the enclosed outer mass of the evolving configuration.
Set d=R-r0, mean displacement mu(s)=average_nu d(s,nu), L0=M_s/b, and

$$\omega_c^2=\frac{m}{r_0^3}-4\alpha,\qquad
B=\frac{L_0}{r_0^2},\qquad \omega_s^2=\omega_c^2+B.$$

Away from the spatial edges, a regular small-displacement expansion gives
F_R(R)=M_s s+L0(d-mu)+higher-order terms. The resulting reference is

$$\ddot d+\omega_c^2d+B(d-\mu)=\frac{\zeta}{r_0^3}.$$

Mean eta and zeta vanish. Thus mu''+omega_c^2 mu=0, while the zero-mean
relative displacement oscillates at omega_s. The explicit solution is

$$
d_{\rm bulk}=
\frac{u}{\omega_c}\sin(\omega_c t)
+\frac{\eta}{\omega_s}\sin(\omega_s t)
+\frac{\zeta}{r_0^3\omega_s^2}[1-\cos(\omega_s t)].
$$

At each s, the stream-mean projection P is orthogonal in the stream-mass
inner product. K=omega_c^2 I+B(I-P) is self-adjoint and positive. Its
eigenvalues are omega_c^2 on coherent motions and omega_s^2 on zero-mean
motions. The constant angular forcing only shifts the equilibrium.

Whole-label Arb evaluation, 256 cells at 128 bits, encloses the frequencies
in [2.6367600,2.8087339] and [5.6252876,6.9658981] and gives the all-time
reference displacement bound **.006744688821**. This bound sums amplitudes
and need not be attained. A 192-bit control and independent 80-digit samples
are saved. Every output explicitly sets `certified_source=false`.

## 2. An exact obstruction at a sharp edge

Consider a configuration with initial radius uniform on [a,c], c=a+b,
independently shifted by uniform[-e,e], where 0<e<b/2. Every individual
stream still has positive label slope b and the mean displacement is zero.
Its outer CDF is exactly

$$
F_e(r)=\frac{M_s}{4be}\{(r-a+e)_+^2-(r-a-e)_+^2
 -(r-c+e)_+^2+(r-c-e)_+^2\}.
$$

At r=a,

$$F_e(a)-F_0(a)=\frac{M_s e}{4b}=1.25e.$$

The interior first-order prediction at fixed r is -L0 times the mean
displacement, hence zero. The remainder divided by e stays at 1.25;
dividing by e^2 diverges as e decreases. At the innermost displaced label
R=a-e, the true outer mass is zero while an unclipped bulk expression
would assign -L0 e. Deep inside the slab the symmetric shifts cancel exactly.

Consequently the bulk formula cannot have a uniform O(e^2) CDF remainder
over this sharp-edged configuration class. Folding is not needed for the
failure. This is a kinematic configuration, **not a proposed dynamical solution**.
It refutes an approximation assumption, not the stability of the source.

## 3. Keep the mass rank, freeze only smooth coefficients

Define a different, self-consistent reference by

$$
\ddot d=-\omega_c^2(s)d
-\frac{F_R(R)-M_s s}{r_0(s)^2}+\frac{\zeta}{r_0(s)^3}.
$$

The full CDF in this equation includes clipped edges, overlapping streams
and radial folds. It is not replaced by the interior linearization. This
remains a nonlinear continuum problem; it is not a closed-form solution of
the physical Vlasov problem.

For configurations with no radial atoms and enough regularity for the
following differentiation, define the crossing potential

$$
P[R]=\int_{s<s'}[R(s,\nu)-R(s',\nu')]_+\,d\mu\,d\mu'.
$$

It is nonnegative and convex, and can be written

$$
P[R]=\frac14\iint|R-R'|\,d\mu\,d\mu'
-\int M_s(s-\tfrac12)R\,d\mu.
$$

To verify the identity, split the double integral into s<s' and s>s',
use [x]+=(|x|+x)/2, and integrate each label's mass before and after it.
The variational derivative is

$$\frac{\delta P}{\delta R}=F_R(R)-M_s s.$$

Indeed the derivative of the first term is F_R(R)-M_s/2 and the linear
term supplies the rest. At radial atoms a subgradient convention is needed;
no existence/uniqueness theorem through such atoms is asserted here.

The weighted energy is

$$
\mathcal E=\int\left[\frac{r_0^2\dot d^2}{2}
+\frac{r_0^2\omega_c^2d^2}{2}-\frac{\zeta d}{r_0}\right]d\mu+P[R].
$$

Differentiating gives the reference equation multiplied by r0^2 dot d,
so dE/dt=0. The weighting r0^2 is essential. With

$$
C=\int\frac{\zeta^2}{2r_0^4\omega_c^2}d\mu,
$$

completion of the square gives

$$
\mathcal E+C=\frac12\int r_0^2\dot d^2d\mu
+\frac12\int r_0^2\omega_c^2
\left(d-\frac{\zeta}{r_0^3\omega_c^2}\right)^2d\mu+P[R].
$$

Let k*=inf_s r0^2 omega_c^2>0 and E0 the initial energy. Triangle
inequality in the weighted L2 norm yields the mass-normalized bounds

$$
\left(\frac1{M_s}\int d^2d\mu\right)^{1/2}
\leq\frac{\sqrt{2(E_0+C)}+\sqrt{2C}}{\sqrt{k_*M_s}},\qquad
\left(\frac1{M_s}\int\dot d^2d\mu\right)^{1/2}
\leq\sqrt{\frac{2(E_0+C)}{a^2M_s}}.
$$

For sufficiently regular energy-conserving reference solutions these hold
for all their times of existence. Arb integration encloses E0<=4.930405e-6,
C<=1.129294e-7 and k*>=.9337867681. The corresponding RMS displacement
and speed bounds are **.005343509** and **.012832783**. This does not prove
global regular existence or pointwise support, and applies to the reference,
not the physical source. A small exceptional mass can evade an L2 bound.

### A conditional physical-force defect bound

Evaluate both equations on the **same** configuration, with |d|<=D and
r0-D>Rc. Let delta_m=F_R(R)-M_s s and
f_s(r)=j(s)/r^3-m(s)/r^2+alpha r. The difference is exactly

$$
\mathcal R=f_s(r_0+d)+\omega_c^2d
+\zeta[(r_0+d)^{-3}-r_0^{-3}]
-\delta_m[(r_0+d)^{-2}-r_0^{-2}].
$$

Coupling to the initial positions, without any stream-order assumption,
gives F0(x-D)<=F_R(x)<=F0(x+D). The clipped initial CDF is globally
L0-Lipschitz, so |delta_m|<=2L0 D. Taylor's theorem then gives

$$
|\mathcal R|\leq
\frac12\sup_{|r-r_0|\leq D}|12j/r^5-6m/r^4|D^2
+\frac{3d_jD}{(r_0-D)^4}
+\frac{4L_0D^2}{(r_0-D)^3}.
$$

This is quadratic when D and dj shrink together. It holds at the sharp
edges and for folded configurations. Whole-label interval bounds are saved
for D=.01 times scales 1,.5,.25,.125 and the matching angular widths.
Their force caps are .06508351, .01506849, .00363174 and .00089181.
These conservative caps are **conditional instantaneous defects**, not
integrated trajectory errors. Comparing two evolved solutions requires
additional control of their different CDFs; the force identity alone does
not supply that control or prove the assumed tube.

## 4. Numerical tests and adverse controls

The new solver reconstructs radius affinely along each initial-label
segment. Each segment contributes its exact real-arithmetic uniform radial
CDF, with orientation handled by its endpoint minimum and maximum. An
endpoint sweep sums the continuous mass profile, including folds. Interior
mass values are neither clipped nor renormalized. Completely collapsed
segments are rejected. The velocity/angular variables use tensor Gauss
quadrature, plus zero-weight endpoint characteristics as support probes.
Those probes are not extra mass and are not proved support extrema.

The physical equations and the full-rank reference are integrated by
velocity Verlet. No numerical trajectory is used as a continuum certificate.
Conserved-energy diagnostics are computed on the reconstruction; this
collocation integrator is not claimed to exactly conserve a discrete
finite-element Hamiltonian.

Nine physical runs reach T=2.4: a stationary control; 128/3, 256/5 and
512/7 uniform label/velocity resolutions; a time-step control; a cosine
label grid concentrated at both edges; and three reduced-amplitude tests.
The main widths remain unchanged in the resolution comparisons. Scaling
tests multiply the kick and both velocity widths together, solely to
diagnose an asymptotic order. Seven paired full-rank runs are retained.

| Perturbation scale | Bulk formula: max-time interior error | Bulk formula: max-time global error | Full-rank reference: final-time global difference |
|---:|---:|---:|---:|
| 1 | 6.65878e-4 | 4.64907e-3 | 1.93289e-4 |
| .5 | 1.61355e-4 | 2.35620e-3 | 4.66035e-5 |
| .25 | 4.00598e-5 | 1.18698e-3 | 1.13802e-5 |
| .125 | 1.00017e-5 | 5.96075e-4 | 2.75200e-6 |

The interior is s in [.1,.9]. Max-time errors use saved time samples over
[0,2.4], not continuous-time suprema. The last column compares only T=2.4;
it must not be read as a maximum over time. Successive halving orders are
2.045,2.010,2.002 for the interior bulk formula; .980,.989,.994 globally;
and 2.052,2.034,2.048 for the full-rank final-time comparison. This finite
range of scales is evidence, not a convergence theorem. The figure compares
all three formulas at the same final time in its scaling panel.

Halving dt from .0005 to .00025 at 256/5 changes the physical final
positions by at most 5.30e-8 and the reference by 6.21e-8. The full-rank
final difference is .000168552 at 256/5, .000181725 at 512/7, and
.000193289 on the 256/5 cosine grid. Thus its precise coefficient remains
spatial/velocity-resolution sensitive; the time step is not the dominant
uncertainty. The sampled physical support at 512/7 stays in
[.3458273184,.4531054178]. Its absolute energy drift is 6.32e-9;
the fine reference's drift is 9.50e-10. These diagnostics do not bound the
continuum integration or quadrature error.

Negative same-stream radial slopes occur near both edges with this
continuous mass force, including positive-weight streams. At final time,
the fine uniform run has such cells only within label distance .010743 of
an edge; their mass fraction is .002276. The cosine run gives .010225 and
.002574. Minimum slopes remain mesh-sensitive (about -.592 and -.866
among positive-weight streams). Therefore neither a precise continuum
caustic time nor derivative convergence is established. Radial projection
folding does not mean that the full phase-space flow ceases to be invertible,
or that matter escapes.

![Phase modes, edge errors and full-rank numerical comparison](../figures/phase_response.png)

## 5. Checks, provenance and reproduction

The full suite has **134 passing tests**. The separate audit records **7,238
checks**, including exact rational pair-potential and gradient identities,
symbolic force expansion, independent edge integrals, 80-digit challenges
of the Arb outputs, direct O(N^2) segment-CDF comparisons, and a different
integration-by-parts formula for physical self energy. These are independent
code paths within this project, not external peer review. One full physical
run and its reference repeat bit-identically in saved arrays and byte-identically
in CSV; NPZ container timestamps are intentionally excluded from that comparison.

Source/input/output hashes are in the separate execution, reference,
refinement and analysis receipts under `results/phase_response/`. Earlier
warm certificates and classical-comparison artifacts are unchanged. Main
physical executions took about 189 seconds, the first six references 82
seconds, and the fine reference 83 seconds on this machine; these are
diagnostic timings, not controlled performance benchmarks.

```bash
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_phase_response.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_edge_reference.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_rank_refinement.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/reproduce_phase_controls.py
MPLCONFIGDIR=/tmp/cosmolocal-mpl PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/analyze_phase_response.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/audit_phase_response.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

`tmp/validation` is the existing local python-flint installation; an environment
with the declared validation dependency installed can omit it. A fresh full
rerun must execute these dependent stages in order, since downstream receipts
hash the exact upstream artifacts.

## 6. Prior art, publication scope and next step

Continuous phase-space reconstruction and resolving folded sheets have
substantial prior art. Colombi and Touma's 2014 waterbag method follows
adaptive boundaries in planar one-dimensional Vlasov–Poisson. It is relevant
background, not the same algorithm as this radial affine-label/discrete-velocity
diagnostic. [Primary paper, introduction and algorithm](https://arxiv.org/html/1404.5175v1).
The oscillator projection, convex pair potential and energy completion used
here are elementary constructions; historical originality is unverified.

The useful project-level result is a sharper diagnosis and a tested replacement
reference: simply restoring the bulk phases cannot remove the leading sharp-edge
term. The replacement handles that term, but leaves a nonlinear stability problem.
The next proof needs a transport-error estimate that permits folding and converts
the reference and defect information into **uniform physical support/current
control**. A density or appropriate full-phase-space regularity estimate may
provide the missing ingredient; this is a research hypothesis, not a solved step.
Further amplitude sweeps alone would not fill the gap. No new cosmological
effect, full-period physical certificate, or submission-ready original theorem
is claimed, and no new external message or submission was made.
