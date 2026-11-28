# Finite transport energy and a self-consistent profile benchmark

2026-11-06. Follow-up to [profile evolution and timing](profile_evolution.md).

这次查明了两个不同的限制。第一，先前无截断 Plummer 分布的全局伸缩
需要无限大的流动动能，不能直接解释为有限能量星系晕的演化。加入有限
截断后，部分逃逸仍然存在；因此原有机制并未被这个问题推翻。第二，已有
的 Kurth 自洽解可以永久振荡且保持束缚，但我们的累计质量侵蚀预算会发散。
后者揭示了判据忽略动力学关联造成的根本局限，而非宇宙学新效应。

The work separates four levels: a necessary continuity/energy condition,
prescribed finite-support profile experiments, a known exact kinetic family,
and an all-future proof for that family. None establishes a realistic halo
history, generic kinetic stability, or an original-physics discovery.

## 1. A continuity obstruction in the previous interpretation

Use the project's units, with G absorbed into the mass parameter. An
untruncated Plummer density and its enclosed mass are

\[
 \rho(r,s)=\frac{3Ms^2}{4\pi(r^2+s^2)^{5/2}},\qquad
 m(r,s)=\frac{Mr^3}{(r^2+s^2)^{3/2}}.
\]

Assume fixed M, no central source/sink, and a density history obtained by
changing s(t) at every radius. The integrated continuity equation fixes the
mean radial mass velocity:

\[
 \partial_t m=-4\pi r^2\rho\bar u_r,
 \qquad \bar u_r=\frac{\dot s}{s}r.
\]

This is a condition on the mean radial flux; individual particles need not
follow homologous trajectories. Angular averaging gives the same necessary
condition even if the velocity distribution is not spherically symmetric.
Jensen's inequality implies

\[
 K\geq\frac12\int\bar u_r^2\,dm
 =\frac{\dot s^2}{2s^2}I,\qquad I=\int r^2\,dm.
\]

For Plummer, I diverges logarithmically. Consequently any nonzero scale rate
in this *global, mass-conserving, untruncated* interpretation requires infinite
kinetic energy. Random motions or tangential currents cannot lower this bound.
Mass finiteness alone does not imply a finite second moment. This does not
invalidate integrating tracers in an externally specified potential; it
invalidates calling that particular global source history a finite-energy
halo without additional qualification. No priority claim is made for this
elementary continuity argument.

## 2. A finite cutoff with an explicit kinetic floor

Truncate at r=κs, leaving the interior density amplitude M unchanged. The
physical total mass is now

\[
 M_\kappa=M\frac{\kappa^3}{(1+\kappa^2)^{3/2}},\qquad
 I_\kappa=3Ms^2J_\kappa,
\]
\[
 J_\kappa=\operatorname{asinh}\kappa-z-\frac{z^3}{3},\quad
 z=\frac{\kappa}{\sqrt{1+\kappa^2}},\quad
 J_\kappa\sim\log(2\kappa)-\frac43.
\]

The boundary moves with its adjacent mean mass flow. The discontinuous
density edge satisfies continuity in the weak sense. The potential with
zero at infinity is

\[
 \Phi_\kappa(r,s)=
 \begin{cases}
 -M/\sqrt{r^2+s^2}+M/[s(1+\kappa^2)^{3/2}],&r\leq\kappa s,\\
 -M_\kappa/r,&r\geq\kappa s.
 \end{cases}
\]

Both potential and force match at the edge. Interior force is identical to
the original Plummer force, and interior relative potential depths are
unchanged. This matching is why we do **not** renormalize M to keep the old
total mass after truncation. With κ=20 and M=1.0156590782315549, the physical
mass is 1.0118622243254671, or 99.6262% of M.

The gravitational self-energy and kinetic floor are

\[
 W_g=-\frac{3M^2}{s}\int_0^\kappa\frac{x^4}{(1+x^2)^4}\,dx,
 \qquad K_{\rm bulk,min}=\frac32MJ_\kappa\dot s^2.
\]

For a quintic smoothstep s=s₀+Δs S((t-t₀)/T), max S'=15/8. Thus the
illustrative restriction max K_bulk,min ≤ η|W_g(s₀)| requires

\[
 T\geq\frac{15\Delta s}{8}
 \sqrt{\frac{3MJ_\kappa}{2\eta|W_g(s_0)|}}.
\]

This bounds a **minimum instantaneous bulk kinetic energy relative to the
initial gravitational self-energy magnitude**. It does not bound total
injected feedback energy, random kinetic energy, or net potential-energy
change. In particular, η=1% does not mean that only 1% energy was supplied.
The prescribed source still need not satisfy the Vlasov momentum equation.
Passing this necessary test is not a sufficient dynamical construction.

## 3. Matched finite-support experiment

We reused the same 24 recorded initial states and their unperturbed first
pericentres. All initial radii and the previously certified unperturbed
orbits lie inside the initial cutoff, r=1. Each history expands .05→.06.
Compare an onset at .2 with an onset max(0,t_peri−T/2), selected separately
for each tracer. This remains a stress test; it is neither a common physical
halo history nor a population fraction.

| Ramp duration T | Peak bulk floor / gravitational energy magnitude | Early: retained / escape | Pericentre: retained / escape |
|---:|---:|---:|---:|
| .002 | 51.9977 | 24 / 0 | 4 / 20 |
| .0144219 | 1 | 24 / 0 | 4 / 20 |
| .0456060 | .1 | 24 / 0 | 7 / 17 |
| .1000000 | .0207991 | 24 / 0 | 14 / 10 |
| .1442189 | .01 | 24 / 0 | 15 / 9 |

There are 240 new radial trajectories, no unresolved outcomes, and 164
positive terminal scalar checks using 128-bit Arb. The two earlier ramp
durations reproduce the earlier counts after truncation. Four implicit
Radau controls agree, with maximum radius difference 4.16e-10. The largest
energy/work residual over the primary scan is 9.79e-9. All short ramps are
explicit integration segments with at least 12 steps, preventing an adaptive
step from skipping an entire episode.

Escape witnesses cross r=2 outward, beyond (Mκ/α(t))^(1/3). Since enclosed
mass ≤ Mκ and α is positive and nondecreasing, their radial acceleration
remains positive thereafter. Retained endpoints have a certificate ball
wholly inside the final cutoff, where the previously proved Plummer relative
depth is exact. The terminal *computed state* is treated as exact in the
Arb checks; there is no interval ODE error tube.

The earlier deliberately near-barrier 5% closed core excursion also survives
the cutoff: the fixed profile remains bound; the closed excursion reaches
r=2 at τ=4.3572954 after returning to s=.05. Its peak bulk kinetic floor is
.13203|W_g,0|. These two additional trajectories are separate from the 240
scan trajectories. They are prescribed-potential counterexamples, not
demonstrations of a self-consistent feedback process.

**Decision:** reject “all of the escape was caused by infinite transport
energy.” Also reject “the finite-cutoff energy condition validates physical
halo evolution.” The necessary restriction reduces some escape counts but
does not settle physical realizability.

## 4. A known self-consistent finite-energy benchmark

The Kurth distribution supplies a compact exact weak Vlasov–Poisson family.
The classic construction and its restricted nature are discussed by
[Kunze (2021)](https://arxiv.org/html/2107.01541v1). An explicit positive-Λ
scaling equation is already given in §3.5 of
[Fimin (2026)](https://www.scirp.org/journal/paperinformation?paperid=154837).
Time-dependent isotropic focusing has an earlier beam-physics construction
by [Mitchell, Hwang & Ryne (2021)](https://accelconf.web.cern.ch/ipac2021/papers/wepab248.pdf),
whose self-force sign differs from gravitational attraction. We independently
check the gravitational identities below; none is presented as a new kinetic
solution. See the [reading-scope audit](../references/related_work.md).

Write the normalized unit-ball distribution as

\[
 Q_K(X,V)=\frac{3}{4\pi^3}
 [1-|X|^2-|V|^2+|X\times V|^2]^{-1/2}
\]

on its positive support with |X×V|<1, and zero otherwise. For C>0, put

\[
 f(t,q,v)=\frac{M}{C^{3/2}}
 Q_K\left(\frac qR,\frac{Rv-\dot Rq}{\sqrt C}\right),\qquad
 \ddot R=\frac C{R^3}-\frac M{R^2}+\alpha(t)R.
\]

Integration over velocities gives uniform density 3M/(4πR³) inside R.
Its own Poisson force is −Mq/R³ there. Along its physical characteristics,
the transformed variables satisfy

\[
 \dot X=\frac{\sqrt C}{R^2}V,\qquad
 \dot V=-\frac{\sqrt C}{R^2}X.
\]

They undergo a harmonic rotation with angle θ'=√C/R². The invariants
S=|X|²+|V|² and L_n²=|X×V|² imply

\[
 \max_\theta|X|^2=\frac{S+\sqrt{S^2-4L_n^2}}2<1
\]

on the support. Thus the assumed interior force is consistent for all
occupied characteristics, not an imposed hard wall. The phase Jacobian is
C^(3/2), and the distribution transports itself. Its integrable phase-space
edge singularity and sharp density boundary make this a special weak family,
not a smooth generic equilibrium or a nonlinear stability theorem.

The LCDM version treats this local mass component separately from a prescribed
homogeneous background tide, using the same Newtonian mass-excess convention
as the rest of the project. It is not a global self-consistent FLRW spacetime
or a relativistic embedding theorem.

All energy terms are finite:

\[
 I=\frac{3MR^2}{5},\quad
 K=\frac{3M}{10}\left(\dot R^2+\frac C{R^2}\right),\quad
 W_g=-\frac{3M^2}{5R},\quad W_{\rm ext}=-\frac{3M\alpha R^2}{10}.
\]
\[
 E_{\rm tot}=\frac{3M}{5}\left[
 \frac{\dot R^2}{2}+\frac C{2R^2}-\frac M R-\frac{\alpha R^2}{2}\right],
 \qquad \dot E_{\rm tot}=-\frac{3M}{10}\dot\alpha R^2.
\]

## 5. An all-future confinement proof that retains the scale dynamics

Take exact parameters M=1, R₀=2/5, C=234/625 and Ṙ₀²=719/15000 with
positive Ṙ₀. In constant α=1 the scale oscillates between
R_min=0.345712960719717 and R_max=.48. Its energy lies .10875946 below
the outer scale barrier at .8144886685. The two finite turning points and
the one-dimensional autonomous energy integral give periodic motion for all
time; this does not follow merely from a finite trajectory plot.

There is also a simple common all-future certificate for constant α=1 and
the project's LCDM background. Let

\[
 e_\alpha=\dot R^2/2+C/(2R^2)-1/R-\alpha R^2/2,\quad
 V_1(R)=C/(2R^2)-1/R-R^2/2.
\]

Since α'≥0 and α≤1, e_α(t)≤e_α(0) and V₁(R)≤e_α(t). At a=.3 and b=.6,
both boundary potential values exceed e_α(0), so neither can be reached
from R₀=.4. Exact rational arithmetic gives the smaller boundary margins

\[
 \min\{V_1(a),V_1(b)\}-e_\alpha(0)
 =\begin{cases}1781/30000,&\alpha=1,\\
 168397/4110000,&\text{LCDM},\end{cases}
\]

with LCDM α₀=211/274. Therefore .3<R(t)<.6, and every occupied particle has
|q(t)|<.6 for all future time. This uses the known collective dynamics and
the known phase invariants. It is a standard energy barrier applied to an
exact family, not a new general confinement principle. The proof's rational
initial parameters are independent of roundoff in the numerical trajectory.

## 6. Why cumulative negative mass variation loses this solution

Choose any fixed b>R_max. For the uniform ball,

\[
 D(0,b;R)=\int_0^b\frac{m(u;R)}{u^2}du
 =\frac{3M}{2R}-\frac M b.
\]

Every expansion from R_min to R_max adds

\[
 \Delta\mathcal W=\frac{3M}{2}
 \left(\frac1{R_{\min}}-\frac1{R_{\max}}\right)
 =1.2138596044
\]

to the previous negative enclosed-mass variation budget. Positive variation
during contraction does not refund that budget. The periodic solution repeats
the expansion forever, so W_∞=∞ although every particle stays bounded. For
any fixed inner boundary a<R_max the recurrent expansion also produces
strictly positive erosion over a nonempty radial interval; choosing a useful
fixed annulus does not remove the all-future divergence.

This does not contradict the earlier sufficient theorem: its finite-budget
premise is absent. It demonstrates a physically self-consistent regime that
this premise excludes. Replacing the dynamics by independent worst-case
negative variations discards correlations between the source scale, its
velocity, and tracer phase. The exact scaled invariant retains them. This
particular limitation is established here as a benchmark; its priority as
a methods observation has not been established.

## 7. Numerical verification and reproducibility

Both backgrounds were integrated to τ=20, each with the analytic density and
64 independently integrated physical characteristics. This is 128 numerical
characteristic checks across two coupled scale runs, not 128 independent
halos or an N-body force estimate. Sampling uses uniform X in the unit ball;
conditional velocities use |w|²~Beta(3/2,1/2), with radial velocity scaled by
√(1−|X|²). The initial sample and seed 6021 are saved.

The direct characteristics agree with the scaled harmonic solution to
3.97e-14 in position and 1.65e-13 in velocity. Total-energy/work residuals
are at most 2.00e-15. Two additional short Radau runs, each with three
characteristics, agree on scale and scale velocity to 6.42e-14. These are
checks of the exact family, not tests of generic perturbation stability.
The zero-tide Kurth period is checked against its published analytic formula.

The constant-Λ cumulative erosion is 12.5901 by τ=20; its divergence is
proved from periodicity above. The LCDM evolution has an all-future radius
bound from the rational certificate; no separate theorem about its
asymptotic oscillation amplitude is asserted.

![Finite-profile and kinetic benchmark](../figures/finite_profiles.png)

Run from the repository root:

```bash
PYTHONPATH=tmp/validation python -m pytest -q
python scripts/run_finite_profile_audit.py
python scripts/verify_finite_profile_analytics.py
python scripts/plot_finite_profiles.py
python scripts/update_manifest.py
```

The optional Arb dependency is installed under ignored tmp/validation, or
can be provided through the project's validation extra. The experiment
exited 0 in 135.61 seconds; the execution receipt, raw outcomes, four cutoff
controls, two kinetic controls, exact rational margins and test log are in
[results/finite_profiles](../results/finite_profiles/summary.json).

## 8. Decision and next uncertainty worth resolving

Do not keep enlarging the prescribed-profile mock grid. It cannot establish
a collisionless source history. Also do not improve a scalar erosion estimate
while keeping a finite-variation premise that already excludes a useful
self-consistent benchmark.

The next substantive question is whether a usable guarantee survives small
departures from the exact scaling family: retain collective scale/phase
information, bound the residual self-consistent force, and compare against
the old variation-only method under the same inputs. The answer may be
negative: special Kurth coherence need not survive generic perturbations,
and a finite-time numerical residual is not an all-future error budget.
An independent spherical Vlasov or shell-based calculation with controlled
resolution would test that assumption. No such perturbation calculation or
general all-future residual bound has yet been carried out.

Publication assessment remains research prototype with useful falsifications
and reproducible benchmarks. The new content narrows the physical scope and
identifies a concrete failure of the chosen uncertainty abstraction; it does
not yet justify an original-physics paper or a priority claim.
