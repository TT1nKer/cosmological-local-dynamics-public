# A conditional confinement bound retaining collective scale

Research derivation, 2026-11-07. The transformation and norm comparison below
use established phase-amplitude and logarithmic-norm methods. The application
and matched diagnostic comparison are being evaluated; no priority claim for
the underlying mathematics is made.

## Problem and quantifiers

Let a physical characteristic satisfy, with gravitational constant absorbed
in the units,

\[
 \ddot q=\left[\alpha(t)-\frac{m(t,|q|)}{|q|^3}\right]q.
\]

Assume a continuous central force on the relevant annulus and a positive
twice differentiable reference scale on [0,T], satisfying

\[
 \ddot R=\frac C{R^3}-\frac M{R^2}+\alpha R,\qquad C>0.
\]

Here m is the **actual** enclosed mass, which may be self-consistent, and M
is the reference mass. No claim that a general source remains uniform is
required. Define

\[
 X=\frac qR,\quad V=\frac{R\dot q-\dot Rq}{\sqrt C},\quad
 \omega=\frac{\sqrt C}{R^2},\quad
 \sigma(t,r)=\frac{R^2}{\sqrt C}
       \left[\frac M{R^3}-\frac{m(t,r)}{r^3}\right].
\]

Direct differentiation gives \(\dot X=\omega V\) and
\(\dot V=(-\omega+\sigma)X\). The physical angular momentum is constant;
the normalized area \(\ell=|X\wedge V|=|q\wedge\dot q|/\sqrt C\) is constant.

Let A be the largest singular value of the two-column matrix \(B=[X,V]\):

\[
 A^2=\frac{S+\sqrt{S^2-4\ell^2}}2,
 \qquad S=|X|^2+|V|^2.
\]

For 0<a<1 suppose an independently justified, integrable envelope obeys

\[
 |\sigma(t,r)|\le s_a(t)\quad
 (aR(t)\le r\le R(t),\ 0\le t\le T).
\]

**Conditional theorem.** If \(A(0)<1\), \(\ell\ge a\), and

\[
 A(0)\exp\left(\frac12\int_0^T s_a(t)\,dt\right)<1,
\]

then \(aR(t)<|q(t)|<R(t)\) on [0,T]. In particular a known upper bound
\(R(t)\le b\) implies confinement inside b on this interval. If the scale
bound, force envelope and strict inequality hold with T=infinity, the same
conclusion holds for all future time. A finite numerical trajectory does
not supply the latter hypotheses.

## Proof

Along the characteristic,

\[
 \dot B=BK,\qquad
 K=\begin{pmatrix}0&-\omega+\sigma\\\omega&0\end{pmatrix}.
\]

The symmetric part of K has eigenvalues \(\pm|\sigma|/2\). For every fixed
physical-space vector y, differentiation of \(|B^T y|^2\) therefore bounds
its upper growth by \(|\sigma||B^T y|^2\). Integrate and take the supremum
over unit y to obtain

\[
 A(t)\le A(0)\exp\left(\frac12\int_0^t |\sigma(u,|q(u)|)|\,du\right).
\]

This argument also covers coincident singular values without differentiating
an individual singular vector. When \(\ell>0\), the smaller singular value
is \(\ell/A\). Evaluating B on the first coordinate unit vector gives

\[
 \ell/A\le |X|\le A.
\]

Initially these inequalities put |X| strictly between a and 1. Until a first
exit from that annulus the assumed envelope applies, so the strict budget
inequality gives A<1. Then |X|<1 and |X|>=ell/A>ell>=a, contradicting either
exit. Continuation proves the conclusion. The ell=0 case is excluded here;
it can be treated separately if a regular force envelope reaches the origin.

## What information is retained

For an exactly uniform ball at scale R, m=M(r/R)^3 inside the ball and
sigma=0. The coherent motion has zero residual cost even if the ball expands
and contracts indefinitely. In contrast the earlier budget based on the
negative variation of m at each fixed physical radius spends a positive
amount in every expansion. The exact finite-energy Kurth example in
`finite_profiles.md` demonstrates that distinction without simulation.

This is a difference in information supplied to two sufficient conditions.
It is not a proof that an energy or variation method is incorrect, nor that
the coherent comparison universally dominates it. A static nonuniform
potential can have a positive residual relative to this chosen uniform
reference. Then the residual integral grows forever even for permanently
bound orbits, while the static effective-potential condition is exact for
the same outer barrier. An imperfect reference can therefore waste just as
much information as an imperfect variation budget.

The present numerical experiment uses a prescribed reference R solely in
the diagnostic. The evolved force is reconstructed from moving particles.
The residual supremum is evaluated exactly in radius for the chosen
piecewise constant-density mesh: m/r^3=A_cell/r^3+B_cell is monotone inside
each cell, so endpoints suffice. Time integration uses trapezoids. Source
sampling, time interpolation, particle approximation and roundoff are not
enclosed. Counts obtained from those integrals are **sampled candidates**,
not rigorous certificates for the continuum Vlasov equation.

## Prior work and the remaining contribution question

[Lund, Kikuchi and Davidson (2009), Appendix B](https://doi.org/10.1103/PhysRevSTAB.12.114801)
derive linear-force Courant-Snyder invariants through an envelope and phase
description. The present normalized coordinates belong to that established
framework. The differential norm estimate is standard logarithmic-norm
comparison; see [Söderlind (2006)](https://doi.org/10.1007/s10543-006-0069-9).

[Kunze and Ortega (2025), Theorems 1.5–1.6](https://arxiv.org/html/2512.07746v1)
already construct an infinite-dimensional family of weak equilibria with
uniform density and surrounding periodic weak solutions. Neither the
existence of pulsation nor nonuniqueness of a uniform-density kinetic state
is a new result here. Our nonhomologous kick instead investigates a changing,
nonuniform density. The useful research claim to test is the quantitative
benefit and limitations of retaining a collective reference in a confinement
diagnostic, with the errors of self-consistent force reconstruction exposed.
