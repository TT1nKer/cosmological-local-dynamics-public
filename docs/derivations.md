# Model and derived sufficient conditions

**Evidence labels:** [E] established framework; [D] derivation checked in this
project. Mathematical validity within the stated model is distinct from
astrophysical applicability and from numerical error control.

## 1. What local expansion means [E]

Geodesic deviation in an orthonormal, freely falling FLRW frame gives the
isotropic relative acceleration `d²ξ^i/dt²=(ä/a)ξ^i`, with the curvature sign
convention `R^i_{0j0}=-(ä/a)/c² δ^i_j`. It does not impose `ṙ=Hr` on a bound
orbit. The latter describes a particular cosmological congruence.

In the weak-field, slow-motion McVittie limit, with physical/areal radius r,

\[
\ddot r=-\frac{GM}{r^2}+\frac{L^2}{r^3}+A(t)r,
\qquad A(t)=\frac{\ddot a}{a}=H^2+\dot H.
\]

The approximations require `GM/(c²r) << 1`, `Hr/c << 1`, and slow local motion.
They do not require `A r³/(GM) << 1`; the experiment deliberately works where
the cosmological term appreciably changes the outer orbital potential.
[Carrera & Giulini](https://arxiv.org/abs/0810.2712),
[Nandra et al., Eq. 56](https://arxiv.org/abs/1104.4458).

M here is the fixed central mass excess of this embedding. In a vacuum Kottler
region the corresponding weak-field term is `A=Lambda c²/3`. Replacing it by
`ä/a` changes the surrounding matter distribution. These are different physical
models, not merely two coordinates for the same finite-density environment.

For dust, `A=Lambda c²/3-4πG rho_m/3`. Algebraically,

\[
-\frac{GM}{r^2}-\frac{4\pi G\rho_m}{3}r
=-\frac{G[M+(4\pi/3)\rho_m r^3]}{r^2}.
\]

Thus a supplied *total enclosed mass* must not also receive the same background
matter contribution a second time. Our M is never fitted to an observed halo.

## 2. Dimensionless form [D]

Let `H_Lambda=H0 sqrt(Omega_Lambda)`,
`R=(GM/H_Lambda²)^(1/3)`, `x=r/R`, `tau=H_Lambda(t-t_initial)`, and
`J=L²/(GM R)>0`. Then

\[
x''=J/x^3-1/x^2+\alpha(\tau)x,
\quad U(x,\tau)=\frac{J}{2x^2}-\frac1x-\frac{\alpha(\tau)x^2}{2}.
\]

For flat dust + Lambda, neglecting radiation,

\[
\eta=\operatorname{asinh}\!\left[
\sqrt{\Omega_\Lambda/\Omega_m}\,a_i^{3/2}\right]+\frac32\tau,
\quad h=H/H_\Lambda=\coth\eta,
\]
\[
\alpha=1-\tfrac12\operatorname{csch}^2\eta,
\quad \alpha'=\tfrac32\operatorname{csch}^2\eta\coth\eta>0.
\]

The classifier is restricted to initially accelerating epochs, `alpha(0)>0`.
It uses the known future limit `alpha_inf=1`; it is not valid for arbitrary
dark-energy histories or unknown future cosmology.

## 3. Frozen circular orbits and the moving barrier [D, known result]

At a fixed epoch, stationarity gives `J=x-alpha x⁴`. The radial epicycle
frequency at a circular point is

\[
\kappa^2=U_{xx}=x^{-3}-4\alpha.
\]

The fold is at `x_f=(4 alpha)^(-1/3)` and
`J_crit(alpha)=3 x_f/4`. For `0<J<J_crit` there is an inner minimum `x_s`
and an outer maximum `x_u`. The force-balance radius for a particle with
zero angular momentum is `alpha^(-1/3)`. These are three distinct quantities.

Our initially circular family sets `v0=0` and `J=x0-alpha0*x0⁴` at launch.
This makes the first and second radial derivatives zero **at one instant**;
the changing background generally destroys exact circularity immediately.

At the outer root,

\[
\frac{dx_u}{d\alpha}=\frac{x_u^4}{1-4\alpha x_u^3}<0.
\]

The outer barrier therefore moves inward as alpha increases.

## 4. Energy and barrier accounting [D]

Define `E=v²/2+U`. Direct differentiation gives

\[
\frac{dE}{d\tau}=-\frac12\alpha' x^2\le0.
\]

Energy is not conserved. It is a mistake to infer confinement just because
it decreases: the escape barrier also decreases. If
`B=U(x_u,tau)-E`, then

\[
B'=\frac12\alpha'(x^2-x_u^2).
\]

Inside the outer saddle, B decreases. The energy gained/lost relative to the
barrier depends on the radius traversed while the tide changes. Two states with
the same initial E and J but opposite radial velocities can therefore acquire
different later E. Static time-reversal arguments do not apply to their shared
future background history.

## 5. Sufficient confinement condition [D]

Assume fixed `J>0`, `alpha' >= 0`, `alpha <= 1`, and `J<J_crit(1)`.
Let `b=x_u(J,1)` and `U_b=U(b,alpha=1)`. At any time tau*, if

\[
0<x(\tau_*)<b,\qquad E(\tau_*)<U_b,
\]

then x remains bounded above and away from zero for all future time in this ODE.

**Proof.** E cannot increase. At the fixed radius b,
`U(b,tau)=U_b+(1-alpha(tau))*b²/2 >= U_b`. A first crossing of b would require
`E>=U(b,tau)>=U_b`, contradicting `E<=E(tau*)<U_b`. At the origin the positive
centrifugal term diverges faster than `-1/x`, uniformly over the bounded range
of alpha, so the energy upper bound also excludes x approaching zero. The ODE
then has a regular continuation in a compact radial interval. This is a
sufficient condition, not an instantaneous necessary-and-sufficient classifier.

The energy-barrier proof extends to a fixed spherical potential Phi(x) if a
finite forbidden boundary and an inner barrier still exist. A claim that this
elementary comparison argument is new would require a much broader search.

## 6. Sufficient escape conditions [D]

**Moving outer saddle.** If `x>x_u(J,alpha(tau))` and `v>=0`, then the force is
outward. Since alpha increases, x_u decreases. The trajectory stays outside
with positive outward motion. It cannot approach a finite limiting radius:
the eventual force would remain positive there. Therefore x grows without
bound in the weak-field ODE.

**No future well.** If `J>J_crit(1)` strictly, continuity provides a future epoch
after which `J>J_crit(alpha)` by a positive amount. The radial force is then
positive at every x and has a positive global minimum: it diverges at both
zero and infinity and has no zero. Hence v eventually becomes positive and x
diverges, regardless of the initial radial direction.

The degenerate equality case is intentionally unresolved. For the moving
saddle test, position alone is insufficient: an inward-moving particle can be
overtaken by the shrinking saddle. The implementation checks velocity too.

These statements concern the weak-field ODE's future continuation. Actual
trajectories far beyond the local region ultimately require full GR; the code
stops plotting at `x=2` and does not claim its Newtonian asymptote describes
motion through cosmological horizons.

## 7. Near-boundary escape delay [D]

As alpha approaches 1 exponentially, linearization around the late outer
saddle gives `z''=lambda_u² z`, where

\[
\lambda_u^2=4-x_u^{-3}>0.
\]

If a one-parameter launch family crosses the stable manifold transversely,
the growing-mode coefficient is proportional to the launch displacement delta.
The time to a fixed outer radius then has the asymptotic form

\[
\tau_{\rm exit}=-\lambda_u^{-1}\log|\delta|+C+o(1).
\]

This is the usual hyperbolic-saddle residence-time law. It explains why a long
period of near-constant radius cannot, by itself, establish future confinement.
The measured slope in this project is a consistency check, not a new law.

## 8. Independent coordinate and relativistic formulations [E, D]

Writing `x=a q` gives

\[
q''+2h q'=\frac{J}{a^4q^3}-\frac{1}{a^3q^2},
\quad q_0=x_0/a_i,\quad q'_0=(v_0-h_0x_0)/a_i.
\]

The Hubble friction in this coordinate equation is not an additional physical
drag. Transforming back recovers the same physical radius; this is directly
checked numerically. A further Cartesian implementation has no centrifugal
term in its RHS and independently conserves angular momentum.

For the exact McVittie audit, use
`epsilon=GM/(c²R)`, `f=1-2epsilon/x`, `sigma=H_Lambda * proper_time`,
`u=dx/dsigma`, `T=dtau/dsigma`. Nolan's Eqs. 13-15 become

\[
\frac{du}{d\sigma}=x\sqrt f\,h' T^2+
(1-3\epsilon/x)J/x^3-1/x^2+xh^2,
\]
\[
\frac{dT}{d\sigma}=\frac h{\sqrt f}
( -1+3\epsilon/x)\frac h{\sqrt f}T^2
-\frac{2\epsilon}{x^2 f}Tu,
\]
\[
-(f-\epsilon h^2x^2)T^2-
\frac{2\epsilon xh}{\sqrt f}Tu+
\frac{\epsilon u^2}{f}+\frac{\epsilon J}{x^2}=-1.
\]

Initial `u=0` and `du/dsigma=0` determine the GR angular momentum separately;
the comparison imposes the same kind of momentarily circular initial data,
not numerically identical J at finite epsilon. The implementation stays in the
regular `f>0, f-epsilon h²x²>0` region.
[Nolan (2014)](https://arxiv.org/abs/1408.0044).

The weak-field certificates have **not** been proved for these exact equations.
Agreement of selected trajectories does not give a uniform GR error bound
arbitrarily close to the escape separatrix.
