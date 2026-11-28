# Fixed extended profiles and constant external tides

Second cycle, 2026-11-06. [E] denotes established ingredients, [D] derivations
checked here. A sufficient condition in an idealized ODE is neither a new
physical law nor a numerically validated interval enclosure.

## 1. Mass conventions and spherical profiles [E, D]

Keep the first cycle's **reference** mass and units fixed:
`R_ref=(G M_ref/H_Lambda²)^(1/3)`, `tau=H_Lambda Delta t`. The dimensionless
profile total mass is `m=M_total/M_ref`; it need not equal one. All profile
mass is excess above the separately included homogeneous background. The
profile is stationary in physical coordinates; no accretion, stripping or
back reaction is modeled. These are Newtonian models, not new exact metrics.

| Profile | Phi(r) | g(r)=dPhi/dr | Enclosed excess mass |
|---|---|---|---|
| Point | `-m/r` | `m/r²` | `m` |
| Plummer | `-m/sqrt(r²+s²)` | `m r/(r²+s²)^(3/2)` | `m r³/(r²+s²)^(3/2)` |
| Hernquist | `-m/(r+s)` | `m/(r+s)²` | `m r²/(r+s)²` |

The normalizations are defined by these equations; they do not import a
software library's amplitude convention. In particular, galpy's Hernquist
`amp` is twice total mass ([official documentation](https://docs.galpy.org/en/v1.8.0/reference/potentialhernquist.html)).

For every extended shape we compare two protocols:

1. `m=1`: equal total excess mass, hence different enclosed mass at launch.
2. Set `M_enc(r0)=1` at the common `r0=.49`: equal local gravitational force
   at launch, with different total mass and force at other radii.

Even protocol 2 does not match the entire force history or the potential up
to a constant. Different outcomes are therefore not a coordinate effect.

For fixed squared angular momentum `J>0`, the radial potential is
`U=Phi+J/(2r²)-alpha r²/2`, and circularity requires

\[
J_c(r)=r^3 g(r)-\alpha r^4.
\]

The fold satisfies `3g+r g'-4 alpha r=0`. For Plummer its positive-radius
equation is `m(r²+4s²)/(r²+s²)^(5/2)=4 alpha`; for Hernquist it is
`m(r+3s)/[r(r+s)³]=4 alpha`. The implemented profiles have one positive
maximum of `J_c` when a well exists. Their outer extrema move inward as
alpha increases. The first-cycle energy-work identity and sufficient
conditions therefore carry over with this U. The centrifugal divergence
excludes central collision. No assumption of slow cosmological evolution is
needed in these comparisons.

## 2. Three-dimensional model and exact work [D]

Let `q` be the physical position in reference units, `r=|q|`, and K a constant
symmetric matrix in a fixed nonrotating frame. The experiments use trace-free
K, but the energy identity requires only symmetry and constancy:

\[
\mathbf q''=-g(r)\frac{\mathbf q}{r}+\alpha(\tau)\mathbf q+K\mathbf q,
\quad
E=\tfrac12|\mathbf q'|^2+\Phi(r)-\tfrac12\alpha r^2
  -\tfrac12\mathbf q^T K\mathbf q,
\]
\[
E'=-\tfrac12\alpha' r^2\le0,
\qquad \mathbf L'=\mathbf q\times(K\mathbf q).
\]

Here K is the **acceleration** gradient; tidal-tensor sign conventions in
other papers may differ. There are no Coriolis terms. A distant object's
local tidal expansion motivates K, but assuming it stays constant at all
times and radii is a synthetic test, not a self-consistent two-halo model.
In particular, the proofs of asymptotic escape below concern this ODE.

## 3. General forbidden-sphere condition [D]

At any radius b and any future epoch, with `alpha<=1`,

\[
V(b,\hat n,\tau)\ge B(b)
 :=\Phi(b)-\tfrac12[1+\lambda_{\max}(K)]b^2.
\]

If at time tau* `r<b` and `E<B(b)`, no subsequent crossing of that sphere is
possible: E cannot increase, whereas kinetic energy at a crossing is
nonnegative. Any b giving this strict separation suffices. Optimizing B is
only a way to improve coverage. An approximate maximizer is still a valid
chosen sphere; failure to find a maximum weakens coverage rather than
invalidating a returned inequality.

**Regularity matters.** A smooth Plummer core (`s>0`) plus a forbidden outer
sphere gives global continuation and spatial confinement. For a singular
point centre or the nondifferentiable Hernquist centre, an outer sphere by
itself does not rule out collision. The code also demands an exactly
conserved nonzero angular momentum component before returning `bound` for
those models. Otherwise it keeps the state unresolved and stops sufficiently
close approaches. It never labels collision as ordinary binding.

Conversely, `E>B` is **not an escape certificate**. It merely permits access
energetically, without establishing that the dynamics reaches an exit.

## 4. Symmetry can strengthen the forbidden boundary [D]

For `K=diag(k_t,k_t,k_z)`, `L_z` is exactly conserved, though the full vector L
generally is not. Resolve kinetic energy into meridional and azimuthal parts.
At fixed radius b the latter is `L_z²/(2 b² sin² theta)`. Writing
`u=sin² theta`, an improved lower bound on total energy at the sphere is

\[
B_z(b)=\Phi(b)-\tfrac12 b^2-\tfrac12 k_z b^2
 +\min_{0\le u\le1}
 \left[\tfrac12(k_z-k_t)b^2u+\frac{L_z^2}{2b^2u}\right].
\]

If `Delta=k_z-k_t>0` and `L_z!=0`, the minimizer is
`u*=min(1, |L_z|/(sqrt(Delta)b²))`. If `L_z=0` and Delta is positive, take
u=0 by continuity. For Delta nonpositive the minimum is at u=1. This is an
ordinary constrained effective-potential construction; novelty is unverified.

For exact isotropy, all of L is conserved and the radial effective potential
gives the stronger full-L condition. Exact symmetry here is checked as part
of the specified mathematical model, not inferred from near equality of
floating-point entries. The implementation supports the z-aligned axial
form used in the experiments; it does not detect arbitrarily rotated axes.
Such rotations could improve coverage, not invalidate existing conditions.

Using an approximately conserved `L_z` as if it were exact would be invalid
for an unlimited future. In particular, a constant tiny nonsymmetric torque
has no finite bound on its total future impulse from small amplitude alone.
Losing this certificate does not imply discontinuous physical trajectories
or actual escape under arbitrarily small symmetry breaking.

## 5. Outward radial comparison [D]

Without assuming any conserved angular momentum,

\[
r''=\frac{|\mathbf v|^2-\dot r^2}{r}-g(r)
       +\alpha r+\frac{\mathbf q^TK\mathbf q}{r}
 \ge -g(r)+[\alpha+\lambda_{\min}(K)]r.
\]

Each supported profile has decreasing `g(r)/r` for positive r. If at one
time `beta=alpha+lambda_min>0`, `beta r-g(r)>0`, and `r'>=0`, subsequent
outward motion only strengthens the inequality. Since alpha is monotone,
radial acceleration remains strictly positive. No finite limiting radius is
possible, and r diverges in the model. The implementation requires positive
numerical margins and records this condition separately from a plotting
radius stop. Restricting `lambda_min>-1` permits a positive late beta; it is
not a requirement that every launch satisfies the escape criterion.

## 6. What changes if the assumptions change?

For a changing profile and external tide,

\[
E'=\partial_\tau\Phi-\tfrac12\alpha' r^2
     -\tfrac12\mathbf q^T K'\mathbf q.
\]

The sign need not remain negative. Even when mass growth lowers Phi and
keeps E decreasing, it also changes the future boundary energy; the same
fixed-envelope proof needs a uniform future lower bound on that boundary.
For a general perturbation one would need a justified upper bound W on
future energy increase and a future boundary lower bound B, then compare
`E+W<B`. Such bounds were **not implemented or tested** this cycle. Neither
the present certificates nor exact angular-momentum assumptions are licensed
by an observed near symmetry alone.

## 7. Executed refinement: bounded torque over a finite horizon [D]

The exact-symmetry failure motivated one additional experiment. Let
`K=K0+D`, where K0 is exactly axial, D is constant and symmetric, and
`||D||_2<=epsilon`. The **current state** q*,v* is fixed and known; its unknown
past is not being reconstructed. The following bound covers all such future
D, rather than treating a small torque as zero.

Before the first crossing of a sphere b, for `0<=t-t*<=T`,

\[
|L_z'|=|[\mathbf q\times D\mathbf q]_z|\le\epsilon r^2
 \le\epsilon b^2,\qquad
|L_z(t)|\ge\ell_T:=\max(0,|L_z(t_*)|-\epsilon b^2T).
\]

The unknown initial energy is bounded above by

\[
E_*^+=\tfrac12|\mathbf v_*|^2+\Phi(r_*)-\tfrac12\alpha_*r_*^2
       -\tfrac12\mathbf q_*^T K_0\mathbf q_*+\tfrac12\epsilon r_*^2.
\]

Replace Lz by ell_T in the axial envelope from §4, and subtract another
`epsilon b²/2` to bound the unknown perturbing potential at the sphere:

\[
B_T(b)=\Phi(b)-\tfrac12 b^2+
 \mathcal A(b,\ell_T;k_t,k_z)-\tfrac12\epsilon b^2.
\]

Here A is the minimum angular/centrifugal term calculated in §4. If
`r*<b` and `E_*^+<B_T(b)`, then **every constant symmetric perturbation in
the specified norm ball** keeps the particle inside b for at least T. The
proof is again contradiction at a first crossing: before it the torque
bound is valid, at it the minimum kinetic/potential energy is B_T, and actual
E cannot have increased above E_*^+.

The implementation searches 512 candidate spheres and restricts this new
routine to smooth Plummer profiles. It gives a sufficient duration, not an
optimal one. A failed inequality does not imply escape or failure of another
possible sphere. It does not cover an arbitrary time-dependent D(t), because
the work sign used here would be lost. It does not cover errors in the
supplied position, velocity, mass profile or background parameters.

In `run_robust_horizon.py`, the supplied state is the nominal orbit's state
at tau=2. The uncertain **future** begins from that state. Twelve additional
integrations challenge the certificate with different fixed tensor directions.
Those samples check the implementation; they are not the mathematical reason
the bound covers an entire uncertainty ball. The derivation is an elementary
finite-time barrier comparison; its originality remains unestablished.
