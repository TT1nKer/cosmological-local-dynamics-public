# What a first-pass escape count measures inside a pulsating sphere

Research note, 19 November 2026. The question is whether escape statistics encode the radial shape of a weak gravitational oscillation, even when the clock phase of each incoming particle is lost. In the prescribed spherical potential below the answer depends on which radial profiles are allowed. Synchronized launches provide a way to distinguish a pair that ordinary counts cannot resolve at first order.

## The observable and its physical meaning

Use the known uniform-ball background and the escape barrier of the [first-pass escape model](../escape_population.md), with mass and outward tidal coefficient equal to one and radius $R=0.4$. Inside the sphere add the specific potential $\epsilon g(r)\sin(\Omega t)$, with $\Omega^2=R^{-3}-4$. The perturbation vanishes outside. Set its surface value and first radial derivative to zero. The exterior mass and barrier then remain fixed. The profiles constructed below are regular at the centre. Poisson's equation allows the corresponding bounded density perturbation to be added to the positive background at sufficiently small amplitude. Solving the collisionless matter evolution to generate these profiles is a separate physical constraint. The original Kurth breathing sphere supplies one self-consistent example of a time-dependent source.

Group incoming massless tracers by squared angular momentum $J$ and **absolute** deficit $\epsilon d$ below their own escape barrier $B(J)$. Launch inward with phases uniform in time, and count escape on the first passage. Initial conditions at the surface suffice since the exterior approach is static. At fixed $J,d>0$, in the weak-amplitude limit,

$$
P(J,d)=
\begin{cases}
\pi^{-1}\arccos(d/|A(J)|),&d<|A(J)|,\\
0,&d\ge |A(J)|.
\end{cases}
$$

At an amplitude zero the probability is zero for every positive deficit. This follows from integrating $\partial_t\Phi$ over the unperturbed passage. Time reflection about pericentre removes the sine part. The first-order work is $\epsilon A(J)\cos\phi$ with $\phi$ aligned to that pericentre. Returning outward with energy above the unchanged exterior maximum gives permanent escape. The entire first-order curve is therefore fixed by one number. In particular, the deficit at which a quarter escape satisfies $|A|=\sqrt{2}\,d_{25}$. Dividing each deficit by its own unknown amplitude in advance would erase this information. Estimation requires launch denominators, known background and a calibration of deficit and perturbation scale. A list of escaping stars alone supplies none of those denominators.

## Why varying angular momentum scans depth

Write $s$ for the outer saddle radius. Then $J=s-s^4$, $B=-1/(2s)-s^2$, and $\omega^2=R^{-3}-1$. Put $F=B+3/(2R)$, $D=(F^2-\omega^2 J)^{1/2}$, $L=R^2$. The critical interior orbit with time $t=0$ at pericentre satisfies

$$
r^2(t)=y+(z-y)\sin^2(\omega t),\qquad
y=J/(F+D),\qquad z=(F+D)/\omega^2 .
$$

The full first-pass family extends up to grazing at $J_g=0.4317417425$, where $s_g(s_g+R)^2=1$. Indeed $2R^2(B-V_J(R))=(R-s)^2((R+s)^2-1/s)$. This is positive for $s>s_g$, and at grazing the centrifugal acceleration points outward. The saddle always lies beyond the reference launch radius 0.6. Implicit differentiation at the inner root gives $dy/dJ=(1-y/s^2)/(2(F-\omega^2y))>0$. The family ranges from $y=0$ to $y=L$ with $z>L$ throughout, including the limits. Smaller angular momenta open up deeper layers.

Changing variables to $x=r^2$ in the two halves of the passage yields

$$
A(y)=\int_y^L\frac{K(y,x)g(\sqrt{x})}{\sqrt{x-y}}\,dx,\qquad
K(y,x)=\frac{\Omega}{\omega}
\frac{\cos\left[\frac{\Omega}{\omega}\arcsin\sqrt{(x-y)/(z(y)-y)}\right]}{\sqrt{z(y)-x}} .
$$

The kernel is positive since $\Omega<\omega$. It is smooth on the closed integration triangle, including the diagonal by the even cosine expansion. In particular $K(y,y)=\Omega/(\omega\sqrt{z-y})>0$.

**Uniqueness with a sign.** Every signed amplitude curve in the range determines one radial profile. To see this, apply the ordinary Abel integral to both sides. For $G(x)=g(\sqrt{x})$ this gives $Q(v)=\int_v^L H(v,x)G(x)dx$, where
$$
Q(v)=\int_v^L\frac{A(y)}{\sqrt{y-v}}dy,\qquad
H(v,x)=\int_0^1\frac{K(v+(x-v)t,x)}{\sqrt{t(1-t)}}dt .
$$
Here $H(v,v)=\pi K(v,v)>0$. Differentiation yields a backwards Volterra equation of the second kind, uniquely determining $G$. For smooth $A$ compactly supported in $(0,L)$, $Q'$ is smooth up to the endpoints, the solution is smooth and vanishes near $L$. Injectivity of the ordinary Abel integral ensures that this solution produces the specified $A$. This also establishes the range property used in the counterexample below. Generalized Abel injectivity is established inverse-problem theory. [De Hoop and Ilmavirta](https://arxiv.org/abs/1702.07625)

If $g\ge0$ in the chosen clock convention, positivity selects $A=|A|$. With full penetration coverage its shape is identifiable even from uniform-phase fractions. If all observed pericentres exceed $r_c$, changes in the perturbing potential supported strictly inside $r_c$ are invisible at first order. This limitation holds even with perfect phase information on those orbits.

## A pair with identical first-order counts

Choose smooth nonzero nonnegative bumps $a(y),b(y)$ whose supports are disjoint and strictly inside $(0,L)$. Set $A_1=a+b$ and $A_2=a-b$. By the preceding range argument both are produced by smooth radial potential profiles. Linearity and injectivity imply that those profiles are distinct even after allowing an overall sign. Yet $|A_1|=|A_2|$ on the whole interval. All uniform-phase escape fractions agree for every penetrative angular momentum and fixed positive scaled deficit in the weak limit.

Sign changes in the radial profile do not by themselves imply ambiguity. If the signed responses are real analytic on the connected interior, equality of their squares implies equality up to a single global sign by the identity theorem. The constructed smooth responses have intervals of exact zeros and need not be analytic. Even polynomial interior profiles can approach the smooth pair arbitrarily well in absolute amplitude data. The smooth profiles vanish near the surface, so approximate each $G(x)/(L-x)^3$ uniformly by polynomials and multiply back by $(L-x)^3$. The integral operator is bounded in the uniform norm. This observation concerns absolute errors in the inferred amplitude and gives no finite-amplitude identity or universal statistical error bound.

A synchronized measurement can detect the relative sign. Set the incoming clock using the known flight time to static pericentre. In a band where $a>0$ the kicks have the same sign at that clock setting. In a band where $b>0$ they have opposite signs. The first band anchors the clock convention for the second. Relative phase between the two bands can therefore separate the models even though both uniform-phase curves coincide to first order.

## Direct simulation

The C++ forward solver advances two-dimensional Cartesian orbits under the prescribed time-dependent force using velocity Verlet. It follows each orbit to its first outward surface crossing and classifies escape by the integrated work and the known exterior barrier. For the positive test profile we used

$$
g(r)=(1-u)^3\big[0.42+1.5\exp(-((u-0.38)/0.13)^2)\big],\quad u=r^2/R^2 .
$$

Only the bracket in incoming deficit where the escape fraction crosses one quarter, and the two aggregate counts at its ends, pass to the Python inverse. It estimates one constant per squared-radius bin with no fitted shape or smoothing penalty. Exact amplitudes for a separate control come from quadrature in time. The table measures relative Euclidean error over bin centres, equally weighted in squared radius, covering $0.04\le r\le0.4$. The samples are deterministic uniform clock grids. Their size describes quadrature precision rather than survey sample uncertainty.

| Radial bins | Phases per deficit | Perturbation scale | Step | Relative profile error |
|---:|---:|---:|---:|---:|
|16|128|0.0004|0.002|5.61%|
|32|128|0.0004|0.002|3.01%|
|32|128|0.0004|0.001|3.01%|
|32|128|0.0001|0.001|3.01%|
|32|512|0.0001|0.001|2.00%|

With 32 bins and 512 phases, the inferred amplitudes differ from quadrature by 0.36% in relative norm. Using exact amplitudes still gives 1.87% profile error on this discretization. Both the input and inferred profiles attain their largest sampled value in the bin centred at $r=0.23146$ or $0.579R$.

For the counterexample, discretize two smooth amplitude bumps and invert. Independently integrate the interpolated potential profiles in static-orbit time at 151 off-grid pericentres. Refining from 64 to 128 to 256 cells reduces the maximum absolute difference of the two amplitude magnitudes from 0.00143 to 0.000436 to 0.000151 (peak scale one). Their maximum signed difference on the finest check is 1.499. The relative distance between the two profiles, even after the best global sign choice, is 0.926 in the cell-centre norm.

Finally an independent Cartesian DOP853 solver integrates both interpolated potentials at finite $\epsilon=10^{-5}$, with 96 evenly spaced pericentre clocks and $d=0.375$. On the inner orbit (pericentre 0.2000), each model ejects 37 of 96. At the synchronized clock both eject. On the outer orbit (pericentre 0.34176), each ejects 31 of 96, but at the synchronized clock model 1 escapes and model 2 stays below the barrier on this pass. Their signed excesses there are $+3.75\times10^{-6}$ and $-1.12\times10^{-5}$. Direct mechanical energy and work classifications agree on every one of these launches. Equal integer counts in these two finite runs illustrate the limiting construction. Resolving higher-order differences would require a different precision study.

![Radial inverse test and the two profiles with matching leading escape data](../../figures/escape_inverse.png)

## Where this could lead

The new physical question is what information an **escape fraction without clock phase** can carry about an interior gravitational oscillation. Core re-expansion giving particles energy, sinusoidal work from periodic forcing and radial inversion from scattering all have prior art. Related results include collapse-driven ejection, Melnikov integrals for perturbed central forces, and ambiguity in central-potential inversions from scattering angles. These comparisons do not establish priority for this combination of observable, model and ambiguity theorem. [Joyce et al.](https://arxiv.org/abs/0811.2752) · [Letelier and Vieira](https://arxiv.org/abs/chao-dyn/9711019) · [Hendi, Henn and Leonhardt](https://arxiv.org/abs/cond-mat/0605637)

The most discriminating physical follow-up is to measure the signed response in a self-consistent collisionless evolution with a resolved radial mode and an independent source clock. Compare escape counts with the phase hidden and restored, while reserving angular-momentum bands for prediction. The existence of the counterexample within the spectrum of such a self-consistent source remains open. These experiments use synthetic tracers, a known background, a single frequency and one passage. They supply no determination of a cosmological parameter from astronomical data.

A [subsequent self-gravitating shell experiment](live_escape_modes.md) realizes the smooth first-order ambiguity for a cold circular-orbit sphere and tests how a density gradient breaks it. The finite-dispersion case is still open.

Reproduce with `OPENBLAS_NUM_THREADS=1 python3 scripts/check_escape_inverse.py` from the repository root (C++17 compiler, NumPy, SciPy and Matplotlib). [Numerical results and count brackets](../../results/escape_inverse/checks.json) · [Forward solver](../../scripts/simulate_escape_counts.cpp) · [Inverse and independent dynamics](../../scripts/check_escape_inverse.py)
