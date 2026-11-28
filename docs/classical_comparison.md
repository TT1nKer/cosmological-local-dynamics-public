# A stronger classical comparison changes the classification assessment

Date: 2026-11-14. Same warm initial distribution, same 2907 exact binary64
tracer states, same horizon, and the **same previously verified source work
budget** on each row. No numerical particle history supplies a proof input.

The classical combination of an effective-potential barrier and a lower
travel-time bound certifies **1307** states at `T=1`, compared with the prior
fixed-boundary test's **1254**. At `T=.25` the counts are **2417 versus 1320**.
Every previous certificate is retained. These results reject a coverage
advantage for the old classifier against this stronger comparator. The
continuous-source proof remains necessary and unchanged. The comparison
does not extend that proof beyond `T=1`.

## 1. Shared assumptions and the energy budget

Write the spherical source mass as `m(t,r)`, total mass as `M`, and outward
net mass current as `F(t,r)`. Thus `partial_t m = -F`. The Newtonian potential
is normalized to zero at infinity:

```
Phi(t,r) = -integral_r^infinity m(t,s)/s^2 ds.
partial_t Phi(t,r) = integral_r^infinity F(t,s)/s^2 ds.
```

For the fixed repulsive coefficient `alpha` and conserved squared specific
angular momentum `j`, the tracer energy satisfies

```
H(t) = vr(t)^2/2 + j/(2r(t)^2) + Phi(t,r(t)) - alpha*r(t)^2/2,
H'(t) = partial_t Phi(t,r(t)).
```

The existing warm proof supplies a bound on gross positive source traffic,
which also bounds positive net current:

```
integral_0^T dt integral_0^infinity [F(t,s)]_+/s^2 ds <= W.
```

Consequently, on **the entire proved interval**,

```
H(t) <= H(0)+W = Ecap.
```

This uses the same `work_upper` as the old test, including its outward
rounding. It does not assume energy conservation for a tracer in an evolving
source. The stationary core has zero net current; its internal particle
traffic is not charged. The source is still the bounded outer waterbag with
the independently validated core gap described in the warm reports.

## 2. Classical barrier and speed comparison

Nonnegative mass and `m(t,r)<=M` give `Phi(t,r)>=-M/r`. Define

```
Ustar(r) = j/(2r^2) - M/r - alpha*r^2/2,
Q(r) = 2[Ecap-Ustar(r)].
```

Along a tracer, `vr^2<=Q(r)`. This comparison remains valid inside the source;
the point-mass potential is a lower bound, not an assumed source geometry.
If any radius `x` strictly between the initial radius and outer boundary
satisfies `Q(x)<0`, continuity prevents crossing it during `[0,T]`. The
same applies at the outer boundary.

There is an exact relation to the previous classifier. Because the initial
boundary `b=.9` lies outside the initial source,

```
Ecap-Ustar(b)
 = (vr0^2+vt0^2)/2-j/(2b^2)-integral_r0^b m(0,s)/s^2 ds
   +alpha*(b^2-r0^2)/2+W
 = G0+W.
```

Thus the old test is precisely the classical energy barrier evaluated at
one fixed radius. Searching intermediate radii can only improve that test
in exact arithmetic. The production code checks the boundary first, and
the audit verifies containment of the old certified set.

The effective-potential reduction and radial travel-time integral are
classical; see [David Tong, *Dynamics and Relativity*, sections 4.2.1 and
4.3](https://www.damtp.cam.ac.uk/user/tong/relativity/four.pdf), read on
2026-11-14. The adaptation to the shared finite-time work bound is proved
above; this reference is not presented as a theorem about our evolving
waterbag. Neither the energy test nor the travel-time integral is claimed
historically novel.

## 3. A rigorous finite-time test, including turning trajectories

Partition `[r0,b]` into radial cells `I_k=[x_k,x_(k+1)]`. Use Arb interval
arithmetic to obtain strict positive upper bounds `q_k >= sup_(I_k) Q`.
Then the time needed to reach `b` is bounded below by

```
tau_lower = sum_k (x_(k+1)-x_k)/sqrt(q_k).
```

If `tau_lower>T`, the tracer cannot reach `b` during the source's certified
interval. This does not require monotonically outward motion. Define a
continuous, piecewise linear function `A(r)` with slope `1/sqrt(q_k)` in
each cell and `A=0` for `r<=r0`. Before the first crossing of `b`,

```
d A(r(t))/dt = vr/sqrt(q_k) <= 1
```

almost everywhere. Inward portions decrease `A` or leave it zero. Hence a
first crossing at time `tau` requires `tau>=A(b)=tau_lower`.

This cellwise argument also works when the implementation has not detected
a narrow forbidden region. It only needs the positive upper speed bound
on each cell actually traversed. An unresolved test never asserts escape.
The formula with the exact integral `integral dr/sqrt(Q)` is used only for
independent numerical checks when its integrand is positive.

All mathematical model parameters are decimal strings; initial states and
the saved work endpoint are interpreted as exact binary64 values. Initial
potential, squared angular momentum, energy, full radial intervals, square
roots, sums and strict comparisons are enclosed by Arb. The final time
lower endpoint is rounded downward. The main run uses 128 bits; a 192-bit
control checks a matched configuration. No floating optimizer is trusted
to certify a potential extremum: a strictly negative `Q` at an enclosed
midpoint is already a sufficient barrier.

## 4. Results and cost

All counts below use 2048 radial cells, 128-bit arithmetic and boundary `.9`.
The two widths remain `dv=.005,dj=.0005` and the kick remains `.015`.

| Horizon | Previous fixed boundary | Boundary + interior barriers | Barriers + travel time | Added states |
|---|---:|---:|---:|---:|
| .25 | 1320 | 1326 | **2417** | 1097 |
| .5 | 1298 | 1302 | **1710** | 412 |
| .75 | 1287 | 1291 | **1432** | 145 |
| 1 | 1254 | 1256 | **1307** | 53 |

At `T=1`, 128, 512 and 2048 radial cells yield 1297, 1305 and 1307
certificates. Membership increases under these refinements. The 192-bit
512-cell run retains exactly the 128-bit classifications. Replacing the
source by the previously saved finer source enclosure also gives 1307
certificates; two states change from travel-time to barrier certificates.

The minimum positive time margin in the main `T=1` run is about
`.0008642057`; at `T=.25` it is `.0002665631`. The narrowest reported margin
is `.0000224074` in the `T=.5` run, and is still strictly positive in Arb.

The old classifier takes about `.032` seconds for 2907 states in the main
case. The new 128-, 512- and 2048-cell classifiers take about `1.74`, `6.31`
and `24.83` seconds. Both reuse exactly the same precomputed source proof;
these are **classifier costs only**. The stronger coverage costs more, so
this is not dominance in both coverage and speed. The complete 14-case
calculation takes about 161 seconds on this machine.

![Matched coverage and computational cost](../figures/classical_comparison.png)

The four existing independently evolved particle/quadrature controls have
zero crossings among the new 1307 certified states. Their largest observed
radius is about `.824427`. The finest `T=.25` control has zero crossings
among the 2417 new certificates, with maximum radius `.897075`. These are
adverse numerical checks, not proofs about unsampled initial states or
continuum errors. They reuse saved controls of the same physical initial
model; no external solver was added here.

## 5. Consequences for the research direction

The earlier comparison against an elementary acceleration/time-of-flight
bound was too weak to establish a useful classification advantage. A
standard energy-based time bound improves the old classifier substantially,
especially on short horizons. The work now has a stronger available tracer
classification method and a concrete negative result for a superiority
claim about the old fixed-boundary test.

This does not invalidate the continuous-source enclosure, which both
classifiers need. It also does not prove permanent confinement, a complete
radial period, new cosmological physics, or historical originality. Even
the finite-time barrier certificates depend on a work bound established
only through the stated horizon.

The main unresolved mathematical step remains a fixed-width source
enclosure for at least a full reference radial period. Preserving phase
correlations is more consequential than optimizing this radial quadrature
further. An independently validated trajectory solver could give another
useful comparator, but is no longer needed to reject the old classifier's
coverage superiority in these cases. radVP's published-case dynamical
impact remains a separate, unfinished branch.

## 6. Reproduction and validation record

```
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/run_classical_comparison.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/reproduce_classical_headlines.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python scripts/audit_classical_comparison.py
PYTHONPATH=src python scripts/analyze_classical_comparison.py
PYTHONPATH=tmp/validation:src OPENBLAS_NUM_THREADS=1 python -m pytest -q
```

The full suite has **124 passing tests**. New tests include exactly soluble
ballistic/parabolic cases, an interior barrier with allowed endpoints,
an independent potential formula, inward initial velocities and rejection
of invalid source/work inputs. The independent artifact audit performs
**145010 checks**, including 52 flight integrals at 80 decimal digits,
strict barrier margins, energy-cap endpoints, refinement membership,
precision agreement, saved numerical controls and input/source/output
hashes. The two headline state tables are separately reproduced byte for
byte. This validation is not external mathematical peer review.

An exploratory SciPy calculation is retained separately and never supplies
a certificate. One initial unit-test fixture chose an energy above the
intended interior barrier; it correctly failed the expected assertion.
Corrected the fixture to place the energy between the boundary and interior
potential values. No production inequality was changed to make that test
pass. Raw logs, receipts and per-state results are in
`results/classical_comparison/`.
