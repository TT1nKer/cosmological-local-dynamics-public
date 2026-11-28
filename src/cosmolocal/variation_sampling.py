"""Exact-orbit audit of time variation estimated from particle counts.

The stationary continuum source is the established Kurth equilibrium.
Particles here are independent characteristics of that exact source, not
an interacting N-body approximation. Phase theta = omega*t has period pi
for each radius. No numerical ODE or force solver is used in this module.
"""
import numpy as np
from scipy.special import ive


def iid_stationary_kurth(n, seed):
    """Independent samples of the normalized reduced equilibrium measure."""
    if n < 1:
        raise ValueError("positive sample size required")
    rng = np.random.default_rng(seed)
    radius = np.cbrt(rng.random(n))
    speed = np.sqrt(rng.beta(1.5, .5, n))
    mu = rng.uniform(-1, 1, n)
    q = np.column_stack((radius, np.zeros(n)))
    v = np.column_stack((speed * mu * np.sqrt(1-radius**2),
                         speed * np.sqrt(1-mu**2)))
    return q, v


def orbit_geometry(q, v):
    """r(theta)^2 = mean + amplitude*cos(2*theta-phase)."""
    q, v = np.asarray(q), np.asarray(v)
    q2 = np.sum(q*q, axis=1)
    v2 = np.sum(v*v, axis=1)
    dot = np.sum(q*v, axis=1)
    mean = (q2+v2)/2
    amplitude = np.hypot((q2-v2)/2, dot)
    phase = np.arctan2(dot, (q2-v2)/2)
    rmax = np.sqrt(mean+amplitude)
    # The angular-area identity avoids cancellation for nearly radial orbits.
    area = np.abs(q[:, 0]*v[:, 1]-q[:, 1]*v[:, 0])
    rmin = np.divide(area, rmax, out=np.zeros_like(area), where=rmax > 0)
    return mean, amplitude, phase, rmin, rmax


def crossing_phases(q, v, radius):
    """Outward/inward crossing phases in [0, pi), excluding tangencies."""
    if radius <= 0:
        raise ValueError("positive sphere radius required")
    mean, amplitude, phase, rmin, rmax = orbit_geometry(q, v)
    use = (rmin < radius) & (radius < rmax) & (amplitude > 0)
    angle = np.arccos(np.clip((radius**2-mean[use])/amplitude[use], -1, 1))
    outward = ((phase[use]-angle)/2) % np.pi
    inward = ((phase[use]+angle)/2) % np.pi
    return outward, inward, use


def binned_negative_variation(outward, inward, n, bins):
    """Exact endpoint-count variation over one radial period, mass = 1.

    Sparse accumulation permits bins >> N without allocating a time grid.
    Oppositely directed events within the same time bin cancel, as they do
    in actual differences of enclosed-mass snapshots.
    """
    if n < 1 or bins < 1 or bins != int(bins):
        raise ValueError("positive integer n and bins required")
    bins = int(bins)
    a = np.minimum((np.asarray(outward)/np.pi*bins).astype(np.int64), bins-1)
    b = np.minimum((np.asarray(inward)/np.pi*bins).astype(np.int64), bins-1)
    if bins <= max(64, 4*(len(a)+len(b))):
        delta = np.bincount(a, minlength=bins)-np.bincount(b, minlength=bins)
    else:
        _, inverse = np.unique(np.r_[a, b], return_inverse=True)
        delta = np.bincount(inverse[:len(a)], minlength=int(inverse.max(initial=-1))+1)
        delta -= np.bincount(inverse[len(a):], minlength=len(delta))
    return float(np.maximum(delta, 0).sum()/n)


def outward_flux(radius):
    """Probability flux per unit theta at a normalized sphere radius."""
    x = np.asarray(radius)
    return np.where((x > 0) & (x < 1), 2/np.pi*x*x*np.sqrt(np.maximum(1-x*x, 0)), 0.)


def poisson_variation_rate(radius, kappa):
    """IID joint-limit expected loss rate when N*delta_theta -> kappa.

    This is an asymptotic expectation, not a realization-wise error bound.
    It is not claimed for correlated, weighted, or self-consistent particles.
    """
    kappa = np.asarray(kappa)
    if np.any(kappa < 0):
        raise ValueError("nonnegative kappa required")
    j = outward_flux(radius)
    z = 2*kappa*j
    return j*(ive(0, z)+ive(1, z))


def event_work_per_period(q, v, lower=0., upper=1.):
    """Exact integral of crossing-count loss/r^2 over one phase period.

    Physical work multiplies this by M/R. Exactly radial orbits extending
    to the origin give an infinite contribution when lower=0.
    """
    if not 0 <= lower < upper:
        raise ValueError("require 0 <= lower < upper")
    *_, rmin, rmax = orbit_geometry(q, v)
    lo, hi = np.maximum(rmin, lower), np.minimum(rmax, upper)
    use = lo < hi
    with np.errstate(divide="ignore"):
        return float(np.sum(1/lo[use]-1/hi[use])/len(q))


def continuum_gross_work_per_period(lower=0., upper=1.):
    """Analytic crossing-based work, although true equilibrium erosion is zero."""
    if not 0 <= lower < upper <= 1:
        raise ValueError("require 0 <= lower < upper <= 1")
    def primitive(x):
        return x*np.sqrt(1-x*x)+np.arcsin(x)
    return float(primitive(upper)-primitive(lower))


def cic_outward_current(q, v, radius, dr):
    """Instantaneous mass loss rate at a radial CIC mesh boundary.

    Radius must be a mesh edge for comparison with RadialMassMesh. Away
    from the origin, its enclosed-mass particle kernel is exactly
    clip((radius+dr/2-r)/dr, 0, 1). Rates use normalized phase time.
    """
    if not 0 < dr < 2*radius:
        raise ValueError("positive shell width, away from the origin required")
    r = np.linalg.norm(q, axis=1)
    shell = (r > radius-dr/2) & (r < radius+dr/2)
    vr = np.sum(q[shell]*v[shell], axis=1)/r[shell]
    return float(vr.sum()/(len(q)*dr))


def cic_current_variance(radius, dr, n):
    """Exact IID variance of the equilibrium CIC current, including finite h."""
    if not 0 < dr < 2*min(radius, 1-radius) or n < 1:
        raise ValueError("shell must lie strictly inside (0,1); n positive")
    lo, hi = radius-dr/2, radius+dr/2
    def primitive(r):
        return r**3/4-3*r**5/20
    return float((primitive(hi)-primitive(lo))/(n*dr*dr))


def variation_upper_bound(times, mass_estimates, endpoint_errors, derivative_lipschitz):
    """Conditional real-arithmetic upper bound for true negative variation.

    Premises: |m(t_j)-estimate_j| <= error_j and m' is L_j-Lipschitz on
    each interval. Requires external justification of these premises; it
    does not infer continuum errors from a particle snapshot.
    """
    times, estimate = np.asarray(times), np.asarray(mass_estimates)
    error = np.broadcast_to(np.asarray(endpoint_errors), estimate.shape)
    dt = np.diff(times)
    lipschitz = np.broadcast_to(np.asarray(derivative_lipschitz), dt.shape)
    if estimate.shape != times.shape or np.any(dt <= 0) or np.any(error < 0) or np.any(lipschitz < 0):
        raise ValueError("incompatible data or negative bounds")
    endpoint = np.maximum(estimate[:-1]-estimate[1:]+error[:-1]+error[1:], 0)
    return float(np.sum(endpoint+lipschitz*dt*dt/6))
