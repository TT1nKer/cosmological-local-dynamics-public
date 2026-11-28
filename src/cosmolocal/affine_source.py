"""Continuous-in-radius affine-sheet force, not a validated continuum solver.

Each label segment is mapped affinely into radius. Velocity/angular streams
are quadrature nodes. The projected mass is continuous, including folded
segments, and never replaced by a staircase particle CDF.
"""
import numpy as np


def sheet_mass(radii, segment_masses, query=None, return_profile=False):
    """Exact CDF of the defined reconstruction in real arithmetic.

    Floating endpoint sweep; supports overlaps and folds, rejects collapsed
    nonzero-length label segments. No continuum accuracy claim is made.
    """
    r = np.asarray(radii, dtype=float)
    dm = np.asarray(segment_masses, dtype=float)
    if r.ndim != 2 or dm.shape != (r.shape[0]-1, r.shape[1]):
        raise ValueError('expected nodes x streams and masses per segment')
    if not (np.isfinite(r).all() and np.isfinite(dm).all()) or np.any(r <= 0) or np.any(dm < 0):
        raise ValueError('positive finite radii and nonnegative finite masses required')
    delta = np.diff(r, axis=0)
    if np.any(delta == 0):
        raise ValueError('collapsed radial segment is singular')
    lo, hi = np.minimum(r[:-1], r[1:]).ravel(), np.maximum(r[:-1], r[1:]).ravel()
    density = (dm/abs(delta)).ravel()
    edges = np.r_[lo, hi]
    order = np.argsort(edges, kind='stable')
    edge = edges[order]
    starts = np.r_[0, np.flatnonzero(np.diff(edge) != 0)+1]
    x = edge[starts]
    jump = np.add.reduceat(np.r_[density, -density][order], starts)
    slope = np.cumsum(jump)[:-1]
    raw = np.r_[0., np.cumsum(slope*np.diff(x))]
    total = float(dm.sum())
    error = abs(float(raw[-1])-total)
    if error > 1e-9*max(total, 1.) or slope.min(initial=0.) < -1e-9:
        raise ArithmeticError('endpoint sweep lost mass or positivity')
    target = r if query is None else np.asarray(query, dtype=float)
    if not np.isfinite(target).all():
        raise ValueError('finite queries required')
    k = np.searchsorted(x, target, side='right')-1
    kk = np.clip(k, 0, len(x)-2)
    out = raw[kk]+slope[kk]*(target-x[kk])
    out = np.where(target <= x[0], 0., np.where(target >= x[-1], total, out))
    # Only the explicit exterior branches use exact endpoint masses. Interior
    # values are neither clipped nor renormalized, so sweep errors stay visible.
    if return_profile:
        return out, dict(radii=x, radial_density=slope, cumulative_mass=raw,
                         mass_balance_error=error, minimum_raw_density=float(slope.min(initial=0.)))
    return out


def bulk_response(s, eta, zeta, t, model):
    """Interior first-order coherent and zero-mean stream response.

    A sharp spatial edge violates this formula's uniform first-order
    validity. It is a diagnostic reference, never a source certificate.
    """
    from .cold_shells import shell_fields
    r, _, _, _, wc2, u, _ = shell_fields(s, model)
    z = model.numbers()
    ws2 = wc2+z['shell_mass']/z['width']/r**2
    wc, ws = np.sqrt(wc2), np.sqrt(ws2)
    mean = u/wc*np.sin(wc*t)
    spread = eta/ws*np.sin(ws*t)+zeta/r**3/ws2*(1-np.cos(ws*t))
    velocity = u*np.cos(wc*t)+eta*np.cos(ws*t)+zeta/r**3/ws*np.sin(ws*t)
    return r+mean+spread, velocity
