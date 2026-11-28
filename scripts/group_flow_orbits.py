"""Cold expanding shells ending at an observed radius, including a temporary past change in a(t)."""
from functools import lru_cache

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator

G = 4.30091e-9  # Mpc (km/s)^2 / solar mass
OM = .3
OL = 1 - OM
B = 1.5 * np.sqrt(OL)


def cosmic_time(a):
    """Age in units of 1/H0 in the reference flat dust + Lambda cosmology."""
    return np.arcsinh(np.sqrt(OL / OM) * np.asarray(a)**1.5) / B


def background(t, delta):
    ref = (np.sqrt(OM / OL) * np.sinh(B * t))**(2/3)
    start, stop = cosmic_time(.3), cosmic_time(.9)
    phase = np.clip((t-start)/(stop-start), 0., 1.)
    offset = delta * np.sin(np.pi*phase)**4
    return ref, ref * np.exp(offset)


class ShellGrid:
    """Scale out (G M0/H0^2)^(1/3), then invert the ordered non-colliding shells."""
    def __init__(self, delta, power=1, initial=.1, growing=False, steps=440, labels=3601):
        self.delta = delta
        if growing:
            # First-order growing-mode momentum accumulated before our initial time.
            pre = quad(lambda a: a**(power-2)/np.sqrt(OM/a**3+OL), 0, initial)[0]
        else:
            pre = 0.
        q = np.linspace(.2, 16., labels)
        momentum = -pre/q**2
        # Uniform steps in log(reference scale factor) resolve the early evolution.
        nodes = cosmic_time(np.geomspace(initial,1.,steps+1))
        mid = (nodes[:-1]+nodes[1:])/2
        t = np.vstack((nodes[:-1],mid,nodes[1:]))
        ref, a = background(t, delta)
        speed_coeff = 1/a**2
        force_coeff = ref**power/a
        self.kernel = float(np.sum(np.diff(nodes) * (force_coeff[0]+4*force_coeff[1]+force_coeff[2])/6))
        self.kernel += pre
        # Every shell accelerates inward in comoving radius; one falling below
        # the numerical floor cannot return to the retained branch above it.
        floor = .08
        for i, dt in enumerate(np.diff(nodes)):
            v0, vm, v1 = speed_coeff[:,i]
            g0, gm, g1 = force_coeff[:,i]
            x1 = v0*momentum
            p1 = -g0/np.maximum(q, floor)**2
            x2 = vm*(momentum + dt*p1/2)
            p2 = -gm/np.maximum(q + dt*x1/2, floor)**2
            x3 = vm*(momentum + dt*p2/2)
            p3 = -gm/np.maximum(q + dt*x2/2, floor)**2
            x4 = v1*(momentum + dt*p3)
            p4 = -g1/np.maximum(q + dt*x3, floor)**2
            q = q + dt*(x1+2*x2+2*x3+x4)/6
            momentum = momentum + dt*(p1+2*p2+2*p3+p4)/6
        keep = q > floor
        if not np.all(np.diff(q[keep]) > 0):
            raise ValueError("shell ordering failed")
        self.relative_momentum = PchipInterpolator(q[keep], momentum[keep], extrapolate=False)

    def speed(self, radius, mass_1e12, h0=70.):
        scale = (G * 1e12 * mass_1e12 / h0**2)**(1/3)
        momentum = self.relative_momentum(radius/scale)
        if not np.isfinite(momentum).all():
            raise ValueError("catalog geometry outside resolved shell branch")
        return h0*(radius + scale*momentum)


@lru_cache(maxsize=None)
def grid(delta, power=1, initial=.1, growing=False):
    return ShellGrid(delta, power, initial, growing)
