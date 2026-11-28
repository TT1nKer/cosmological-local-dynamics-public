"""Reconstruct the source of the matched expansion pulses in a flat, dust cosmology."""
from functools import cached_property
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

OUT = Path(__file__).resolve().parents[1] / "results/physical_history_audit"
A1, A2 = .3, .9
DUST = .30


class Background:
    """A is the reference scale at equal proper time; a is the actual scale."""
    def __init__(self, omega=DUST, rolling=0.):
        self.omega = omega
        self.rolling = rolling
        self.asymptote = 1 - omega - rolling / 1.125
        if rolling:
            # u=A^(3/2) gives a nonsingular time integral at the Big Bang.
            self.clock_solution = solve_ivp(
                lambda u, s: [2 / (3*np.sqrt(omega + u*u*(self.asymptote + rolling/(u*u+.125))))],
                (0, 1), [0.], dense_output=True, method="DOP853", rtol=2e-13, atol=2e-15).sol
        self.start, self.end = self.clock(A1), self.clock(A2)
        self.frequency = np.pi / (self.end-self.start)

    def clock(self, A):
        if self.rolling:
            u = np.asarray(A)**1.5
            return self.clock_solution(u.ravel())[0].reshape(u.shape)
        return 2*np.arcsinh(np.sqrt((1-self.omega)/self.omega)*np.asarray(A)**1.5)/(3*np.sqrt(1-self.omega))

    def reference(self, A):
        u = np.asarray(A)**3
        x = self.asymptote + self.rolling/(u+.125)
        y = self.rolling*u/(u+.125)**2
        return np.sqrt(self.omega/u+x), -1.5*(self.omega/u+y), x, y

    def shape(self, A):
        t = self.clock(np.clip(A, A1, A2))
        phi = self.frequency*(t-self.start)
        sn = np.where((np.asarray(A)>A1) & (np.asarray(A)<A2), np.sin(phi), 0.)
        cs = np.cos(phi)
        return sn**4, 4*self.frequency*sn**3*cs, 4*self.frequency**2*sn**2*(3*cs**2-sn**2)

    def quantities(self, A, delta):
        h0, hd0, x0, y0 = self.reference(A)
        f, fd, fdd = self.shape(A)
        a = A*np.exp(delta*f)
        h = h0+delta*fd
        hd = hd0+delta*fdd
        # Difference form preserves precision at the joins.
        dust_change = -self.omega/np.asarray(A)**3*np.expm1(-3*delta*f)
        x = x0 + delta*fd*(2*h0+delta*fd)+dust_change
        y = y0 - 2*delta*fdd/3+dust_change
        return a, h, hd, x, y

    @cached_property
    def sample(self):
        return np.linspace(A1, A2, 641)


def extremum(func, grid, maximum=False):
    sign = -1 if maximum else 1
    vals = sign*func(grid)
    turns = np.flatnonzero((vals[1:-1]<vals[:-2]) & (vals[1:-1]<=vals[2:]))+1
    candidates = [(vals[i],grid[i]) for i in (0,-1)]
    for i in turns:
        res = minimize_scalar(lambda a: sign*func(a), bounds=(grid[i-1],grid[i+1]),
                              method="bounded", options={"xatol":1e-13})
        candidates.append((res.fun,res.x))
    value, A = min(candidates)
    return dict(value=float(sign*value), reference_scale=float(A))


def summarize(bg, delta):
    def functions(A):
        a,h,hd,x,y = bg.quantities(A,delta)
        return dict(X=x, Y=y, w=y/x-1, total_enthalpy=-2*hd/3,
                    dust_ceiling_enthalpy=-2*a**3*hd/3, dust_ceiling_density=a**3*h*h)
    out = {}
    for name in functions(bg.sample):
        fun = lambda A: functions(A)[name]
        out[name] = dict(min=extremum(fun,bg.sample), max=extremum(fun,bg.sample,True))
    # Outside the pulse the unmodified background bounds apply. Both reference
    # families are matter dominated at early times.
    out['dust_ceiling_all_times'] = min(bg.omega,out['dust_ceiling_enthalpy']['min']['value'],
                                         out['dust_ceiling_density']['min']['value'])
    f = lambda A: bg.quantities(A,delta)[-1]
    grid = bg.sample
    values = f(grid)
    crossings = [brentq(f,l,r) for l,r,vl,vr in zip(grid[:-1],grid[1:],values[:-1],values[1:],strict=True)
                 if vl*vr<0]
    out['negative_Y_reference_intervals'] = [[l,r] for l,r in zip([A1]+crossings,crossings+[A2],strict=True)
                                              if f((l+r)/2)<0]
    def y_per_reference_scale(A):
        _,h,_,_,y = bg.quantities(A,delta)
        return y*h/(A*bg.reference(A)[0])
    out['integral_Y_dln_actual_a'] = quad(y_per_reference_scale,A1,A2,epsabs=5e-14)[0]
    return out


def choose_control(bg):
    def least_margin(delta):
        return min(extremum(lambda A: bg.quantities(A,sgn*delta)[i],bg.sample)['value']
                   for sgn in (-1,1) for i in (3,4))
    limit = brentq(least_margin,0.,.003,xtol=2e-15)
    return limit, min(.003,.8*limit)


def main():
    base, rolling = Background(), Background(rolling=.02)
    limit, control = choose_control(rolling)
    result = dict(dust_fraction=DUST, archived={str(d):summarize(base,d) for d in (-.003,.003)},
                  rolling_reference_coefficient=.02, symmetric_amplitude_ceiling=limit, control_amplitude=control,
                  control={str(s):summarize(rolling,s*control) for s in (-1,1)})
    (OUT/'background.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for name, arms in [('archived',result['archived']), ('control',result['control'])]:
        for key,v in arms.items():
            print(name,key,{k:v[k]['min']['value'] for k in ('X','Y','w','total_enthalpy')},v['dust_ceiling_all_times'])
    print('control amplitude',control)


if __name__ == '__main__':
    main()
