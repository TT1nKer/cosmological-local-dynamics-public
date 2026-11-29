"""Angles-only comet fitting at an epoch inside each training arc, in ICRS au / TDB days."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from atlas_l5_orbit import ARCSEC, C, GM

EYE = np.eye(3)
SCALE = np.array([1., 1., 1., 50., 50., 50.])


def equations(t, flat, planets, variational):
    width = 42 if variational else 6
    state = flat.reshape(-1, width)
    x, vel = state[:, :3], state[:, 3:6]
    bodies = planets.spline(t)
    d = bodies[None] - x[:, None]
    d2 = np.einsum("abi,abi->ab", d, d)
    weights = GM / (d2 * np.sqrt(d2))
    acc = np.einsum("ab,abi->ai", weights, d)
    r, v = -d[:, 0], vel - planets.spline(t, 1)[0]
    rr = d2[:, 0]
    a = 4 * GM[0] / np.sqrt(rr) - np.einsum("ai,ai->a", v, v)
    b = np.einsum("ai,ai->a", r, v)
    f = a[:, None] * r + 4 * b[:, None] * v
    g = weights[:, 0] / C**2
    out = np.empty_like(state)
    out[:, :3], out[:, 3:6] = vel, acc + g[:, None] * f
    if variational:
        outer = lambda left, right: left[:, :, None] * right[:, None, :]
        dr = 3 * np.einsum("ab,abi,abj->aij", weights / d2, d, d) - weights.sum(1)[:, None, None] * EYE
        dr += g[:, None, None] * (a[:, None, None] * EYE + 4 * outer(v, v)
                 - (4 * weights[:, 0])[:, None, None] * outer(r, r)
                 - (3 / rr)[:, None, None] * outer(f, r))
        dv = g[:, None, None] * (-2 * outer(r, v) + 4 * outer(v, r) + 4 * b[:, None, None] * EYE)
        phi = state[:, 6:].reshape(-1, 6, 6)
        deriv = out[:, 6:].reshape(-1, 6, 6)
        deriv[:, :3] = phi[:, 3:]
        deriv[:, 3:] = dr @ phi[:, :3] + dv @ phi[:, 3:]
    return out.ravel()


class Trajectories:
    def __init__(self, planets, epoch, initial, times, jac=False, tol=2e-11):
        states = np.atleast_2d(initial)
        self.width = 42 if jac else 6
        self.count, self.epoch = len(states), epoch
        if jac:
            states = np.c_[states, np.tile(np.eye(6).ravel(), (len(states), 1))]
        self.steps = {}
        for before, end in [(True, min(times)-1.), (False, max(times)+0.01)]:
            if (end < epoch) != before or end == epoch:
                continue
            sol = solve_ivp(equations, (epoch, end), states.ravel(), args=(planets, jac),
                            method="DOP853", rtol=tol, atol=tol*0.005, max_step=16., dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            self.steps[before] = sol.sol

    def at(self, t, clone=None):
        size = self.width if clone is not None else self.width*self.count
        result = np.empty((size, len(t)))
        for before in (True, False):
            mask = (t < self.epoch) if before else (t >= self.epoch)
            if mask.any():
                y = self.steps[before](t[mask])
                if clone is not None:
                    y = y[clone*self.width:(clone+1)*self.width]
                result[:, mask] = y
        return result.T if clone is not None else result.reshape(self.count, self.width, -1).transpose(0, 2, 1)


def evaluate(planets, obs, indices, epoch, initial, jac=False, tol=2e-11):
    """Offsets and optional exact variational derivatives of angles with implicit light time."""
    states = np.atleast_2d(initial)
    t = obs.t[indices]
    tr = Trajectories(planets, epoch, states, t, jac, tol)
    offsets = np.empty((len(states), len(t), 2))
    design = np.empty((len(states), len(t), 2, 6)) if jac else None
    # Bound the transient allocation for large surveys with thousands of exposures per object.
    for start in range(0, len(t), 320):
        sl = slice(start, start+320)
        idx, times = indices[sl], t[sl]
        station = obs.observers[idx]
        emit = times.copy()
        for _ in range(4):
            base = tr.at(emit, 0)[:, :3] - station
            emit = times - np.linalg.norm(base, axis=1) / C
        table = tr.at(emit)
        for j, y in enumerate(table):
            relative = y[:, :3] - station
            if j:
                # Different clones generally differ by microseconds in light time. For larger
                # differences evaluate the dense orbit and transition matrix at its own time.
                dt = times - emit - np.linalg.norm(relative, axis=1) / C
                for _ in range(2):
                    dt = times - emit - np.linalg.norm(relative + dt[:, None]*y[:, 3:6], axis=1) / C
                if np.max(np.abs(dt)) > 2e-7:
                    for _ in range(2):
                        y = tr.at(emit+dt, j)
                        relative = y[:, :3] - station
                        dt = times - emit - np.linalg.norm(relative, axis=1)/C
                else:
                    relative = relative + dt[:, None]*y[:, 3:6]
            direction, east, north = obs.observed[idx], obs.east[idx], obs.north[idx]
            proj = lambda u: np.einsum("ij,ij->i", relative, u)
            depth, e, n = proj(direction), proj(east), proj(north)
            offsets[j, sl] = np.arctan2(np.stack([e,n],axis=1), depth[:,None])*ARCSEC
            if jac:
                unit = relative / np.linalg.norm(relative,axis=1)[:,None]
                phi = y[:, 6:].reshape(-1,6,6)
                v = y[:, 3:6]
                lt = np.einsum("ni,nij->nj",unit,phi[:,:3]) / (C+np.einsum("ni,ni->n",unit,v))[:,None]
                posjac = phi[:,:3] - v[:,:,None]*lt[:,None,:]
                for axis, proj_axis, basis in ((0,e,east),(1,n,north)):
                    tangent = (depth[:,None]*basis-proj_axis[:,None]*direction) / (depth**2+proj_axis**2)[:,None]
                    design[j,sl,axis] = ARCSEC*np.einsum("ni,nij->nj",tangent,posjac)
    return offsets, design


class Arc:
    def __init__(self, planets, obs, indices, epoch):
        self.planets, self.obs, self.indices, self.epoch = planets, obs, np.asarray(indices), epoch
        self.labels, self.inv, self.count = np.unique(obs.groups[self.indices], return_inverse=True, return_counts=True)

    def means(self, values):
        shape = values.shape
        flat = values.reshape(len(values),-1)
        return np.stack([np.bincount(self.inv, weights=v)/self.count for v in flat.T], axis=1).reshape((-1,)+shape[1:])

    def ordinary_data(self, state, jac=True):
        r, j = evaluate(self.planets,self.obs,self.indices,self.epoch,state,jac)
        return r[0], j[0] if jac else None

    def fit(self, start, *, group=False, robust=False, weights=None, max_eval=50):
        cached_x, cached = None, None

        def both(x):
            nonlocal cached_x, cached
            if cached_x is None or not np.array_equal(x,cached_x):
                r, j = self.ordinary_data(x/SCALE)
                if group:
                    r, j = self.means(r), self.means(j)
                if weights is not None:
                    r = r * np.sqrt(weights)[:,None]
                    j = j * np.sqrt(weights)[:,None,None]
                cached = r.ravel(), j.reshape(-1,6)/SCALE
                cached_x = x.copy()
            return cached
        result = least_squares(lambda x: both(x)[0].copy(), start*SCALE, jac=lambda x: both(x)[1].copy(),
                    x_scale="jac", loss="soft_l1" if robust else "linear", f_scale=.65,
                    ftol=3e-10, xtol=1e-11, max_nfev=max_eval)
        if not result.success:
            raise RuntimeError(result.message)
        return result.x / SCALE


def seed_options(arc):
    """Gauss angles-only seeds and a range/range-rate grid, from training exposures alone."""
    obs, ix, epoch, planets = arc.obs, arc.indices, arc.epoch, arc.planets
    t = obs.t[ix]
    mid = np.argmin(np.abs(t-epoch))
    if t[mid]!=epoch:
        raise ValueError("Seed epoch must be the time of a middle training observation")
    def at(twant):
        return ix[np.argmin(np.abs(t-twant))]
    center = ix[mid]
    sun = planets.spline(epoch)[0]
    sun_vel = planets.spline(epoch,1)[0]
    choices = []
    for fraction in (.16,.28,.42,.08):
        step = np.ptp(t)*fraction
        pick = [at(epoch-step), center, at(epoch+step)]
        tau1, _, tau3 = obs.t[pick]-epoch
        if min(-tau1,tau3) < 1:
            continue
        tau=tau3-tau1
        l=obs.observed[pick]
        R=obs.observers[pick]-planets.spline(obs.t[pick])[:,0]
        p=np.array([np.cross(l[1],l[2]), np.cross(l[0],l[2]), np.cross(l[0],l[1])])
        d0=l[0]@p[0]
        if abs(d0)<1e-12:
            continue
        d=R@p.T
        a=(-d[0,1]*tau3/tau+d[1,1]+d[2,1]*tau1/tau)/d0
        b=(d[0,1]*(tau3**2-tau**2)*tau3/tau+d[2,1]*(tau**2-tau1**2)*tau1/tau)/(6*d0)
        e=R[1]@l[1]
        coef=[1.,0.,-(a*a+2*a*e+R[1]@R[1]),0.,0.,-2*GM[0]*b*(a+e),0.,0.,-(GM[0]*b)**2]
        for root in np.roots(coef):
            if abs(root.imag)>1e-6 or root.real<0.05:
                continue
            mu=GM[0]/root.real**3
            f1,f3=1-.5*mu*tau1**2,1-.5*mu*tau3**2
            g1,g3=tau1*(1-mu*tau1**2/6),tau3*(1-mu*tau3**2/6)
            den=f1*g3-f3*g1
            c1,c3=g3/den,-g1/den
            mat=np.column_stack([c1*l[0],-l[1],c3*l[2]])
            try:
                rng=np.linalg.solve(mat,R[1]-c1*R[0]-c3*R[2])
            except np.linalg.LinAlgError:
                continue
            if min(rng)<=0 or max(rng)>150:
                continue
            positions=R+rng[:,None]*l
            v=(-f3*positions[0]+f1*positions[2])/den+sun_vel
            choices.append(np.r_[positions[1]+sun+v*rng[1]/C,v])
    near = np.abs(t-epoch)<max(5, np.ptp(t)*.22)
    tt=t[near]-epoch
    if len(np.unique(np.round(tt)))<3:
        tt=t-epoch
        near=np.ones(len(t),bool)
    x=np.stack([tt**k for k in range(min(3,len(np.unique(tt))-1)+1)],axis=1)
    dl=np.linalg.lstsq(x,obs.observed[ix[near]],rcond=None)[0][1]
    earth_v=planets.spline(epoch,1)[3]
    for rng in (.18,.35,.65,1.,1.6,2.5,4.,6.5,10.,16.,26.,42.,70.):
        for vr in (0.,-.018,.018):
            v=earth_v+rng*dl+vr*obs.observed[center]
            choices.append(np.r_[obs.observers[center]+rng*obs.observed[center]+v*rng/C,v])
    return np.array(choices)


def initial_fit(arc):
    options = seed_options(arc)
    obs, ix, epoch = arc.obs, arc.indices, arc.epoch
    # Rank early candidates cheaply by short-arc sky position, then refine distinct
    # initial ranges on an early subsample and refit the winning basin on all rows.
    dates=np.unique(obs.nights[ix])
    sparse = []
    for d in dates[np.unique(np.linspace(0,len(dates)-1,min(22,len(dates))).astype(int))]:
        pick=ix[obs.nights[ix]==d]
        sparse.append(pick[len(pick)//2])
    sub=Arc(arc.planets,obs,np.array(sparse),epoch)
    # Three terms in the Sun-relative Taylor expansion are for ordering seeds only.
    t=(obs.t[sub.indices]-epoch)[None,:,None]
    r=options[:,:3]-arc.planets.spline(epoch)[0]
    v=options[:,3:]-arc.planets.spline(epoch,1)[0]
    rad=np.linalg.norm(r,axis=1)[:,None]
    a=-GM[0]*r/rad**3
    jerk=-GM[0]*(v/rad**3-3*np.sum(r*v,axis=1)[:,None]*r/rad**5)
    geo=(options[:,None,:3]+options[:,None,3:]*t+.5*a[:,None]*t**2+jerk[:,None]*t**3/6-obs.observers[sub.indices])
    approx=geo/np.linalg.norm(geo,axis=2)[:,:,None]
    order=np.argsort(np.mean(np.sum((approx-obs.observed[sub.indices])**2,axis=2),axis=1))
    best, cost, tested = None, np.inf, []
    for i in order:
        rho=np.linalg.norm(options[i,:3]-obs.observers[ix[np.argmin(np.abs(obs.t[ix]-epoch))]])
        if any(abs(np.log(rho/r))<.12 for r in tested):
            continue
        tested.append(rho)
        try:
            state=sub.fit(options[i],max_eval=45)
            diffs,_=sub.ordinary_data(state,False)
            value=np.mean(diffs**2)
        except (RuntimeError,ValueError,FloatingPointError):
            continue
        if value<cost:
            best,cost=state,value
        if (cost<15**2 and len(tested)>=2) or len(tested)>=9:
            break
    if best is None:
        raise RuntimeError("Early directions yielded no converged initial orbit")
    state=arc.fit(best)
    return state, {"initial_ranges_tried_au":np.asarray(tested).tolist(),"sparse_rms_per_axis_arcsec":float(np.sqrt(cost))}
