"""Three-dimensional shooting sensitivity for Local Group field-galaxy positions."""
import json
from math import erf, sqrt

import numpy as np

from verify_group_orbit_response import (OUT as RADIAL_AUDIT, G, H0, TIMES,
                                         direct_orbit, linear_kernel, log_offset, reference_scale)

OUT = RADIAL_AUDIT.with_name("environment_3d.json")
CATALOG = OUT.with_name("galaxies.json")
# (l,b,D) from Penarrubia et al. (2014), Table 2 caption. Orbital masses
# from Karachentsev & Kudrya (2014), Table 1, col. 6. Cen A is NGC 5128.
NEIGHBORS = {"IC 342": (138.17, 10.58, 3.3, 1.81e12),
             "M81": (142.09, 40.90, 3.6, 4.89e12),
             "Cen A": (309.52, 19.42, 3.8, 6.71e12)}
MASS_GRID = (1e12, 4e12)
DELTAS = (0., -.003, .003)
IDENTITY = np.eye(3)
# Baseline intrinsic LOS scatter from fits.json -> experiments -> primary ->
# fits -> 0.0. Store the rounded calibration here to keep the orbit audit
# reproducible without running the observational likelihood a second time.
CALIBRATED_SCATTER = 32.4125


def los(l, b):
    l, b = np.radians([l,b])
    return np.array([np.cos(l)*np.cos(b), np.sin(l)*np.cos(b), np.sin(b)])


def positions(rows):
    dests, directions, names = [], [], []
    for row in rows:
        name = row["name"]
        n = los(float(row["l_deg"]), float(row["b_deg"]))
        location = float(row["distance_mpc"])*n
        if name == "Andromeda (M31)":
            barycenter = location/2
            continue
        if name == "HIZSS 3[B]":
            continue
        names.append("HIZSS 3 A/B" if name == "HIZSS 3[A]" else name)
        directions.append(n)
        dests.append(location)
    return names, np.array(directions), np.array(dests)-barycenter, barycenter


def sources(barycenter, mass, environment):
    xyz = np.array([d*los(l,b)-barycenter for l,b,d,_ in NEIGHBORS.values()])
    neighbors = np.array([values[-1] for values in NEIGHBORS.values()])*environment
    mu = G / H0**2
    # The acceleration of a galaxy relative to the group excludes the common
    # acceleration of the origin due to these same neighbors.
    center_term = (neighbors[:,None]*xyz/np.linalg.norm(xyz,axis=1)[:,None]**3).sum(axis=0)
    return np.vstack([np.zeros(3),xyz]), mu*np.r_[mass,neighbors], mu*center_term


def force_and_gradient(q, source_xyz, source_mu, common):
    diff = source_xyz[None,:,:]-q[:,None,:]
    norm2 = np.einsum('nsi,nsi->ns', diff,diff)
    # A trajectory grazed during trial shooting is rejected if used as a
    # solution below. The floor only keeps exploratory Newton steps finite.
    inv2 = 1/np.maximum(norm2, .04**2)
    weight = source_mu[None,:]*inv2**1.5
    accel = (weight[:,:,None]*diff).sum(axis=1)-common
    grad = (3*np.einsum('ns,nsi,nsj->nij', weight*inv2,diff,diff)
            - weight.sum(axis=1)[:,None,None]*IDENTITY)
    return accel, grad


def time_grid(delta, nsteps):
    # Align integration step boundaries with both joins.
    nodes = []
    for ta,tb in zip(TIMES[:-1],TIMES[1:]):
        N = max(2, int(np.ceil(nsteps*(tb-ta)/(TIMES[-1]-TIMES[0]))))
        nodes.extend(np.linspace(ta,tb,N,endpoint=False))
    nodes = np.r_[nodes, TIMES[-1]]
    dt = np.diff(nodes)
    t = np.stack([nodes[:-1],nodes[:-1]+.5*dt,nodes[1:]],axis=1)
    a_ref = np.array([[reference_scale(v) for v in line] for line in t])
    log_shift = np.array([[log_offset(v,delta) for v in line] for line in t])
    return dt,(a_ref*np.exp(log_shift))**-2,np.exp(-log_shift)


def integrate(q_init, source, grid):
    dt, drift, kick = grid
    n = len(q_init)
    # First column is the trajectory; three others propagate the derivative
    # w.r.t. the three initial coordinates for the Newton shooting update.
    q = np.empty((n,3,4))
    q[:,:,0] = q_init
    q[:,:,1:] = IDENTITY
    p = np.zeros_like(q)
    closest = np.linalg.norm(q_init[:,None,:]-source[0][None,:,:],axis=2)

    def pdot(pos, factor):
        accel, grad = force_and_gradient(pos[:,:,0],*source)
        derivative = np.empty_like(pos)
        derivative[:,:,0] = accel
        derivative[:,:,1:] = grad @ pos[:,:,1:]
        return factor * derivative

    for h,D,K in zip(dt,drift,kick):
        kq1,p1 = D[0]*p, pdot(q,K[0])
        kq2,p2 = D[1]*(p+.5*h*p1), pdot(q+.5*h*kq1,K[1])
        kq3,p3 = D[1]*(p+.5*h*p2), pdot(q+.5*h*kq2,K[1])
        kq4,p4 = D[2]*(p+h*p3), pdot(q+h*kq3,K[2])
        q += (h/6)*(kq1+2*kq2+2*kq3+kq4)
        p += (h/6)*(p1+2*p2+2*p3+p4)
        distances = np.linalg.norm(q[:,None,:,0]-source[0][None,:,:],axis=2)
        closest = np.minimum(closest,distances)
    return q[:,:,0],p[:,:,0],q[:,:,1:],closest


def shoot(target, initial, source, grid):
    q_init = initial.copy()
    previous = np.full(len(q_init), np.inf)
    for _ in range(14):
        q,p,jac,closest = integrate(q_init,source,grid)
        residual = target-q
        norm = np.linalg.norm(residual,axis=1)
        if max(norm) < 1e-9:
            return q_init, p, closest, norm, np.linalg.det(jac)
        step = np.linalg.solve(jac,residual[:,:,None])[:,:,0]
        cap = np.minimum(1., .16/np.maximum(np.linalg.norm(step,axis=1), 1e-14))
        cap[norm>previous] *= .4
        q_init += cap[:,None]*step
        previous = norm
    raise ValueError(f"Boundary shooting failed for positions {np.where(norm>=1e-9)[0]} at residual {max(norm)}")


def summary(series):
    return dict(rms_kms=float(np.sqrt(np.mean(series**2))), max_abs_kms=float(max(abs(series))))


def oracle_accuracy(positions, rows, scatter):
    """Expected separability of two simple hypotheses with known covariances."""
    precision = {r["name"]: 1 / r["vhel_error_kms"]**2 for r in rows}
    # Give the ideal observer all the statistical precision of two independent
    # component measurements with an exactly known common systemic velocity.
    precision["HIZSS 3 A/B"] = precision["HIZSS 3[A]"] + precision["HIZSS 3[B]"]
    contrasts = []
    for low, high in ((0., .003), (-.003, .003)):
        distance_squared = 0.
        for galaxy in positions:
            velocities = galaxy["runs"]
            difference = velocities[str(high)]["full_v_kms"] - velocities[str(low)]["full_v_kms"]
            variance = 1 / precision[galaxy["name"]] + scatter**2
            distance_squared += difference**2 / variance
        distance = sqrt(distance_squared)
        contrasts.append(dict(delta_pair=[low, high], mahalanobis_distance=distance,
                              equal_prior_optimal_accuracy=(1 + erf(distance / sqrt(8))) / 2))
    return contrasts


def measure(mass,bary,targets,names,directions,steps,guesses=None):
    radii = np.linalg.norm(targets,axis=1)
    if guesses is None:
        # Interpolate smooth central shoots as starting guesses only; the
        # subsequent 3D solver imposes the exact full Cartesian endpoints.
        rtab = np.linspace(radii.min(), radii.max(), 14)
        ini = [direct_orbit(r,mass,0.)["q_initial_Mpc"] for r in rtab]
        start = np.interp(radii,rtab,ini)[:,None]*targets/radii[:,None]
    else:
        start = guesses["center"]
    ref_grid = time_grid(0.,steps)
    center_source = sources(bary,mass,0.)
    full_source = sources(bary,mass,1.)
    center = shoot(targets,start,center_source,ref_grid)
    if guesses is None:
        full = center
        for fraction in (.25,.5,.75,1.):
            full = shoot(targets,full[0],sources(bary,mass,fraction),ref_grid)
    else:
        full = shoot(targets,guesses["full"],full_source,ref_grid)
    impulse_shape = force_and_gradient(targets,*sources(bary,0.,1.))[0]
    models = {}
    store = {}
    for delta in DELTAS:
        if delta == 0:
            c,f = center,full
        else:
            grid = time_grid(delta,steps)
            c = shoot(targets,center[0],center_source,grid)
            f = shoot(targets,full[0],full_source,grid)
        # Observer frame correction is common to all runs and cancels in
        # differences. Project along heliocentric, not group-centric sightlines.
        central_los = H0*np.sum((targets+c[1])*directions,axis=1)
        full_los = H0*np.sum((targets+f[1])*directions,axis=1)
        template = H0*linear_kernel(delta,1.)*np.sum(impulse_shape*directions,axis=1)
        minsep = f[2].min()
        if minsep < .12 or np.min(f[4]) <= 0:
            raise ValueError(f"Unsupported close or folded path on the sampled branch: separation {minsep}")
        models[delta] = (central_los,full_los,central_los+template)
        store[str(delta)] = dict(endpoint_max_mpc=float(max(f[3])),min_determinant=float(min(f[4])),
                                 min_source_separation_mpc=float(minsep),
                                 min_central_mpc=float(min(f[2][:,0])),
                                 min_neighbor_mpc=float(f[2][:,1:].min()))
    details = []
    for i,name in enumerate(names):
        by_delta = {}
        for d,(c,f,w) in models.items():
            by_delta[str(d)] = dict(full_v_kms=float(f[i]), central_v_kms=float(c[i]),
                                    full_dv_kms=float(f[i]-models[0][1][i]),
                                    central_dv_kms=float(c[i]-models[0][0][i]),
                                    central_plus_linear_environment_dv_kms=float(w[i]-models[0][2][i]))
        details.append(dict(name=name,group_r_Mpc=float(radii[i]),runs=by_delta))
    aggregates = {}
    for d,(c,f,w) in models.items():
        aggregates[str(d)] = dict(environment_at_fixed_history=summary(f-c), full_vs_reference=summary(f-models[0][1]),
                                  full_minus_template_at_fixed_history=summary(f-w),
                                  central_vs_reference=summary(c-models[0][0]),
                                  central_plus_template_vs_reference=summary(w-models[0][2]),
                                  full_minus_template_history_response=summary((f-models[0][1])-(w-models[0][2])))
    return dict(mass_Msun=mass, supports=store,summary=aggregates, galaxies=details,
                history_pair_velocity_difference=summary(models[.003][1]-models[-.003][1])), dict(center=center[0],full=full[0])


def main():
    rows = json.loads(CATALOG.read_text())["rows"]
    names,directions,targets,bary = positions(rows)
    results = []
    for m in MASS_GRID:
        rough, guesses = measure(m,bary,targets,names,directions,72)
        fine, _ = measure(m,bary,targets,names,directions,144,guesses)
        err = [abs(a['runs'][str(d)]['full_v_kms']-b['runs'][str(d)]['full_v_kms'])
               for a,b in zip(rough['galaxies'],fine['galaxies']) for d in DELTAS]
        err_dv = [abs(a['runs'][str(d)]['full_dv_kms']-b['runs'][str(d)]['full_dv_kms'])
                  for a,b in zip(rough['galaxies'],fine['galaxies']) for d in DELTAS]
        fine['max_refinement_v_kms'] = max(err)
        fine['max_refinement_dv_kms'] = max(err_dv)
        checks = []
        for i in (0,len(names)//2,len(names)-1):
            radius = np.linalg.norm(targets[i])
            projection = np.dot(targets[i],directions[i])/radius
            independent = direct_orbit(radius,m,0.)['v_kms']*projection
            difference = fine['galaxies'][i]['runs']['0.0']['central_v_kms']-independent
            checks.append(dict(name=names[i],cartesian_minus_radial_kms=float(difference)))
        fine['central_solver_crosschecks'] = checks
        fine['instrument_only_ideal_observer'] = oracle_accuracy(fine['galaxies'],rows,0.)
        fine['empirical_scatter_ideal_observer'] = oracle_accuracy(fine['galaxies'],rows,CALIBRATED_SCATTER)
        if max(err) > .01 or max(err_dv) > .0001 or max(abs(c['cartesian_minus_radial_kms']) for c in checks) > .001:
            raise ValueError("Cartesian orbit integration or independent radial check failed")
        results.append(fine)
        print(m,fine["summary"]["0.003"],'refinement',max(err),max(err_dv),flush=True)
    OUT.write_text(json.dumps(dict(
        sources=dict(coordinates="Penarrubia et al. (2014), A dynamical model of the local cosmic expansion, Table 2 and its caption (IC 342, M81 and Centaurus A). Caption's coordinate subscript reads IC348; table labels and surrounding text identify IC 342.",
                     catalog_url="https://arxiv.org/pdf/1405.0306#page=13",
                     orbital_masses="Karachentsev & Kudrya (2014), Orbital masses of nearby luminous galaxies, Table 1, Basic properties of the nearby galaxy suites, column 6. Individual rows IC342, M81 and N5128, units 10^12 solar masses. Adopt central values with fixed masses for this sensitivity calculation.",
                     mass_url="https://arxiv.org/pdf/1405.7496#page=19"),
        input_catalog="results/group_flow/galaxies.json",
        ideal_observer="The known three-dimensional histories differ only in the pulse. All positions, source masses, frame and orbits are known exactly. The published velocity errors are independent Gaussian dispersions and the intrinsic scatter is zero. The two HIZSS measurements have independent errors and one known common systemic speed. Equal-prior optimal accuracy is Phi(Mahalanobis distance / 2). This quantifies expected classification accuracy under these assumptions and uses no measured velocity values.",
        empirical_scatter_oracle=dict(scatter_kms=CALIBRATED_SCATTER,calibration="Reference history, primary fit in results/group_flow/fits.json; rounded to four decimals. Add independent Gaussian intrinsic variance once per sightline to the instrument-only variance, including the shared HIZSS systemic sightline. All other inputs are known exactly."),
        neighbor_fields=["l_deg","b_deg","heliocentric_D_Mpc","present_mass_Msun"],neighbors=NEIGHBORS,
        method="3D Newton shooting on all independent sky directions using RK4, variational Jacobians, a continuation in neighbor mass from the cold radial branch, and 2x step refinement.",
        assumptions="Cold initial momentum at reference a=.1. All masses grow as a_ref and stay at fixed group-centric comoving coordinates. Differential neighbor gravity subtracts the acceleration of the origin. MW/M31 mass is central, barycenter halfway to M31. HIZSS measured coordinates coincide and are used once. No velocity data used by this sensitivity study. No claim of unique global 3D orbit, resolved group histories, or sensitivity to every possible environment.",
        time_units="H0=70, Omega_m=.3; same matched histories as the independent radial audit. Reported v is group-relative velocity projected on heliocentric sightline, without solar reflex.",
        unsupported=[],runs=results),indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
