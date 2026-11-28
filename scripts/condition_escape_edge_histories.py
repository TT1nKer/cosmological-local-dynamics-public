"""Shoot past orbits at measured distances, and compare full current-state posteriors."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import ndtr, logsumexp

from check_group_flow_3d import H0, G, sources, time_grid, integrate
from fit_observed_group_flow import observations, sky_unit

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "results/escape_edge"
DELTAS = (0., -.003, .003)
SCATTER = 32.4125
WIDTHS = (15., SCATTER, 60.)
APEX = 100*np.array(json.loads((ROOT/"results/group_flow/fits.json").read_text())
                    ["experiments"]["primary"]["fits"]["0.0"]["params"][1:4])


def shoot(targets, guess, src, clock):
    """Newton shooting with variational Jacobian; recompute only unconverged endpoints."""
    qinit = guess.copy()
    shape = targets.shape
    momentum = np.empty(shape)
    closest = np.empty((len(targets), len(src[0])))
    err = np.full(len(targets), np.inf)
    determinant = np.zeros(len(targets))
    for _ in range(55):
        ids = np.flatnonzero(err > 1e-9)
        if not len(ids):
            break
        q, p, jac, close = integrate(qinit[ids], src, clock)
        diff = targets[ids] - q
        previous = err[ids].copy()
        err[ids] = np.linalg.norm(diff, axis=1)
        determinant[ids] = np.linalg.det(jac)
        momentum[ids], closest[ids] = p, close
        unfinished = err[ids] > 1e-9
        if np.any(unfinished):
            step = np.linalg.solve(jac[unfinished], diff[unfinished, :, None])[:, :, 0]
            factor = np.minimum(1., .35 / np.maximum(1e-12, np.linalg.norm(step, axis=1)))
            factor[err[ids][unfinished] > previous[unfinished]] *= .25
            qinit[ids[unfinished]] += factor[:, None]*step
    if err.max() >= 1e-9 or np.min(determinant) <= 0 or closest.min() < .12:
        raise RuntimeError(f"Unresolved cold branch: {err.max()=}, {determinant.min()=}, {closest.min()=}")
    return qinit, momentum, dict(max_endpoint_error_mpc=err.max(), min_jac_determinant=determinant.min(),
                                 min_comoving_source_distance_mpc=closest.min())


def distance_axis(distance, error, span=5.):
    # Preserve the nominal distance node even when the left tail is truncated.
    low = max(.05, distance-span*error)
    return np.r_[np.linspace(low,distance,11)[:-1], np.linspace(distance,distance+span*error,11)]


def field(mass=2e12, neighbor_scale=1.):
    catalog, m31 = observations()
    center = .5*m31["distance_mpc"]*sky_unit(m31["l_deg"], m31["b_deg"])
    n = sky_unit([r["l_deg"] for r in catalog],[r["b_deg"] for r in catalog])
    # A very discordant LOS measurement can make an initially tiny distance tail
    # relevant to a rigorous worst-case normalized posterior bound at 15 km/s.
    # For the three outlying likelihoods in the first truncation audit, enlarge
    # the domain before computing all widths and before reporting the bounds.
    wider = {"DDO 125", "DDO 99", "DDO 190"}
    if neighbor_scale > 1.:
        wider.update(("UGC 9128 (DDO 187)", "KKH 86"))
    measured_pm = {r["name"] for r in json.loads((DEST/"astrometry.json").read_text())["rows"]}
    # Strong tangential-velocity evidence may also shift a distance posterior
    # far into its nominal measurement tail. Widen coverage before applying PMs.
    spans = {r["name"]:8. if r["name"] in measured_pm else 5. for r in catalog}
    spans.update({name:10. for name in wider})
    spans["Tucana"] = 12.
    d = np.stack([distance_axis(r["distance_mpc"],r["distance_error_mpc"],spans[r["name"]])
                  for r in catalog])
    target = (d[:,:,None]*n[:,None,:] - center).reshape(-1,3)
    radius = np.linalg.norm(target,axis=1)
    scale = (G*mass/H0**2)**(1/3)
    baseline_clock = time_grid(0.,50)
    # On the central first-infall branch radius increases monotonically with
    # launch radius. Invert that forward map to seed the Newton iteration,
    # avoiding trajectories that have already passed through the center.
    radial_launch = np.zeros((900,3))
    radial_launch[:,0] = np.linspace(.25*scale, radius.max()+3*scale,len(radial_launch))
    radial_end, _, _, approach = integrate(radial_launch,sources(center,mass,0.),baseline_clock)
    ordered = (radial_end[:,0] > .10) & (approach[:,0] > .10)
    # Excursions inside the point-source numerical cutoff at smaller launch
    # radii can exit on another branch between steps. Keep only the contiguous
    # first-infall branch connected to the outermost launch.
    ordered = np.logical_and.accumulate(ordered[::-1])[::-1]
    mapping = radial_end[ordered,0]
    if np.any(np.diff(mapping)<=0) or mapping.min()>radius.min() or mapping.max()<radius.max():
        raise RuntimeError("Insufficient central noncolliding shooting bracket")
    guess = (np.interp(radius,mapping,radial_launch[ordered,0])/radius)[:,None]*target
    print("central and external continuation",flush=True)
    for beta in (0., .25, .5, .75, 1.):
        guess, _, _ = shoot(target, guess, sources(center,mass,neighbor_scale*beta), baseline_clock)
    env = sources(center,mass,neighbor_scale)
    results, checks = {}, {}
    qbase = guess
    for delta in DELTAS:
        print("fine orbits",delta,flush=True)
        qini, p, audit = shoot(target, qbase, env, time_grid(delta,126))
        if delta == 0:
            qbase = qini
        results[str(delta)] = (H0*(target+p)).reshape(len(d),d.shape[1],3)
        checks[str(delta)] = audit
    # Independently double time resolution at every measured distance.
    mid = d.shape[1]//2
    idx = np.arange(len(d))*d.shape[1]+mid
    fine = {}
    for delta in DELTAS:
        _, momentum, _ = shoot(target[idx],qbase[idx],env,time_grid(delta,252))
        fine[delta] = H0*(target[idx]+momentum)
    checks["refinement_at_nominal_distance"] = {
        str(h): np.max(np.linalg.norm((fine[h]-fine[0.]) -
              (results[str(h)][:,mid]-results["0.0"][:,mid]),axis=1)) for h in DELTAS}
    rows = []
    for i,r in enumerate(catalog):
        rows.append(dict(name=r["name"], distance_mpc=d[i].tolist(),
                         velocity_kms={k:v[i].tolist() for k,v in results.items()}))
    return dict(frame="Group barycenter-relative physical velocities, Galactic Cartesian (l=0,l=90,north).",
                sources="Same 3D orbit model and three individual suite masses as results/group_flow/environment_3d.json. All halos grow as the same a_ref(t). The sensitivities multiply the three external masses by a common factor and hold their catalog positions fixed.",
                priors="Cold Hubble-flow solution defines the mean of an isotropic velocity prior. Its width represents unmodelled velocity dispersion; transverse components are assumed to have the same width as the observed LOS baseline residual.",
                observer_velocity_kms=APEX.tolist(), barycenter_mpc=center.tolist(), scatter_kms=SCATTER,
                assumed_mass_msun=mass, neighbor_mass_multiplier=neighbor_scale, numerical_checks=checks, rows=rows)


def posterior(row, model, sigma, order=144, stride=1):
    """Normalized joint posterior on D,v. Integrate the distance likelihood at Gauss nodes."""
    direction = sky_unit(row["l_deg"],row["b_deg"])
    d = np.array(model["distance_mpc"])
    nodes, weights = np.polynomial.legendre.leggauss(order)
    distance = (d[-1]+d[0])/2 + (d[-1]-d[0])*nodes/2
    weights *= (d[-1]-d[0])/2
    sd = row["distance_error_mpc"]
    z = (distance-row["distance_mpc"])/sd
    logdist = -.5*z*z + np.log(weights/(sd*np.sqrt(2*np.pi)))
    # Peculiar LOS data with solar reflex removed. Error and intrinsic width are independent.
    vobs = row["vhel_kms"] + direction @ APEX
    error = row["vhel_error_kms"]
    var = sigma**2 + error**2
    factor = sigma**2 / var
    vel, probabilities, tail = {}, {}, {}
    for key, basis in model["velocity_kms"].items():
        mu = CubicSpline(d[::stride],np.array(basis)[::stride],axis=0)(distance)
        dif = vobs-mu@direction
        logev = logdist - .5*dif**2/var
        integral = logsumexp(logev)
        probabilities[key] = np.exp(logev-integral)
        tailmass = ndtr((d[0]-row["distance_mpc"])/sd) - ndtr(-row["distance_mpc"]/sd)
        tailmass += ndtr(-(d[-1]-row["distance_mpc"])/sd)
        # Likelihood divided by its maximum never exceeds one. Tail/evidence bound
        # needs only the measured distance distribution outside the modeled window.
        ratio = tailmass/np.exp(integral)
        tail[key] = ratio/(1+ratio)
        vel[key] = mu + factor*dif[:,None]*direction
    contrasts = {}
    for a,b in ((0.,.003),(0.,-.003),(-.003,.003)):
        i,j = str(a),str(b)
        diff = vel[i]-vel[j]
        parallel = diff@direction
        perp = diff-parallel[:,None]*direction
        gap = np.sqrt(parallel**2/(sigma**2*error**2/var)+np.sum(perp*perp,axis=1)/sigma**2)
        wi,wj = probabilities[i], probabilities[j]
        k = np.log(wi)-np.log(wj)
        # For each D, the optimal likelihood-ratio half-space has these Gaussian
        # masses. Adding over D yields TV of the two joint posteriors inside the window.
        cutoff = np.divide(k,gap,out=np.zeros_like(k),where=gap>0)
        terms = np.where(gap>0, wi*ndtr(cutoff+gap/2)-wj*ndtr(cutoff-gap/2),np.maximum(wi-wj,0))
        exact = terms.sum()
        local_tv = 2*ndtr(gap/2)-1
        bound = .5*np.abs(wi-wj).sum() + np.sum(np.minimum(wi,wj)*local_tv)
        if exact < -1e-12 or exact > bound+1e-11:
            raise ArithmeticError(f"Inconsistent TV bounds {exact}, {bound}")
        contrasts[f"{i}_vs_{j}"] = dict(joint_tv_in_window=exact, analytic_mixture_upper_in_window=bound,
            distance_weight_tv=.5*np.abs(wi-wj).sum(), tail_probability_bounds=[tail[i],tail[j]],
            full_support_tv_upper=min(1.,exact+tail[i]+tail[j]))
    return contrasts


def condition(models):
    catalog,_ = observations()
    results = []
    for model,row in zip(models["rows"],catalog,strict=True):
        assert model["name"] == row["name"]
        checks = {}
        for sigma in WIDTHS:
            full = posterior(row,model,sigma)
            quad = posterior(row,model,sigma,order=96)
            coarse = posterior(row,model,sigma,stride=2)
            for k, detail in full.items():
                detail["distance_quadrature_change"] = abs(quad[k]["joint_tv_in_window"] - detail["joint_tv_in_window"])
                detail["distance_orbit_mesh_change"] = abs(coarse[k]["full_support_tv_upper"]-detail["full_support_tv_upper"])
            checks[str(sigma)] = full
        results.append(dict(name=row["name"],by_scatter_kms=checks))
    summary = {}
    for width in WIDTHS:
        xs = [r["by_scatter_kms"][str(width)]["-0.003_vs_0.003"] for r in results]
        k = int(np.argmax([r["full_support_tv_upper"] for r in xs]))
        summary[str(width)] = dict(largest_bound=xs[k]["full_support_tv_upper"], name=results[k]["name"],
                      largest_quadrature_change=max(r["distance_quadrature_change"] for r in xs),
                      largest_orbit_mesh_change=max(r["distance_orbit_mesh_change"] for r in xs))
    return dict(method="At each true D, condition a common isotropic Gaussian velocity prior around the 3D cold-orbit mean on the measured LOS velocity and its Gaussian error. Distance likelihood is locally flat-prior, positive truncated Gaussian. Integrate the exact absolute difference of two equally covariant Gaussian densities with different D posterior weights. Add both posterior tail bounds for the distance domain outside the solved mesh. Maximum fate probability difference cannot exceed joint (D,v) TV for any common subsequent dynamics. Extra uncertainty in common future parameters independent of the history at fixed state does not invalidate this inequality. Different past prior or history-dependent hidden source states require re-evaluation.",
                numerical_scope="The TV integral is evaluated numerically; reported refinement differences do not constitute interval certificates. Spectroscopic conditioning alone. Conditioning further on other measured data requires recomputing the posterior, particularly the distance weights. The isotropic 15/32.4125/60 km/s scales are hypothetical dynamics priors; only the nominal LOS spread was inferred from the catalog.",
                field="results/escape_edge/history_field.json", summary=summary, rows=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--use-saved-field", action="store_true")
    parser.add_argument("--potential-sensitivity", action="store_true",
                        help="Rebuild four alternative past gravitational potentials and save LOS probability bounds")
    args = parser.parse_args()
    if args.potential_sensitivity:
        variants = {}
        for mass, scale in ((1e12,1.),(4e12,1.),(2e12,.5),(2e12,1.5)):
            models = field(mass,scale)
            output = condition(models)
            tag = f"M{mass/1e12:g}_external{scale:g}"
            variants[tag] = dict(central_mass_msun=mass, neighbor_mass_multiplier=scale,
                                 numerical_checks=models["numerical_checks"], summary=output["summary"],
                                 objects={r["name"]: {w:v["-0.003_vs_0.003"]
                                          for w,v in r["by_scatter_kms"].items()} for r in output["rows"]})
            print(tag,output["summary"],flush=True)
        (DEST/"history_potential_sensitivity.json").write_text(json.dumps(
            dict(method="Re-solve the entire past 3D flow for each common mass scenario. Each positive-versus-negative history comparison uses the same source masses and conditions on distances and LOS velocities only. Common future gravity may be any model. These are sensitivity scenarios, not a prior on history-dependent masses.",variants=variants),
            indent=2,allow_nan=False)+"\n")
        return
    path = DEST/"history_field.json"
    if args.use_saved_field:
        models = json.loads(path.read_text())
    else:
        models = field()
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(json.dumps(models,indent=2,allow_nan=False)+"\n")
    output = condition(models)
    (DEST/"history.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    print(output["summary"],flush=True)


if __name__ == "__main__":
    main()
