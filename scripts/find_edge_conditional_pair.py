"""Post-selection search for two certified fates inside one dwarf's measurement errors."""
import json

import numpy as np
from scipy.interpolate import CubicSpline

from screen_escape_edge import DEST, Future, K, Posterior, inputs, read

LOW, HIGH = "-0.003", "0.003"
HORIZON = 25.  # H0 * time; certificate may occur sooner.
FATES = {-1:"retained", 0:"undecided", 1:"escaped"}


def check_object(name, row, pm, field, model, update):
    new_distance = update["distances"][0]
    row = dict(row, distance_mpc=new_distance["distance_mpc"],
               distance_error_mpc=new_distance["distance_error_mpc"],
               vhel_kms=update["vhel_kms"], vhel_error_kms=update["vhel_error_kms"])
    center = np.array(model["barycenter_mpc"])
    observer = np.array(model["observer_velocity_kms"])
    distance = row["distance_mpc"]
    # A single Legendre node samples the exact nominal distance in a symmetric interval.
    # Interpolate the original archive onto this tiny interval, preserving its cubic
    # interpolant at the central node. Distance weights play no role in this search.
    nodes = distance+np.array([-.002,-.001,0.,.001,.002])
    parent_nodes = np.array(field["distance_mpc"])
    if min(nodes)<min(parent_nodes) or max(nodes)>max(parent_nodes):
        raise ValueError("Distance outside original fitted range")
    local = dict(distance_mpc=nodes, velocity_kms={k:CubicSpline(parent_nodes,v,axis=0)(nodes)
                for k,v in field["velocity_kms"].items()})
    posterior = Posterior(row,local,pm,observer,model["scatter_kms"],order=1)
    np.testing.assert_allclose(posterior.d,[distance],atol=1e-14,rtol=0)
    basis = posterior.basis
    x = distance*basis[0]-center
    future = Future(center)
    sd = posterior.sd[0]
    minus, plus = (posterior.means[k][0] for k in (LOW,HIGH))
    mid = .5*(minus+plus)
    displacement = (plus-minus)/sd
    g = float(np.linalg.norm(displacement))
    direction = displacement/g

    def speed(z, mean=mid):
        return (mean+sd*z) @ basis

    def trace(velocities,step):
        vs = np.asarray(velocities).reshape(-1,3)
        return future.classify(np.broadcast_to(x,vs.shape),vs,step=step,duration=HORIZON)

    def errors(vel):
        relative = vel-observer
        los_resid = float((relative @ basis[0]-row["vhel_kms"])/row["vhel_error_kms"])
        if pm is None:
            return dict(los_sigmas=los_resid,proper_motion_mahalanobis=None)
        from read_escape_edge_astrometry import equatorial_basis_galactic
        sky = equatorial_basis_galactic(pm["ra_deg"],pm["dec_deg"])[1:]
        # Re-project catalog residuals on the tangent basis used by the fit, which
        # accounts for the small rounding offset between catalog pointings.
        east = sky[0]-(sky[0]@basis[0])*basis[0]
        east /= np.linalg.norm(east)
        tangent = np.array([east,np.cross(basis[0],east)])
        observed = np.array([pm["pmra_masyr"],pm["pmdec_masyr"]])
        model_pm = tangent @ relative /(K*distance)
        diff = model_pm-observed
        cov = np.asarray(pm["cov_masyr2"])
        return dict(los_sigmas=los_resid,proper_motion_mahalanobis=float(np.sqrt(diff@np.linalg.solve(cov,diff))),
                    modeled_pm_masyr=model_pm.tolist(), pm_residuals_masyr=diff.tolist())

    # On these lines the pair evaluated at the same z is separated by exactly g
    # along the line (in conditional standard deviations). Search first near z=0.
    rng = np.random.default_rng(91274)
    offsets = np.vstack([np.zeros(3), rng.normal(size=(96,3))])
    offsets -= np.outer(offsets@direction,direction)
    offsets = sorted(offsets, key=np.linalg.norm)
    tested = 0
    for origin in offsets:
        if np.linalg.norm(origin)>=2.5:
            continue
        extent = np.sqrt(2.5**2-origin@origin)
        t = np.linspace(-extent,extent,33)
        labels,_ = trace(speed(origin+t[:,None]*direction),.006)
        resolved = np.flatnonzero(labels)
        changes = [(i,j) for i,j in zip(resolved,resolved[1:]) if labels[i]*labels[j]==-1]
        for i,j in changes:
            a,b,la = t[i],t[j],labels[i]
            # Find the transition along the midpoint velocity line. A bracket with
            # undecided center is carried into the fine scan without assigning it a fate.
            for _ in range(15):
                if b-a<=4*g:
                    break
                q = np.linspace(a,b,5)
                l,_ = trace(speed(origin+q[:,None]*direction),.002)
                known = np.flatnonzero(l)
                brackets = [(u,v) for u,v in zip(known,known[1:]) if l[u]*l[v]==-1]
                if not brackets:
                    break
                u,v = brackets[0]
                a,b,la = q[u],q[v],l[u]
            # Resolve both sides at successively smaller steps; never equate a
            # finite-radius exit or an undecided run with a mathematical fate.
            tt = np.linspace(a-g,b+g, max(45, min(500, int(16*(b-a)/g))))
            zz = origin+tt[:,None]*direction
            side = [trace(speed(zz,base),.002)[0] for base in (minus,plus)]
            tested += 1
            ok = np.flatnonzero((side[0]*side[1]==-1) & (np.linalg.norm(zz,axis=1)<=2.5))
            if not len(ok):
                continue
            idx = ok[len(ok)//2]
            z = zz[idx]
            v = [speed(z,m) for m in (minus,plus)]
            residuals = [errors(a) for a in v]
            if any(abs(e["los_sigmas"])>2 or (e["proper_motion_mahalanobis"] or 0)>2 for e in residuals):
                continue
            validations = []
            for step in (.002,.001,.0005):
                label,when = trace(v,step)
                validations.append(dict(step_H0_time=step, outcomes=[FATES[s] for s in label],
                                        witness_H0_time=when.tolist()))
            if any(c["outcomes"] != validations[0]["outcomes"] for c in validations) or len(set(validations[0]["outcomes"]))!=2:
                continue
            # At the two z offsets displaced by one complete paired increment, check
            # that a common tiny change already removes the opposite-fate outcome.
            controls = []
            shift_xyz = v[1]-v[0]
            for factor in (-1., 1.):
                lab,_ = trace(v+factor*shift_xyz,.001)
                controls.append(dict(common_velocity_offset_kms=(factor*shift_xyz).tolist(),outcomes=[FATES[s] for s in lab]))
            environments = []
            for mass,neighbor_scale in ((1.8,1.), (2.2,1.), (2.,.5), (2.,2.)):
                changed = Future(center, mass=mass, neighbors=neighbor_scale)
                lab,_ = changed.classify(np.broadcast_to(x,(2,3)),np.array(v),step=.001,duration=HORIZON)
                environments.append(dict(mass_1e12=mass,neighbor_scale=neighbor_scale,
                                         outcomes=[FATES[c] for c in lab]))
            brackets = []
            for step in (.001,.0005):
                # A resolved pair of opposite fates encloses at least one boundary.
                # This does not assume monotonic fate beyond the sampled segment.
                low,high=0.,1.
                for _ in range(6):
                    sample=np.linspace(low,high,7)
                    labs,_=trace(v[0]+sample[:,None]*shift_xyz,step)
                    known=np.flatnonzero(labs)
                    opposite=[(a,b) for a,b in zip(known,known[1:]) if labs[a]*labs[b]==-1]
                    if not opposite:
                        break
                    a,b=opposite[0]
                    low,high=sample[a],sample[b]
                gap=np.linalg.norm(shift_xyz)
                brackets.append(dict(step=step,distance_from_negative_state_kms=[low*gap,high*gap],
                                     distance_from_positive_state_kms=[(1-high)*gap,(1-low)*gap],
                                     bracket_width_kms=(high-low)*gap))
            return dict(name=name,found=True,measured_proper_motion=pm is not None,
                        distance_mpc=distance,distance_source=new_distance["source"],distance_error_mpc=row["distance_error_mpc"],
                        position_mpc=x.tolist(),mean_cartesian_kms=[(m @ basis).tolist() for m in (minus,plus)],
                        z_basis="LOS plus two eigenvectors of the measured PM covariance (or Galactic transverse axes if PM missing)",
                        shared_z=z.tolist(),norm_z=np.linalg.norm(z),
                        history_delta=[-.003,.003], velocities_galactic_kms=np.array(v).tolist(), difference_kms=shift_xyz.tolist(),
                        velocity_separation_kms=np.linalg.norm(shift_xyz),los_difference_kms=float(shift_xyz@basis[0]),
                        tangential_separation_kms=float(np.linalg.norm(basis[1:]@shift_xyz)),
                        separation_in_conditional_sigma=g, conditional_sd_kms=sd.tolist(),
                        angular_pm_error_kms=(np.sqrt(np.diag(pm["cov_masyr2"]))*distance*K).tolist() if pm else None,
                        observation_residuals=residuals, checks=validations, offset_controls=controls, boundary_brackets=brackets, potential_controls_same_states=environments,
                        along_line_search_spacing_kms=float((tt[1]-tt[0])*np.linalg.norm(sd*direction)),resolved_brackets_tried=tested)
    return dict(name=name,found=False,resolved_brackets_tried=tested)


def main():
    model,rows,fields,pms=inputs()
    updates=read("edge_updates.json")["targets"]
    targets=["Aquarius (DDO 210)", "Andromeda XVIII"]
    out=[]
    for name in targets:
        row=next(r for r in rows if r["name"]==name)
        result=check_object(name,row,pms.get(name),fields[name],model,updates[name])
        out.append(result)
        print(name,result["found"],result.get("velocity_separation_kms"),flush=True)
        if result["found"]:
            break
    (DEST/"conditional_pair.json").write_text(json.dumps(dict(
        method="Exploratory fixed-distance selection after the catalog screen. Condition both Gaussian velocity priors on the same measured LOS and available PM. Couple by the same standardized velocity residual. Search along the signed history shift for a pair with opposite certified fates. This is a tuned posterior coupling. The two inferred present velocities and past initial states may differ. The shared future cannot give distinct fates for the same full present state.",
        model="Primary common future with 2e12 solar masses, three receding neighbors, softened halos, classified with sufficient inequalities. Fixed distance chosen at short-distance study's measured mean; horizon 25/H0. Two histories have identical futures. No population rate is estimated.", candidates=out
    ),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
