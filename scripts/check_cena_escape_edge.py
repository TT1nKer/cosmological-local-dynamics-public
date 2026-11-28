"""Posterior escape-edge screen of the 50 unique Cen A/M83 flow tracers."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri, logsumexp
from scipy.stats import qmc

from check_cena_trgb import directions
from group_flow_orbits import G, grid, cosmic_time, OL, OM, B
from local_group_neighbors import EQ_TO_GAL

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "results/group_flow"
OUT = ROOT / "results/escape_edge/cena.json"
H = 70.
EPS = .15  # Mpc, Plummer radii for the two hosts and the external Local Group
T_END = 3.   # time from today, in 1/H0
DELTAS = (-.003, 0., .003)


def norm(x):
    return np.linalg.norm(x, axis=-1)


def cosine_direction(l, b):
    l, b = np.radians([l,b])
    return np.array([np.cos(l)*np.cos(b), np.sin(l)*np.cos(b), np.sin(b)])


def acceleration(q, centers, mu):
    out = np.zeros_like(q)
    for pos, m in zip(centers, mu, strict=True):
        dv = pos-q
        w = (np.sum(dv*dv,axis=-1)+EPS**2)**-1.5
        out += m*w[...,None]*dv
    return out


def potential(q, centers, mu, common):
    phi = q @ common
    for pos,m in zip(centers,mu,strict=True):
        phi -= m/np.sqrt(np.sum((pos-q)**2,axis=-1)+EPS**2)
    return phi


def system(cat, mass, f, local_mass):
    host_pos = directions(cat["centres"]) * np.array([v["distance_mpc"] for v in cat["centres"]])[:,None]
    center = f*host_pos[0]+(1-f)*host_pos[1]
    m31 = next(r for r in json.loads((IN/"galaxies.json").read_text())["rows"] if "M31" in r["name"])
    local = .5*m31["distance_mpc"]*cosine_direction(m31["l_deg"],m31["b_deg"]) @ EQ_TO_GAL
    centers = np.vstack([host_pos, local])-center
    mu = G*1e12/H**2*np.array([f*mass,(1-f)*mass,local_mass])
    common = acceleration(np.zeros(3),centers[2:],mu[2:])
    return center,centers,mu,common


def posterior(row, geom, bulk, mass, width, nodes):
    center, centers, mu, common = geom
    n = directions([row])[0]
    z = np.linspace(-9.,9.,nodes)
    log_measure = -.5*z**2
    log_measure[[0,-1]] -= np.log(2.)  # trapezoidal endpoint weights
    d0 = row["distance_mpc"]
    # Smooth on each side of the median, preserving the published 16/84% endpoints.
    log_width = np.where(z<0, -np.log1p(-row["err_minus_mpc"]/d0), np.log1p(row["err_plus_mpc"]/d0))
    distance = d0*np.exp(z*log_width)
    q = distance[:,None]*n-center
    r = norm(q)
    rhat = q/r[:,None]
    external = acceleration(q,centers,mu)-common
    radial_force = -G*mass*1e12/H**2*rhat/r[:,None]**2
    err = row["err_v_kms"]
    observing = row["v_lg_kms"] - bulk @ n
    var = width**2 + err**2
    sig_los = width*err/np.sqrt(var)
    eye = np.eye(3)
    project = eye - n[:,None]*n
    pm = row.get("astrometry")
    axes = sig_tan = None
    if pm:
        ra,dec = np.deg2rad([row["ra_deg"],row["dec_deg"]])
        tangent = np.array([[-np.sin(ra),np.cos(ra),0.],
                            [-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)]])
        lam,rotation = np.linalg.eigh(pm["cov_masyr2"])
        axes = rotation.T @ tangent
        conversion = 4740.47046*distance
        pm_masyr = np.array([pm["pmra_masyr"],pm["pmdec_masyr"]])
        apex = 316*cosine_direction(93.,-4.) @ EQ_TO_GAL
        measured_tan = conversion[:,None]*(rotation.T @ pm_masyr) + axes @ (apex-bulk)
        noise_tan = conversion[:,None]**2*lam
        tan_var = width**2 + noise_tan
        sig_tan = width*np.sqrt(noise_tan/tan_var)
    result = {}
    for delta in DELTAS:
        orbit = grid(delta)
        # Spherical nonlinear radial flow plus first-order correction for the
        # resolved pair and the differential external force at present comoving q.
        mean = orbit.speed(r,mass)[:,None]*rhat + H*orbit.kernel*(external-radial_force)
        residual = observing-mean @ n
        weights = log_measure - .5 * residual**2/var
        conditioned = mean + (width**2/var)*residual[:,None]*n
        if pm:
            dtan = measured_tan - mean @ axes.T
            # The data have units mas/yr. Include the Jacobian for the two
            # velocity coordinates to avoid a spurious distance-dependent weight.
            weights += 2*np.log(conversion)-.5*np.sum(np.log(tan_var)+dtan**2/tan_var,axis=1)
            conditioned += (width**2/tan_var*dtan) @ axes
        weights = np.exp(weights-logsumexp(weights))
        result[delta] = (weights,conditioned)
    def distance(da,db):
        wa,ma = result[da]
        wb,mb = result[db]
        diff = ma-mb
        tangent_norm = (np.sum((diff @ axes.T/sig_tan)**2,axis=1) if pm else
                        np.sum((diff @ project)**2,axis=1)/width**2)
        whitened = np.sqrt((diff @ n/sig_los)**2+tangent_norm)
        # Sum the shared mass times conditional TV at each D plus unmatched mass.
        return float(.5*np.sum(abs(wa-wb))+np.sum(np.minimum(wa,wb)*(2*ndtr(.5*whitened)-1)))
    tv = {f"{a:g} vs {b:g}":distance(a,b) for a,b in ((-.003,.003),(0.,.003),(0.,-.003))}
    return q,n,sig_los,axes,sig_tan,result,tv


def shell_barriers(centers, mu, common, sphere_origin):
    # Cover every direction by cells of fixed angular size. For each cell
    # use a lower bound on every Plummer distance and the uniform linear term.
    nl = 48
    lat = np.linspace(-np.pi/2,np.pi/2,nl,endpoint=False)+np.pi/(2*nl)
    lon = np.arange(2*nl)*np.pi/nl
    lat,lon = np.broadcast_arrays(lat[:,None],lon[None,:])
    direction = np.array([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]).reshape(3,-1).T
    limit = min(3.2, .85*norm(centers[2]-sphere_origin)) if mu[2]>0 else 3.2
    radii = np.linspace(.2,limit,120)
    bounds = []
    for r in radii:
        dx = r*np.pi/nl
        pts = sphere_origin + r*direction
        max_radius = r if not np.any(sphere_origin) else norm(pts)+dx
        lower = pts @ common - dx*norm(common) - .5*OL*max_radius**2
        for pos,m in zip(centers,mu,strict=True):
            lower -= m/np.sqrt(np.maximum(0.,norm(pts-pos)-dx)**2+EPS**2)
        bounds.append(lower.min())
    # Reach of any closed shell surrounding a given present radius.
    return radii,np.r_[np.maximum.accumulate(bounds[::-1])[::-1],-np.inf]


def lcdm_acc(t):
    a = (np.sqrt(OM/OL)*np.sinh(B*(t+cosmic_time(1.))))**(2/3)
    return OL-OM/(2*a**3)


def future(q0, velocity, geom, steps):
    _,centers,mu,common = geom
    shells = [(origin,*shell_barriers(centers,mu,common,origin))
              for origin in (np.zeros(3),centers[0],centers[1])]
    outer = norm(centers)[mu>0]
    mass = mu[mu>0]
    def lower(r):
        return lcdm_acc(0)*r - norm(common) - np.sum(mass/(r-outer)**2)
    escape_r = brentq(lower,max(outer)+.001,50.)+.001
    q = q0.copy()
    v = velocity.copy()/H
    dt = T_END/steps
    ids = np.arange(len(q))
    labels = np.zeros(len(q),dtype=np.int8)
    for i in range(steps+1):
        a = lcdm_acc(i*dt)
        if i%8==0 or i==steps:
            r = norm(q)
            energy = .5*np.sum(v*v,axis=1)+potential(q,centers,mu,common)-.5*a*r**2
            # dE/dt = -.5*dA/dt*r² <= 0. A(t) <= OL bounds all future barriers.
            bound = np.zeros(len(r),dtype=bool)
            for origin,radii,barrier in shells:
                shell_idx = np.searchsorted(radii,norm(q-origin),side="right")
                bound |= energy + .005 < barrier[shell_idx]
            escape = (r>escape_r) & (np.sum(q*v,axis=1)>0)
            if np.any(bound & escape):
                raise ArithmeticError("Conflicting sufficient criteria")
            labels[ids[bound]] = -1
            labels[ids[escape]] = 1
            keep = ~(bound|escape)
            q,v,ids = q[keep],v[keep],ids[keep]
            if not len(ids) or i==steps:
                break
        v += .5*dt*(acceleration(q,centers,mu)-common+a*q)
        q += dt*v
        v += .5*dt*(acceleration(q,centers,mu)-common+lcdm_acc((i+1)*dt)*q)
    return labels,escape_r


def evaluate(cat, tag, mass, f, width, local_mass, histories, draws=128, steps=512, seed=710421):
    rows=cat["rows"]
    mode = "minor" if f==.83 else "major"
    ref = next(item for item in cat["geometries"][mode]["all_unique"] if item["mass_1e12"]==mass)
    bulk = np.array(ref["fitted_group_bulk_xyz_equatorial_kms"])
    geom=system(cat,mass,f,local_mass)
    positions, velocities = {d:[] for d in histories},{d:[] for d in histories}
    products=[]
    for k,row in enumerate(rows):
        q,n,sig,axes,sig_tan,post,tv = posterior(row,geom,bulk,mass,width,513)
        tv2 = posterior(row,geom,bulk,mass,width,1025)[-1]
        unif = qmc.Sobol(4,scramble=True,seed=seed+k).random_base2(int(np.log2(draws)))
        z = ndtri(unif[:,1:])
        noise = width*z + (sig-width)*(z@n)[:,None]*n
        for d in histories:
            w,mean = post[d]
            idx = np.minimum(len(w)-1,np.searchsorted(np.cumsum(w),unif[:,0]))
            positions[d].append(q[idx])
            if axes is None:
                velocities[d].append(mean[idx]+noise)
            else:
                constrained_noise = sig*(z @ n)[:,None]*n + ((z @ axes.T)*sig_tan[idx]) @ axes
                velocities[d].append(mean[idx]+constrained_noise)
        z = np.linspace(-9.,9.,len(q))
        w0 = post[0.][0]
        products.append(dict(name=row["name"],posterior_tv_upper=tv,
                             baseline_mean_distance_quantile_z=float(w0 @ z),
                             max_posterior_mass_abs_distance_z_above_8=max(float(w[abs(z)>8].sum()) for w,_ in post.values()),
                             max_tv_change_double_distance_nodes=max(abs(tv[h]-tv2[h]) for h in tv)))
    histories = list(histories)
    # Integrate the paired states in one call with shared time stepping.
    states = np.concatenate([np.concatenate(positions[d]) for d in histories])
    speeds = np.concatenate([np.concatenate(velocities[d]) for d in histories])
    ids,escape_r = future(states,speeds,geom,steps)
    classes=ids.reshape(len(histories),len(rows),draws)
    validation = {}
    if -.003 in histories:
        indices = np.linspace(0,len(rows)*draws-1,32,dtype=int)
        q = states[indices]
        v = speeds[indices]
        repeat,_ = future(np.tile(q,(2,1)),np.tile(v,(2,1)),geom,steps)
        if not np.array_equal(repeat[:len(q)],repeat[len(q):]) or not np.array_equal(repeat[:len(q)],ids[indices]):
            raise ArithmeticError("Identical present phase points yielded different futures")
        _,centers,mu,common = geom
        ds = 1e-5
        gradient = np.column_stack([(potential(q+ds*e,centers,mu,common)-potential(q-ds*e,centers,mu,common))/(2*ds)
                                   for e in np.eye(3)])
        relative_error = norm(gradient+acceleration(q,centers,mu)-common)/(1+norm(gradient))
        if max(relative_error)>1e-6:
            raise ArithmeticError("Analytic force disagrees with potential gradient")
        validation = dict(exact_same_state_checks=len(q),max_force_gradient_relative_error=float(max(relative_error)))
    for k,rec in enumerate(products):
        rec["counts"]={}
        for i,d in enumerate(histories):
            s=classes[i,k]
            rec["counts"][str(d)] = dict(retained=int(sum(s==-1)),escaped=int(sum(s==1)),undecided=int(sum(s==0)))
        if -.003 in histories and .003 in histories:
            s,t = classes[histories.index(-.003),k],classes[histories.index(.003),k]
            rec["paired_opposite_fates"]=int(sum(s*t==-1))
    count=classes[histories.index(0.)]
    retained = np.sum(count==-1,axis=1)
    escaped = np.sum(count==1,axis=1)
    complete = retained + escaped
    score = abs(retained/np.maximum(1,complete)-.5)
    order = [i for i in np.argsort(score,kind="stable")
             if complete[i] >= .25*draws and min(retained[i],escaped[i]) > 0][:6]
    return dict(tag=tag,validation=validation,mass_1e12=mass,cena_fraction=f,prior_sigma_kms=width,local_group_mass_1e12=local_mass,
                bulk_kms=bulk.tolist(), draws_per_tracer=draws, future_steps=steps,
                escape_certification_radius_mpc=escape_r,
                closest_half_retained_among_classified_with_both_fates_and_at_least_quarter_resolved=[rows[i]["name"] for i in order],
                max_posterior_tv_upper=max(max(p["posterior_tv_upper"].values()) for p in products),
                max_quadrature_change=max(p["max_tv_change_double_distance_nodes"] for p in products),
                rows=products),classes


def main():
    cat=json.loads((IN/"cena_trgb.json").read_text())
    astrometry=json.loads((OUT.parent/"astrometry.json").read_text())
    pm_lookup={r["name"]:r for r in astrometry["rows"]}
    aliases={m["new_name"]:m["previous_name"] for m in cat["matches_within_2arcmin"]["local_group"]}
    pm_used={}
    for row in cat["rows"]:
        match=pm_lookup.get(aliases.get(row["name"]))
        if match:
            row["astrometry"]=match
            pm_used[row["name"]]=match["name"]
    configs=[("primary",7.3,.70,60.,2.,DELTAS),("flow_mass",2.6,.83,60.,2.,[0.]),
             ("cold_prior",7.3,.70,32.,2.,[0.]),("hot_prior",7.3,.70,100.,2.,[0.]),
             ("no_external_group",7.3,.70,60.,0.,[0.])]
    output=[]
    for cfg in configs:
        draws = 512 if cfg[0]=="primary" else 256
        rec,labels=evaluate(cat,*cfg,draws=draws)
        output.append(rec)
        print(cfg[0],rec["max_posterior_tv_upper"],rec["closest_half_retained_among_classified_with_both_fates_and_at_least_quarter_resolved"],flush=True)
        if cfg[0]=="primary":
            fine,checked=evaluate(cat,*cfg,draws=draws,steps=1024)
            rec["refinement_double_steps"] = dict(changed_labels=int(np.sum(checked!=labels)),
                total_labels=int(labels.size),fraction=float(np.mean(checked!=labels)),
                max_individual_probability_difference=float(np.max(np.abs((labels==-1).mean(axis=2)-(checked==-1).mean(axis=2)))))
    product=dict(catalog="results/group_flow/cena_trgb.json",sample="All 50 unique published Hubble-fit objects; seven overlap with the Local Group field sample, 12 with the older Cen A list.",
        proper_motion_matches=pm_used, proper_motion_source="results/escape_edge/astrometry.json",
        pm_transform="Match archived proper motions by the existing two-arcminute table. Treat angular coordinates of the matched measurements as coincident. Use the Karachentsev & Makarov solar apex of 316 km/s towards Galactic l=93,b=-4 from the Faucher et al. frame convention. Condition using the full archived PM covariance in tangent-plane equatorial coordinates with the conversion 4740.47 D[Mpc] km/s per mas/yr. Include the two-coordinate Jacobian in the distance likelihood.",
        frame_reference="https://articles.adsabs.harvard.edu/pdf/1996AJ....111..794K",
        common_future="Prescribed fixed physical Plummer positions and masses for Cen A and M83, plus an optional Local Group monopole at the archived MW–M31 midpoint. External LG acceleration at the barycentre is removed. Satellites are test particles. The smooth flat matter+Lambda acceleration is shared by all past histories. This is a fixed-potential stress model, not a reconstructed future of the pair. N-body group evolution and capture by distant structures are unmodeled.",
        history="Past prior mean: single-center cold nonlinear shell velocity plus linear differential correction for the resolved pair and Local Group using common p=1 mass growth. Residual components independent Gaussian. At each distance node analytically condition the velocity on measured LG-frame v_los and its error. Posterior distance weights include the same likelihood. The bulk vector is fixed to its previously archived fit for that mass and barycenter. Measured transverse components from the three Local Group crossmatches enter their velocity likelihood. Other transverse velocities follow the assumed conditional prior.",
        bound="For any common future decision set in phase space, the history difference in its probability is <= TV. Upper bound sums unequal distance-node weights plus their shared weights times exact TV of two equal-covariance conditional velocity Gaussians. Trapezoidal integration in standard-normal distance quantile coordinates from -9 to +9, calibrated to the catalog median and asymmetric errors. Distances to the two massive galaxies and their uncertain motions remain fixed within a scenario. The 513/1025-node check measures numerical variation.",
        classification="Scrambled Sobol draws per object (512 primary, 256 in alternate choices). 3/H0 = 41.9 Gyr search horizon for sufficient certificates. Retained if current E is below a lower potential bound everywhere on an enclosing sphere centered on the barycentre or on either host, excluding the Local Group mass, for all future time; E decreases under rising LCDM acceleration. Escape requires outward motion past a radius where radial acceleration remains positive even for the worst direction. Others undecided. Nearby and captured-by-another-group trajectories can stay undecided. Escaping anywhere relative to the nominated host can be more common than this conservative witness.",
        identical_state_control="The shared future integrator accepts positions and velocities, mass and environment. It takes no history parameter. Identical present inputs give identical labels.",
        G=G,H0=H,softening_mpc=EPS,horizon_Hubble_times=T_END,random_seed=710421,
        conventions="Solar-mass inputs scaled from published flow and virial estimates. Cen A fractions from Faucher et al.; external LG mass 2e12 used as an environmental scenario. All masses are fixed excesses for future evolution. Separate scenarios are not independent experiments.",
        cases=output)
    OUT.parent.mkdir(parents=True,exist_ok=True)
    OUT.write_text(json.dumps(product,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
