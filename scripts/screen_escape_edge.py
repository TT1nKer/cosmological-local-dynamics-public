"""Classify measured Local Group galaxies under a common future in matched past histories."""
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp, ndtr, ndtri
from scipy.stats import qmc

from escape_edge_future import Future
from fit_observed_group_flow import observations, sky_unit

DEST = Path(__file__).resolve().parents[1]/"results/escape_edge"
HISTORIES = ("-0.003","0.0","0.003")
KEYS = ("retained","undecided","escaped")
K = 4740.4704635  # km/s per mas/yr at 1 Mpc


def read(name):
    return json.loads((DEST/name).read_text())


def frames(row, pm):
    n = sky_unit(row["l_deg"],row["b_deg"])
    if pm:
        from read_escape_edge_astrometry import equatorial_basis_galactic
        _,east,north = equatorial_basis_galactic(pm["ra_deg"],pm["dec_deg"])
    else:
        east = sky_unit(row["l_deg"]+90,0)
        north = np.cross(n,east)
    east = east-np.dot(east,n)*n
    east /= np.linalg.norm(east)
    up = np.cross(n,east)
    if np.dot(up,north)<.999:
        raise ValueError("Astrometry and catalog pointings disagree")
    basis = np.array([n,east,up])
    if pm:
        ev, axes = np.linalg.eigh(np.array(pm["cov_masyr2"]))
        if min(ev)<=0:
            raise ValueError("Non-positive proper-motion covariance")
        basis[1:] = axes.T @ basis[1:]
        return basis, axes.T @ [pm["pmra_masyr"],pm["pmdec_masyr"]], np.sqrt(ev)
    return basis, None, None


class Posterior:
    def __init__(self,row,field,pm,observer,sigma,order=120):
        self.basis, proper, pmerr = frames(row,pm)
        nodes = np.array(field["distance_mpc"])
        z, gw = np.polynomial.legendre.leggauss(order)
        self.d = (nodes[0]+nodes[-1])/2 + (nodes[-1]-nodes[0])*z/2
        sd, nominal = row["distance_error_mpc"],row["distance_mpc"]
        ld = -.5*((self.d-nominal)/sd)**2 + np.log(gw*(nodes[-1]-nodes[0])/(2*np.sqrt(2*np.pi)*sd))
        tail = ndtr((nodes[0]-nominal)/sd)-ndtr(-nominal/sd) + ndtr((nominal-nodes[-1])/sd)
        observer = self.basis @ observer
        vals = np.zeros((order,3))
        errs = np.full_like(vals,np.inf)
        vals[:,0] = row["vhel_kms"]+observer[0]
        errs[:,0] = row["vhel_error_kms"]
        measured = 1
        jac = np.zeros(order)
        log_max = -.5*np.log(2*np.pi*(sigma**2+errs[0,0]**2))
        if pm:
            convert = K*self.d[:,None]
            vals[:,1:] = proper*convert + observer[1:]
            errs[:,1:] = pmerr*convert
            # The measured datum is angular. Include its density Jacobian when comparing distances.
            jac = 2*np.log(K*self.d)
            log_max -= np.sum(np.log(pmerr*np.sqrt(2*np.pi)))
            measured = 3
        variance = sigma*sigma+errs*errs
        gain = sigma*sigma/variance
        self.sd = np.full_like(vals,sigma)
        self.sd[:,:measured] *= errs[:,:measured]/np.hypot(sigma,errs[:,:measured])
        self.w, self.means, self.tail, self.log_evidence = {}, {}, {}, {}
        for key in HISTORIES:
            cold = CubicSpline(nodes,np.array(field["velocity_kms"][key]),axis=0)(self.d) @ self.basis.T
            self.means[key] = cold+gain*(vals-cold)
            diff = (vals-cold)[:,:measured]
            var = variance[:,:measured]
            loge = ld+jac-.5*np.sum(diff**2/var+np.log(2*np.pi*var),axis=1)
            norm = logsumexp(loge)
            self.log_evidence[key] = float(norm)
            self.w[key] = np.exp(loge-norm)
            # Absolute evidence outside the modeled distance interval is at most tail * max(likelihood).
            self.tail[key] = float(1/(1+np.exp(norm-log_max)/max(tail,1e-300)))

    def tv(self,low,high):
        a,b = self.w[low],self.w[high]
        gap = np.linalg.norm((self.means[high]-self.means[low])/self.sd,axis=1)
        distance_weight = .5*np.sum(abs(a-b))
        local = (2*ndtr(gap/2)-1)
        inside = distance_weight+np.sum(np.minimum(a,b)*local)
        return dict(in_window_upper=float(inside), distance_reweight=float(distance_weight),
                    max_distance_tail=float(max(self.tail[low],self.tail[high])),
                    full_upper=float(min(1.,inside+max(self.tail[low],self.tail[high]))))

    def draw(self,u,center):
        j = np.searchsorted(np.cumsum(self.w["0.0"]),u[:,0]).clip(0,len(self.d)-1)
        z = ndtri(u[:,1:])
        v = self.means["0.0"][j]+self.sd[j]*z
        x = self.d[j,None]*self.basis[0]-center
        weights = {}
        for key in HISTORIES:
            gap = (self.means[key][j]-self.means["0.0"][j])/self.sd[j]
            ratio = self.w[key][j]/self.w["0.0"][j]
            w = ratio*np.exp(np.sum(z*gap-.5*gap**2,axis=1))
            weights[key] = w/w.sum()
        return x, v @ self.basis, weights


def random_points(power,seed):
    return qmc.Sobol(4,scramble=True,seed=seed).random_base2(power).clip(1e-12,1-1e-12)


def probabilities(labels,weights):
    return {key:{name:float(w[labels==i].sum()) for i,name in zip((-1,0,1),KEYS)}
            for key,w in weights.items()}


def inputs():
    model = read("history_field.json")
    catalog,_ = observations()
    field = {r["name"]:r for r in model["rows"]}
    pm = {r["name"]:r for r in read("astrometry.json")["rows"]}
    return model,catalog,field,pm


def evaluate(tag,rows,fields,pms,model, mass=2.,neigh=1., sigma=32.4125, no_pm=False,
             alternate_frame=False, merging_pair=False, power=8, refine=False, seed=284191):
    center = np.array(model["barycenter_mpc"])
    obs = np.array(model["observer_velocity_kms"])
    if alternate_frame:
        obs = 316*sky_unit(93.,-4.)
    future = Future(center,mass,neigh,merging_pair=merging_pair)
    records = []
    for i,row in enumerate(rows):
        name = row["name"]
        pm = None if no_pm else pms.get(name)
        post = Posterior(row,fields[name],pm,obs,sigma)
        u = random_points(power,seed+i)
        x,v,weights = post.draw(u,center)
        labels, times = future.classify(x,v)
        check = {}
        if refine:
            # An entire independent grid refinement on the same phase-space draws.
            fine,times = future.classify(x,v,step=.004)
            check = dict(changed=int(np.sum(labels!=fine)),samples=len(labels))
            labels = fine
        limits = {a+" to "+b:post.tv(a,b) for a,b in ((HISTORIES[0],HISTORIES[2]),("0.0",HISTORIES[2]),(HISTORIES[0],"0.0"))}
        records.append(dict(name=name,proper_motion_used=bool(pm), P=probabilities(labels,weights),
                    counts=dict(zip(KEYS,[int(np.sum(labels==j)) for j in (-1,0,1)])),
                    max_time_H0=float(times.max()), tv=limits,refinement=check))
    print(tag, sorted([(round(abs(r["P"]["0.0"]["retained"]-r["P"]["0.0"]["escaped"]),3),r["name"]) for r in records])[:4],flush=True)
    return dict(tag=tag,mass_1e12=mass,neighbor_multiplier=neigh,velocity_prior_sd=sigma,
                proper_motions=not no_pm,merging_pair=merging_pair,observer_kms=obs.tolist(),count=2**power,seed=seed,rows=records)


def main():
    mod,rows,fields,pms = inputs()
    configs = [("primary",dict(power=10,refine=True)),("repeat_scramble",dict(power=10,seed=271647)),
               ("shrinking_mw_m31_pair",dict(merging_pair=True)),("future_mass_1",dict(mass=1.)),("future_mass_4",dict(mass=4.)),
               ("neighbors_half",dict(neigh=.5)),("neighbors_double",dict(neigh=2.)),
               ("future_no_neighbors",dict(neigh=0.)),("narrow_prior",dict(sigma=15.)),
               ("broad_prior",dict(sigma=60.)),("ignore_pm",dict(no_pm=True)),
               ("published_solar_apex",dict(alternate_frame=True))]
    ans = [evaluate(k,rows,fields,pms,mod,**kw) for k,kw in configs]
    updates = read("edge_updates.json")["targets"]
    targeted = []
    for name, update in updates.items():
        original = next(r for r in rows if r["name"]==name)
        for dist in update["distances"]:
            revised = dict(original, distance_mpc=dist["distance_mpc"], distance_error_mpc=dist["distance_error_mpc"],
                           vhel_kms=update["vhel_kms"], vhel_error_kms=update["vhel_error_kms"])
            for k,kw in [("primary",{}),("shrinking_pair",dict(merging_pair=True)),("light_host",dict(mass=1.)),
                         ("heavy_host",dict(mass=4.)),("broad_prior",dict(sigma=60.))]:
                run = evaluate(k,[revised],fields,pms,mod,power=11,refine=True,**kw)
                run["distance_source"],run["distance_mpc"] = dist["source"], dist["distance_mpc"]
                targeted.append(run)
    out = dict(method="Same future for every past. Sobol draws from reference normalized distance and velocity posterior. The two other histories are evaluated on those exact same trajectories by normalized importance weights. Undecided orbits stay separate. 'full_upper' bounds the probability difference in any outcome under the stated Gaussian prior and measurements, including a conservative distance-tail term. Numerical quadrature is not interval arithmetic.",
               potential="All scenarios keep the registered past cold velocity mean with 2e12 solar masses and three neighbors. Future mass and neighbor multipliers vary separately, to stress escape classification without claiming a joint reconstruction of mass growth. Central Plummer length .12 Mpc, neighbors .22 Mpc. H0=70, Omega_m=.3; neighbor physical distances follow a(t); masses fixed in future. A supplementary future splits the central mass equally at the current MW/M31 locations; their barycentric offsets decay as exp(-H0*t/0.5). This is a prescribed sensitivity scenario. The diffuse sheet is omitted.",
               settings=ans, updated_target_measurements=targeted)
    (DEST/"lg_fates.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
