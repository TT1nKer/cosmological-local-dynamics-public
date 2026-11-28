"""Compare histories on measured heliocentric distances, velocities, and sky directions."""
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, ndtr

from group_flow_orbits import G, grid

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "results/group_flow"
DELTAS = (-.03, -.02, -.01, -.003, 0., .003, .01, .02, .03)


def sky_unit(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    return np.stack([np.cos(l)*np.cos(b),np.sin(l)*np.cos(b),np.sin(b)],axis=-1)


def observations():
    rows = json.loads((DEST / "galaxies.json").read_text())["rows"]
    m31, = [r for r in rows if "M31" in r["name"]]
    pair = [r for r in rows if r["name"].startswith("HIZSS")]
    assert len(pair) == 2 and pair[0]["distance_mpc"] == pair[1]["distance_mpc"]
    merged = dict(pair[0],name="HIZSS 3 A+B")
    merged["vhel_kms"] = np.mean([r["vhel_kms"] for r in pair])
    # Equal component weights; allow half the velocity separation as a systemic uncertainty.
    err = sum(r["vhel_error_kms"]**2 for r in pair)/4
    merged["vhel_error_kms"] = np.sqrt(err + ((pair[1]["vhel_kms"]-pair[0]["vhel_kms"])/2)**2)
    field = [r for r in rows if r is not m31 and r not in pair] + [merged]
    return field, m31


@dataclass(frozen=True)
class Settings:
    environment: str = "named"
    power: int = 1
    initial: float = .1
    growing: bool = False
    h0: float = 70.
    center_fraction: float = .5
    neighbor_version: str = "literature"
    quadrature: int = 15


class Flow:
    def __init__(self, rows, m31, sources, options=Settings()):
        self.opt = options
        self.rows = rows
        self.n = sky_unit([r["l_deg"] for r in rows], [r["b_deg"] for r in rows])
        self.y = np.array([r["vhel_kms"] for r in rows])
        self.err = np.array([r["vhel_error_kms"] for r in rows])
        self.distance = np.array([r["distance_mpc"] for r in rows])
        self.distance_err = np.array([r["distance_error_mpc"] for r in rows])
        z, weights = np.polynomial.hermite.hermgauss(options.quadrature)
        self.w = weights/np.sqrt(np.pi)
        distances = self.distance[:,None] + np.sqrt(2.)*self.distance_err[:,None]*z
        # Very remote quadrature tails can have non-physical distances. Zero
        # their prior weights, renormalize each row, and evaluate at a safe D.
        positive = distances > 0
        self.weights = np.broadcast_to(self.w, distances.shape)*positive
        self.weights /= self.weights.sum(axis=1)[:,None]
        self.logweights = np.full_like(self.weights,-np.inf)
        np.log(self.weights, out=self.logweights, where=self.weights>0)
        distances = np.where(positive, distances, self.distance[:,None])
        center = options.center_fraction*m31["distance_mpc"]*sky_unit(m31["l_deg"],m31["b_deg"])
        self.pos = distances[:,:,None]*self.n[:,None,:] - center
        self.radius = np.linalg.norm(self.pos,axis=2)
        self.dot = np.einsum("nk,njk->nj",self.n,self.pos)/self.radius
        # N_galaxy x N_distance x N_nuisance. Fit in the observed heliocentric frame.
        self.dipole = -100*np.broadcast_to(self.n[:,None,:],self.pos.shape)
        if options.environment.startswith("named"):
            self.field = np.zeros_like(self.pos)
            for src in sources[options.neighbor_version]:
                direction = sky_unit(src["l_deg"],src["b_deg"])
                D = src["distance_mpc"]*direction - center
                dr = D - self.pos
                self.field += G*src["mass_msun"]*(dr/np.linalg.norm(dr,axis=2)[:,:,None]**3
                                                  - D/np.linalg.norm(D)**3)
            self.field = np.einsum("nk,njk->nj",self.n,self.field)/options.h0
        elif options.environment == "shear":
            x,y,z = self.pos.transpose(2,0,1)
            a,b,c = self.n.T[:,:,None]
            self.shear = 20*np.stack([a*x-c*z,b*y-c*z,a*y+b*x,a*z+c*x,b*z+c*y],axis=2)

    def design(self, orbit):
        env = self.opt.environment
        if env == "none":
            return self.dipole
        if env == "shear":
            return np.concatenate([self.dipole,self.shear],axis=2)
        terms = [self.dipole,(self.field*orbit.kernel)[:,:,None]]
        if env == "named_isotropic":
            terms.append((20*self.radius*self.dot)[:,:,None])
        return np.concatenate(terms,axis=2)

    def gravity(self, orbit, logmass):
        h = self.opt.h0
        scale = (G*1e12*np.exp(logmass)/h**2)**(1/3)
        radius = self.radius/scale
        # q>0 is needed for radial projection; negligible far distance tails
        # outside the precomputed small-q branch are flagged, not extrapolated.
        phi = orbit.relative_momentum(radius)
        if not np.isfinite(phi).all():
            raise ValueError("Unresolved shell at a quadrature node")
        v = h*(self.radius+scale*phi)*self.dot
        dlogm = h*scale*(phi-radius*orbit.relative_momentum(radius,1))*self.dot/3
        return v,dlogm

    def fit(self, delta, mask=None, start=None, fixed_neighbor_scale=None):
        orbit = grid(delta,self.opt.power,self.opt.initial,self.opt.growing)
        design = self.design(orbit)
        grav_cache = {}
        mask = np.ones(len(self.y),bool) if mask is None else np.asarray(mask)
        def loss(p):
            if p[0] not in grav_cache:
                grav_cache[p[0]] = self.gravity(orbit,p[0])
            v, dv = grav_cache[p[0]]
            mu = v + design @ p[1:-1]
            scatter2 = np.exp(2*p[-1])
            var = self.err[:,None]**2+scatter2
            residual = self.y[:,None]-mu
            terms = self.logweights - .5*(np.log(2*np.pi*var) + residual**2/var)
            norm = logsumexp(terms,axis=1)
            post = np.exp(terms-norm[:,None])*mask[:,None]
            slope = -post*residual/var
            grad = np.r_[np.sum(slope*dv), np.einsum("ij,ijk->k",slope,design),
                         np.sum(post*scatter2/var*(1-residual**2/var))]
            return -np.sum(norm[mask]), grad
        n = design.shape[-1]
        if start is None:
            start = np.r_[np.log(2.),-.3,3.,-.25,np.zeros(n-3),np.log(35.)]
        bounds = [(np.log(.15),np.log(15))] + [(-8,8)]*3 + [(-8,8)]*(n-3) + [(np.log(2.),np.log(180.))]
        if self.opt.environment.startswith("named") and self.opt.environment != "named_signed":
            bounds[4] = (0,8)
        if fixed_neighbor_scale is not None:
            if not self.opt.environment.startswith("named"):
                raise ValueError("A fixed neighbor scale requires a named neighbor model")
            bounds[4] = (fixed_neighbor_scale, fixed_neighbor_scale)
        result = minimize(loss,start,jac=True,bounds=bounds,method="L-BFGS-B",
                          options=dict(ftol=1e-14,gtol=1e-7,maxiter=500,maxls=45))
        if not result.success:
            raise ValueError(result.message)
        p = result.x
        mu = self.gravity(orbit,p[0])[0]+design @ p[1:-1]
        vpred = np.sum(self.weights*mu,axis=1)
        scatter = np.exp(p[-1])
        var = scatter**2+self.err**2
        logs = logsumexp(self.logweights-.5*((self.y[:,None]-mu)**2/var[:,None]+np.log(2*np.pi*var[:,None])),axis=1)
        return dict(params=p.tolist(), mass_1e12=float(np.exp(p[0])),scatter_kms=float(scatter),
                    nll=float(-sum(logs[mask])), pred=vpred.tolist(), logp=logs.tolist(),
                    rms_kms=float(np.mean((self.y[mask]-vpred[mask])**2)**.5))

    def means(self, delta, params):
        orbit = grid(delta,self.opt.power,self.opt.initial,self.opt.growing)
        return self.gravity(orbit,params[0])[0] + self.design(orbit) @ np.array(params[1:-1])


def identification(model, fits, delta, seed=6813, draws=12000):
    """Give the oracle the latent distances and true nuisances, then repeat with nearby nuisance values."""
    p = np.array(fits[0.]["params"])
    mu0 = model.means(0.,p)
    sig = np.hypot(model.err, np.exp(p[-1]))
    fixed = model.means(delta,p)-mu0
    # At fixed false history choose the mass/dipole/environment closest to the true mean field.
    orbit = grid(delta,model.opt.power,model.opt.initial,model.opt.growing)
    design = model.design(orbit)
    def distance(palt):
        gravity, derivative = model.gravity(orbit,palt[0])
        dif = gravity + design @ palt[1:] - mu0
        wd = model.weights*dif/sig[:,None]**2
        return np.sum(wd*dif)/2, np.r_[np.sum(wd*derivative),np.einsum("ij,ijk->k",wd,design)]
    bounds = [(np.log(.15),np.log(15))]+[(-8,8)]*(design.shape[-1])
    if model.opt.environment.startswith("named") and model.opt.environment != "named_signed":
        bounds[4] = (0,8)
    alt = minimize(distance,p[:-1],method="L-BFGS-B",jac=True,bounds=bounds,
                   options=dict(ftol=1e-18,gtol=1e-12,maxiter=500,maxls=50))
    if not alt.success and np.max(np.abs(alt.jac)) > 1e-6:
        raise ValueError(alt.message)
    matched = model.means(delta,np.r_[alt.x,p[-1]])-mu0
    record = {}
    for key, diff in (("fixed",fixed), ("refit_mean_field",matched)):
        size = np.sum(model.weights*diff**2,axis=1)
        snr = np.sqrt(np.sum(size/sig**2))
        record[key] = dict(rms_kms=float(np.sqrt(size.mean())), max_at_measured_distance_kms=float(
            max(abs(diff[:,diff.shape[1]//2]))), whitened_norm=float(snr),
            equal_prior_oracle_accuracy_upper=float(ndtr(snr/2)))
    # Mock observations sampled at these exact sky directions, distance posteriors,
    # and fitted scatter. With latent distances revealed the likelihood ratio is optimal.
    rng = np.random.default_rng(seed)
    indices = np.stack([rng.choice(len(w),size=draws,p=w) for w in model.weights],axis=1)
    z = rng.standard_normal(indices.shape)
    true_alt = rng.random(draws)<.5
    for key,diff in (("fixed",fixed),("refit_mean_field",matched)):
        gap = diff[np.arange(len(sig)),indices]/sig
        loglr = np.sum((z + (true_alt[:,None]-.5)*gap)*gap,axis=1)
        record[key]["mock_correct_fraction"] = float(np.mean((loglr>0)==true_alt))
    record.update(matched_mass_1e12=float(np.exp(alt.x[0])), matched_linear_params=alt.x[1:].tolist(),
                  mc_trials=draws, seed=seed)
    return record


def sky_folds(direction):
    corners = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
    return np.argmax(direction @ corners.T,axis=1)


def validate_orbits():
    independent = json.loads((DEST/"orbit_audit.json").read_text())["rows"]
    differences = []
    for row in independent:
        result = grid(row["delta"]).speed(row["target_r_Mpc"],row["mass_Msun"]/1e12)
        differences.append(float(abs(result-row["v_kms"])))
    if max(differences) > .001:
        raise ValueError(f"orbit interpolation disagrees by {max(differences)} km/s")
    return max(differences)


def main():
    rows, m31 = observations()
    sources = json.loads((DEST/"neighbors.json").read_text())["variants"]
    output = dict(input_objects=[r["name"] for r in rows], velocity=[r["vhel_kms"] for r in rows],
                  error=[r["vhel_error_kms"] for r in rows], audit_max_kms=validate_orbits(), experiments={})
    choices = [
        ("primary",{}), ("without_neighbors",dict(environment="none")), ("angular_shear",dict(environment="shear")),
        ("free_isotropic_gradient",dict(environment="named_isotropic")), ("signed_neighbors",dict(environment="named_signed")),
        ("updated_neighbors",dict(neighbor_version="updated")), ("late_mass_assembly",dict(power=2)),
        ("start_at_a_0.2",dict(initial=.2)), ("growing_initial_velocity",dict(growing=True)),
        ("h0_65",dict(h0=65.)), ("h0_75",dict(h0=75.)),
        ("barycenter_0.4",dict(center_fraction=.4)), ("barycenter_0.6",dict(center_fraction=.6)),
        ("drop_hizss",{}), ("higher_quadrature",dict(quadrature=25))]
    for tag,kw in choices:
        sample = [r for r in rows if not r["name"].startswith("HIZSS")] if tag=="drop_hizss" else rows
        model = Flow(sample,m31,sources,Settings(**kw))
        fits = {0.:model.fit(0.)}
        amplitudes = DELTAS if tag=="primary" else (-.03,-.003,.003,.03)
        fits.update({d:model.fit(d,start=fits[0.]["params"]) for d in amplitudes if d})
        respect = {d:identification(model,fits,d) for d in (-.003,.003,.03)} if tag in (
            "primary","without_neighbors","angular_shear","late_mass_assembly","growing_initial_velocity",
            "updated_neighbors","free_isotropic_gradient") else {}
        out = dict(settings=vars(model.opt), fits={str(k):v for k,v in fits.items()}, distinguishability=respect)
        if tag == "primary":
            # Profile measured velocities at published masses as well as at the free optimum.
            profile = []
            for beta in (0., .1, .25, .5, .75, 1., 1.25, 1.5, 2.):
                fit = model.fit(0., start=fits[0.]["params"], fixed_neighbor_scale=beta)
                profile.append(dict(scale=beta, mass_1e12=fit["mass_1e12"], scatter_kms=fit["scatter_kms"],
                                    delta_deviance=2*(fit["nll"]-fits[0.]["nll"])))
            out["neighbor_profile_at_baseline"] = profile
        if tag in ("primary","without_neighbors","angular_shear"):
            fold = sky_folds(model.n)
            by_history = {}
            for d in (0., -.003, .003, -.03, .03):
                splits = []
                for k in range(4):
                    held = fold==k
                    fit = model.fit(d, ~held, start=fits[d]["params"])
                    pred = np.array(fit["pred"])[held]
                    splits.append(dict(n=int(held.sum()), held=np.flatnonzero(held).tolist(),
                            sse=float(np.sum((model.y[held]-pred)**2)),
                            nll=float(-np.sum(np.array(fit["logp"])[held]))))
                by_history[str(d)] = splits
            out["sky_folds"] = by_history["0.0"]
            out["sky_folds_by_history"] = by_history
        output["experiments"][tag]=out
        print(tag, "mass",round(fits[0.]["mass_1e12"],3),"scatter",round(fits[0.]["scatter_kms"],3),
              "delta_deviance(+.03)", round(2*(fits[.03]["nll"]-fits[0.]["nll"]),5),flush=True)
    (DEST/"fits.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
