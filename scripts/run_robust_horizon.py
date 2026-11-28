"""Executed response to the exact-symmetry limitation found in cycle two."""
from pathlib import Path
import sys,json,csv
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from cosmolocal.extended import SphericalPotential
from cosmolocal.model import LCDM
from cosmolocal.tides import integrate_tides,initial_state,finite_horizon_certificate


def main():
    p=SphericalPotential("plummer",.05).matched_enclosed(.49)
    K0=np.diag([-.015,-.015,.03]);bg=LCDM();epoch=2.0
    baseline=integrate_tides(initial_state(radial_speed=.05,azimuth=.4),p,K0,
                              t_end=epoch,stop_on_certificate=False,
                              rtol=1e-12,atol=1e-14,max_step=.025)
    y=baseline.solution.y[:6,-1]
    rows=[]
    for uncertainty in [0,1e-8,1e-6,1e-5,1e-4,1e-3,.01]:
        for horizon in [1,10,20,60,100]:
            rows.append(finite_horizon_certificate(y,p,K0,uncertainty,horizon,bg,epoch))
    out=ROOT/"results/environment"
    with (out/"robust_horizons.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    # Challenge a nonzero-uncertainty positive certificate with multiple tensor
    # orientations, both eigenvalue signs, and off-diagonal torques. These do
    # not exhaust the uncertainty ball; the proof, not sampling, is the guarantee.
    uncertainty=1e-4;horizon=60
    certificate=finite_horizon_certificate(y,p,K0,uncertainty,horizon,bg,epoch)
    if not certificate["certified"]:raise RuntimeError("Chosen finite-horizon challenge not certified")
    shifted_bg=LCDM(a_initial=float(bg.scale_factor(epoch)))
    rng=np.random.default_rng(20261106);checks=[]
    for i in range(12):
        A=rng.normal(size=(3,3));D=(A+A.T)/2
        D-=np.trace(D)*np.eye(3)/3
        D*=uncertainty/np.linalg.norm(D,ord=2)
        run=integrate_tides(y,p,K0+D,bg=shifted_bg,t_end=horizon,
                            stop_on_certificate=False,rtol=1e-12,atol=1e-14,max_step=.04)
        sample=np.linspace(0,horizon,3001)
        radius=np.linalg.norm(run.solution.sol(sample)[:3],axis=0)
        checks.append(dict(id=i,perturbation=D.tolist(),operator_norm=float(np.linalg.norm(D,ord=2)),
                           integration_end=run.time,max_radius=float(radius.max()),
                           certificate_radius=certificate["radius"],
                           work_error=run.work_error,
                           stayed_inside=bool(radius.max()<certificate["radius"] and run.time==horizon)))
    result=dict(date="2026-11-06",conditional_epoch=epoch,state=y.tolist(),nominal_K=K0.tolist(),
                scope="Fixed present state, all constant symmetric D with spectral norm <= uncertainty; not a shared uncertain past",
                certificate=certificate,challenge_seed=20261106,challenge_samples=checks,
                all_sampled_paths_inside=all(r["stayed_inside"] for r in checks),
                numerical_rigor="Floating-point proof evaluation and ODE checks, not interval validation")
    (out/"robust_horizons.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2),flush=True)


if __name__=="__main__":main()
