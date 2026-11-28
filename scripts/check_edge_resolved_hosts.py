"""Challenge the common-past witness with distinct Milky Way and M31 gravity."""
import json
import numpy as np

from check_edge_common_past import DEST, data, solve_matched_sky
from escape_edge_future import Future


def main():
    update,observer,center,*_ = data()
    case = json.loads((DEST/"common_past.json").read_text())["fixed_measurement_mass_search"]
    source = case["witness"]
    x = np.array([source[h]["group_x_mpc"] for h in ("negative","positive")])
    v = np.array([source[h]["group_v_kms"] for h in ("negative","positive")])
    labels,t = Future(center,mass=case["mass_1e12"],merging_pair=True).classify(x,v,step=.001,duration=25.)
    original = dict(labels=labels.tolist(),times_H0t=t.tolist(),mass_1e12=case["mass_1e12"])
    results = {}
    def trial(mass):
        if mass not in results:
            model = Future(center,mass=mass,merging_pair=True)
            res = solve_matched_sky(model,center,observer,update,np.array([1.172]),update["distances"][0],
                                    offsets=((-337.8-update["vhel_kms"])/update["vhel_error_kms"],),
                                    resolved_past=True)
            results[mass] = res
        return tuple(map(int,next(iter(results[mass]["distinct_fate_pairs"])).split(",")))
    masses = [.6,.8,1.,1.2,1.4,1.6,1.8,2.,2.5,3.,4.]
    for mass in masses:
        print(mass,trial(mass),flush=True)
    # Search only intervals already bracketed by unanimous opposite labels.
    for lo,hi in zip(masses,masses[1:]):
        a, b = trial(lo), trial(hi)
        if a[0]!=a[1] or b[0]!=b[1] or a[0]*b[0]!=-1:
            continue
        for _ in range(15):
            mid = (lo+hi)/2
            label = trial(mid)
            if label[0]*label[1]==-1:
                break
            if label==a:
                lo=mid
            elif label==b:
                hi=mid
            else:
                break
    witnesses = [(m,r["witness"]) for m,r in results.items() if r["witness"]]
    ans=dict(original_single_center_endpoints_in_resolved_future=original,
             assumptions="Two equal MW and M31 Plummer masses plus three external groups in both histories. Before today all source centers have fixed comoving positions, both host masses and external masses grow as a_ref. From today the resolved host offsets contract as exp(-H0*t/.5), external groups recede. These prescribed paths are illustrative. The force on the tracer is continuous at the join. The past carriers' change of velocity at the join limits a literal dynamical interpretation.",
             selection="Same target data-centered negative endpoint as the spherical witness, D=1.172 Mpc, vhel=-337.8 km/s. At each common mass, two missing transverse components are re-solved to match the observed direction in both histories. A coarse mass grid and bisection explore certified transitions.",
             samples=[dict(mass_1e12=float(m),labels=list(trial(m))) for m in sorted(results)],
             witnesses=[dict(mass_1e12=float(m),details=w) for m,w in witnesses])
    (DEST/"resolved_hosts.json").write_text(json.dumps(ans,indent=2,allow_nan=False)+"\n")
    print("fixed states",labels.tolist(),"witnesses",[m for m,_ in witnesses],flush=True)


if __name__=="__main__":
    main()
