"""Reconstruct the past and future in the same uncertain potential and average using the data."""
import json

import numpy as np
from scipy.special import logsumexp

from condition_escape_edge_histories import field
from escape_edge_future import Future
from screen_escape_edge import DEST, HISTORIES, Posterior, inputs, probabilities, random_points, read


def main():
    nominal, catalog, _, pm = inputs()
    updates = read("edge_updates.json")["targets"]
    rows = []
    for row in catalog:
        if row["name"] in updates:
            measurement = updates[row["name"]]
            d = measurement["distances"][0]
            row = dict(row, distance_mpc=d["distance_mpc"],distance_error_mpc=d["distance_error_mpc"],
                       vhel_kms=measurement["vhel_kms"],vhel_error_kms=measurement["vhel_error_kms"])
        rows.append(row)
    cases = []
    for mass,multiplier in [(2.,1.),(1.,1.),(4.,1.),(2.,.5),(2.,1.5)]:
        mod = nominal if mass==2 and multiplier==1 else field(mass*1e12,multiplier)
        center = np.asarray(mod["barycenter_mpc"])
        future = Future(center,mass,multiplier)
        logz = {k:0. for k in HISTORIES}
        tail_log_z = {k:0. for k in HISTORIES}
        result = {}
        for i,(cold,row) in enumerate(zip(mod["rows"],rows,strict=True)):
            name = row["name"]
            assert name==cold["name"]
            post = Posterior(row,cold,pm.get(name),np.array(mod["observer_velocity_kms"]),32.4125)
            for k in HISTORIES:
                logz[k] += post.log_evidence[k]
                tail_log_z[k] -= np.log1p(-post.tail[k])
            draw_power = 11 if name in updates else 8
            x,v,w=post.draw(random_points(draw_power,903781+i),center)
            labels,_=future.classify(x,v,step=.004)
            result[name]=dict(P=probabilities(labels,w),
                              conditional_tv_upper=post.tv("-0.003","0.003")["full_upper"])
        cases.append(dict(mass_1e12=mass,neighbor_multiplier=multiplier,logz=logz,
                          log_upper_evidence_correction=tail_log_z,rows=result))
        print(mass,multiplier,flush=True)
    mass_weights = {}
    for k in HISTORIES:
        ell=np.array([c["logz"][k] for c in cases])
        mass_weights[k]=np.exp(ell-logsumexp(ell))
    low,high=HISTORIES[0],HISTORIES[2]
    wa,wb=mass_weights[low],mass_weights[high]
    # In any positive tail extension, each case evidence increases by a factor
    # at most exp(sum(-log(1-p_tail_i))). Moving from in-window evidence to full
    # evidence can change the normalized model weights by at most this relative gain.
    inflation = {k:float(sum(w*np.expm1(c["log_upper_evidence_correction"][k])
                     for w,c in zip(mass_weights[k],cases))) for k in HISTORIES}
    weight_tv=.5*abs(wa-wb).sum()
    combined={}
    for row in rows:
        name=row["name"]
        P={k:{label:sum(w*c["rows"][name]["P"][k][label] for w,c in zip(mass_weights[k],cases))
              for label in ("retained","escaped","undecided")} for k in HISTORIES}
        tv=weight_tv+sum(w*c["rows"][name]["conditional_tv_upper"] for w,c in zip(np.minimum(wa,wb),cases))
        combined[name]=dict(P=P, full_tv_upper=float(min(1.,tv+inflation[low]+inflation[high])))
    output = dict(method="Five equally weighted discrete potential choices. Each has identical source masses in its own past and future at today's join. Independently marginalize distance and 3D velocity per object using the published solar-frame fit, all available PMs and latest short-distance choices for the two edge objects. Infer shared model weights from all 32 likelihoods, including their normalizations; within each case use conditional per-object fate probabilities without multiplying the data a second time. All-sky likelihood assumes independent tracer residuals; this explicit discrete prior does not bound other potentials. Integrations of different histories weight identical future samples inside a case. Tail allowance bounds omitted distance support in model weights and per-object TV.",
                  cases=cases,mass_weights={k:v.tolist() for k,v in mass_weights.items()},
                  potential_weight_tv=float(weight_tv),evidence_tail_gain_upper=inflation,rows=combined)
    (DEST/"mass_mixture.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
