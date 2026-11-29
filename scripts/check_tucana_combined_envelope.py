"""Check one radial force envelope covering both the extended NFW and finite-mass families."""
import json
import numpy as np
from scipy.optimize import brentq

from enclose_tucana_impulse import GUP, OUT, preliminary
from enclose_tucana_measurement_errors import boxes
from check_tucana_mass_envelopes import GEOMETRY,LIMIT,point_table,strongest_scalar,trial,witness
from tucana_extended_halo import NFW


def main():
    profile = NFW(3e12,.070,c=7.8)
    crossing = brentq(lambda r:profile.enclosed(r)-4e12,300,2000)
    table = np.maximum(GUP,point_table(4e12))
    scalar = {str(d):strongest_scalar(table,d) for d in (0.,5.,8.)}
    floor = scalar["0.0"]["excluded_kms"]
    premise = preliminary(float(floor),GEOMETRY,158.,table=table,transverse_limit=LIMIT)
    cases = [trial(table,k,floor) for k in (130,136,140,142,144)]
    nominal = max([floor]+[v["budget_kms"] for v in cases if v["excluded"]])
    fractions,cells = boxes()
    err = {str(d):[strongest_scalar(table,d,geom)["excluded_kms"] for geom,_ in cells] for d in (0.,5.,8.)}
    error_vector = []
    for idx,(geom,distance) in enumerate(cells):
        fl = err["0.0"][idx]
        pc = preliminary(float(fl),geom,max(fl,60),table=table,transverse_limit=LIMIT)
        error_vector.append(dict(distance_kpc=distance,premise=pc,report=trial(table,60,fl,geom)))
    examples = {str(d):witness(4e12,d,scalar[str(d)]["excluded_kms"],extended=True) for d in (0.,5.,8.)}
    feasible = json.loads((OUT/"transfer.json").read_text())["smooth_witness"]
    if nominal >= feasible["total_kms"]:
        raise ArithmeticError("Contradiction with an included NFW member")
    answer = dict(envelope="pointwise max(G*4e12/r^2, original extended 3e12-M200 NFW g(r))",
                  transition_radius_kpc=crossing,scalar=scalar,premise=premise,nominal_cases=cases,
                  nominal_excluded_kms=nominal,feasible_member="original NFW",feasible=feasible,
                  measurement_coverage_lower=float(fractions.lower()),error_cells=err,
                  threshold_60_all_errors_excluded=all(c["report"]["excluded"] for c in error_vector),
                  vector_error_cells=error_vector,envelope_witnesses=examples,
                  error_propagated_scalar_floors_kms={k:min(v) for k,v in err.items()})
    (OUT/"joint_mass_envelope.json").write_text(json.dumps(answer,indent=2,allow_nan=False)+"\n")
    print(crossing,nominal,{k:v["excluded_kms"] for k,v in scalar.items()},answer["error_propagated_scalar_floors_kms"])


if __name__ == "__main__":
    main()
