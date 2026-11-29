"""Isolate the role of elapsed travel time by switching off the cosmological acceleration."""
import json
import numpy as np
from scipy.integrate import quad

from check_tucana_mass_envelopes import (A,B,BG,GEOMETRY,GRID,H,LIMIT,OUT,UNIT,X,Y,hi,lo,point_table,
                                        run,static_times,strongest_scalar,witness)


def no_host_exact(delay,static):
    """With a free transverse speed the projected endpoint inequality is attainable."""
    T = 11./UNIT
    s = delay/UNIT
    x,b = float(X.mid()),float(B.mid())
    if static:
        return (x-300.+b*T)/(T-s)
    a = BG.at(T)[0]
    a_cut = BG.at(s)[0]
    time_integral = lambda end:quad(lambda t:1/BG.at(t)[0]**2,0,end,epsabs=2e-12)[0]
    lam,early = time_integral(T),time_integral(s)
    return (x+(b+float(H)*x)*lam-300./a)/(a_cut*(lam-early))


def main():
    table = point_table(4e12)
    scalar = {str(d):strongest_scalar(table,d,static=True) for d in (0.,5.,8.)}
    floor = scalar["0.0"]["excluded_kms"]
    examples = {str(d):witness(4e12,d,scalar[str(d)]["excluded_kms"],static=True) for d in (0.,5.,8.)}
    cap = int(np.ceil(examples["0.0"]["total_kms"]))
    g = A(float(table[0]))
    # At s<=1 in kpc/(km/s), even spending the full tested budget immediately,
    # the lower x is X+min(0,B-J)-g/2. For a later hit, a bounded transverse
    # displacement bounds the recentered speed by (Y+b)/1 + J/2 + g*T/2.
    early = X+min(A(0),B-cap)-g/2
    tail = Y+300+A(cap)/2+g*11/(2*A(".97779222168"))
    assert early>300 and tail<LIMIT
    cases = []
    for j in range(floor+4,cap+1,4):
        report = run(float(j),GRID,float(floor),GEOMETRY,table=table,transverse_limit=LIMIT,
                     time_cells=static_times,initial_hubble=A(0))
        cases.append(report)
        if not report["excluded"]:
            break
    low = max([floor]+[r["budget_kms"] for r in cases if r["excluded"]])
    zeros = {str(d):dict(static=no_host_exact(d,True),lcdm=no_host_exact(d,False)) for d in (0.,5.,8.)}
    data = dict(ceiling_trillion=4,aperture_kpc=300,horizon_gyr=11,static_scalar=scalar,
                static_nominal_vector_floor_kms=low,static_grid=cases,static_examples=examples,
                static_early_x_lower_kpc=lo(early),static_transverse_tail_limit_kms=hi(tail),
                zero_host_exact_minimum_kms=zeros)
    (OUT/"static_timing_control.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print(low,[(k,v["excluded_kms"],examples[k]["total_kms"]) for k,v in scalar.items()],zeros)


if __name__=="__main__":
    main()
