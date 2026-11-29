"""Turn a bounded differential field into a necessary approach distance for one perturber."""
import json

import numpy as np
from check_tucana_mass_envelopes import (A,G,H,GEOMETRY,OUT,advance,coarse_tube,cutoff_scale,down,
                                        gupper,hi,lo,point_table,time_grid,up)
from enclose_tucana_measurement_errors import boxes


def max_pair_force(mass,d_min):
    """Upper total differential acceleration, in (km/s)^2/kpc, before first entry."""
    d = A(int(d_min))
    other = max(d,A(300)-d)
    return G*A(str(mass))*(1/d**2+1/other**2)


def trajectory_floor(table,caps,delay,recent,geometry=GEOMETRY):
    x0,_,v0 = geometry
    x = np.full(len(caps),lo(x0))
    p = np.full(len(caps),lo(v0+H*x0-A(str(recent))))
    nearest = np.full(len(caps),np.inf)
    a_cut = hi(cutoff_scale(delay))
    for al,au,a3,dl,du,dl2,du2 in time_grid(3000):
        # Include the entire intersected cell to favour the perturber.
        extra = caps if al<=a_cut else 0.
        cap = up(a3*up(table[0]+extra))
        tube = coarse_tube((x,x),(p,p),cap,du,al,au)
        nearest = np.minimum(nearest,tube[0])
        f = -up(a3*up(gupper(tube[0],table)+extra))
        x = advance(advance((x,x),(p,p),dl,du),(f,f),dl2,du2)[0]
        p = advance((p,p),(f,f),dl,du)[0]
    return nearest


def smallest_excluded(distances,radii):
    assert np.all(np.diff(radii)>=-1e-6)
    safe = np.flatnonzero(radii>300)
    if not len(safe):
        return None
    i = safe[0]
    return dict(approach_strictly_within_kpc=int(distances[i]),plane_radius_lower_kpc=float(radii[i]))


def main():
    table = point_table(4e12)
    distances = np.arange(10,701)
    _,regions = boxes()
    rows = []
    for mass in (1e11,3e11,5e11):
        caps = np.array([hi(max_pair_force(mass,d)) for d in distances])
        for delay,recent in ((0.,0.),(8.,0.),(8.,25.),(8.,50.)):
            nominal = smallest_excluded(distances,trajectory_floor(table,caps,delay,recent))
            errors = None
            if mass==3e11 and (delay,recent) in ((8.,0.),(8.,50.)):
                cells = [smallest_excluded(distances,trajectory_floor(table,caps,delay,recent,geom)) for geom,_ in regions]
                errors = max(d["approach_strictly_within_kpc"] for d in cells) if all(d is not None for d in cells) else None
            rows.append(dict(perturber_ceiling_msun=mass,old_force_starts_gyr=delay,recent_budget_kms=recent,
                             nominal=nominal,simultaneous_max_distance_kpc=errors))
    (OUT/"perturber_distance.json").write_text(json.dumps(dict(host_ceiling_msun=4e12,deadline_gyr=11,
        aperture_kpc=300,models=rows),indent=2,allow_nan=False)+"\n")
    print([(r["perturber_ceiling_msun"],r["recent_budget_kms"],r["old_force_starts_gyr"],r["nominal"],r["simultaneous_max_distance_kpc"]) for r in rows])


if __name__=="__main__":
    main()
