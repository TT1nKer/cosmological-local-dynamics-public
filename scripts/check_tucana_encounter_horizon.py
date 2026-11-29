"""Vary the assumed encounter deadline while keeping the eight-Gyr quiet interval fixed."""
import json
import numpy as np
from check_tucana_mass_envelopes import OUT,scalar_budgets,strongest_scalar,point_table,witness,cutoff_scale,lo,hi
from enclose_tucana_measurement_errors import boxes


def main():
    table = point_table(4e12)
    _,regions = boxes()
    data = []
    for age in (10.,11.,12.,13.):
        bound = strongest_scalar(table,8.,horizon_gyr=age)
        example = witness(4e12,8.,bound["excluded_kms"],horizon_gyr=age)
        # A 1 km/s grid in each cell up to the nominal delay bound is sufficient.
        grid = np.arange(bound["excluded_kms"]+1,dtype=float)
        error = []
        for geom,_ in regions:
            rad = scalar_budgets(table,grid,8.,geom,horizon_gyr=age)
            assert np.all(np.diff(rad)<=1e-6)
            ix = np.flatnonzero(rad>300.)
            error.append(int(grid[ix[-1]]) if len(ix) else None)
        data.append(dict(horizon_gyr=age,earliest_scale_factor=[lo(cutoff_scale(age)),hi(cutoff_scale(age))],
                         nominal=bound,witness=example,error_floors_kms_by_distance_cell=error,
                         simultaneous_floor_kms=min(error) if all(e is not None for e in error) else None))
        print(age,bound["excluded_kms"],example["total_kms"],data[-1]["simultaneous_floor_kms"],flush=True)
    (OUT/"horizon_sensitivity.json").write_text(json.dumps(dict(quiet_recent_gyr=8.,ceiling_trillion=4,
                      scenarios=data),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
