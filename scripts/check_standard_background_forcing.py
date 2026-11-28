"""Test Tucana's nominal floor in two conventional flat matter–Lambda backgrounds."""
import json

from measure_passage_forcing import measurement_quantiles
from passage_forcing import (KPC_OVER_KMS_GYR,MEASUREMENTS,OUT,FlatLCDM,Halo,boundary_table,budget,
                             obs_values,observation)


def main():
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    t,h=data["galaxies"]["Tucana"],data["M31"]
    x,w=observation(t,h,obs_values(t,h)[0])
    halo=Halo("nfw")
    rows=[]
    for h0,om in ((.070,.30),(.0674,.315)):
        sky=FlatLCDM(h0,om)
        for years in (6.,11.,13.):
            T=years/KPC_OVER_KMS_GYR
            costs={str(d):budget(x,w,d/KPC_OVER_KMS_GYR,T,300.,halo,sky) for d in (0.,2.,4.)}
            curve=boundary_table(0.,T,300.,halo,sky,launches=8001)
            quant=measurement_quantiles(t,h,curve,300.,0.)
            rows.append(dict(H0_kms_Mpc=h0*1000,omega_m=om,deadline_gyr=years,quiet_recent_interval_kms=costs,
                             independent_p05_kms=quant["p05"],central_shooting_table_error_kms=abs(w-curve(x)-costs["0.0"])))
            if years==11:
                print(rows[-1],flush=True)
    (OUT/"standard_backgrounds.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
