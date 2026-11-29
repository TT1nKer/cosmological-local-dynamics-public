"""Score the archived proper-motion prediction in a new scrambled Sobol design."""
import json
import numpy as np
from check_dwarf_clocks import OUT,MEASUREMENTS,ages,integrate_entries
from tucana_moving_hosts import phases,potential,quasi_normals


def main():
    spec=json.loads((OUT/"pm_prediction.json").read_text())["holdout"]
    data=json.loads((MEASUREMENTS/"measurements.json").read_text())
    mean,err=data["galaxies"]["Tucana"]["pm_north_masyr"]
    z=quasi_normals(spec["sobol_power"],11,spec["seed"])
    mu=mean+err*z[:,2]
    masses,cores=potential(*spec["MW_M31_1e12_msun"],True)
    out=[]
    for pm in (spec["M31_PM"],"supergiants2025"):
        x,v=phases(data,z,"HST",pm,True)
        all_old=[]
        for ids in np.array_split(np.arange(len(z)),12):
            t,_,_=integrate_entries(x[:,ids],v[:,ids],masses,cores,0.,1760)
            all_old.extend(t[0].max(axis=0)>=ages("Tucana")[1])
        old=np.array(all_old);n=int(old.sum());below=int((mu[old]<-.036).sum())
        out.append(dict(pm=pm,n=len(z),crossings_old_enough=n,below_pm_threshold=below,all_draws_below=int((mu<-.036).sum()),
                        fraction=below/n if n else None,prediction_pass=(bool(n>=12 and below>=.8*n) if pm==spec["M31_PM"] else None)))
    (OUT/"pm_score.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()
