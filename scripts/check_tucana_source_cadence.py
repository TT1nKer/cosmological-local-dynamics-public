"""Evaluate supplemental midpoints without changing the registered force-ranking score."""
import json
import numpy as np
from check_tucana_particles import OUT,shell_weights
from score_tucana_sources import TESTS


def main():
    original=json.loads((OUT/"source_score.json").read_text())
    rows=[];new_rows=0
    contrast=np.array([-1.,0.,1.])
    for pair in ("RomulusRemus","ThelmaLouise"):
        dest=OUT/pair
        old=json.loads((dest/"particle_forces.json").read_text())
        dense=json.loads((dest/"particle_forces_half_gyr.json").read_text())
        if dense["epochs"][::2]!=old["epochs"]:raise ArithmeticError("Changed original measurements")
        new_rows+=sum(e["particle_rows"] for e in dense["epochs"][1::2])
        t=np.array([e["lookback_gyr"] for e in dense["epochs"]]);even=np.arange(0,len(t),2)
        candidates=[r for r in original["tracks"] if r["pair"]==pair and r["eligible"]]
        for candidate in candidates:
            i=candidate["i"]
            epoch=[next(v for v in e["objects"] if v["i"]==i) for e in dense["epochs"]]
            r=np.array([v["r_kpc"] for v in epoch]);w=shell_weights(t,r);previous_w=np.zeros(len(t));previous_w[even]=shell_weights(t[even],r[even])
            old_int=next(q["base"] for q in old["integrals"] if q["i"]==i)
            new_int=next(q["base"] for q in dense["integrals"] if q["i"]==i)
            cov=np.array([v["cov"] for v in epoch])
            es=np.einsum("a,ikab,b->ik",contrast,cov,contrast)
            checks=[]
            for k,(rad,soft) in enumerate(old["settings_radius_softening_kpc"]):
                med=np.array(new_int["signed_kms"][k]);error=np.array(new_int["source_sampling_se_kms"][k])
                d=med@contrast;old_d=np.array(old_int["signed_kms"][k])@contrast
                se=float(np.sqrt((w*w)@es[:,k]))
                change_se=float(np.sqrt(((w-previous_w)**2)@es[:,k]))
                checks.append(dict(aperture_mpc=rad/1000,softening_kpc=soft,signed_kms=med.tolist(),source_se_kms=error.tolist(),
                         outside_minus_companion_kms=d,contrast_se_kms=se,contrast_above_two_se=bool(d>2*se),
                         change_from_original_contrast_kms=d-old_d,change_sampling_se_kms=change_se,
                         companion_ranks_first=bool(min(TESTS@med)>0)))
            rows.append(dict(pair=pair,i=i,exterior_gyr=new_int["exterior_gyr"],settings=checks,
                catalog_change_kms=new_int["catalog_velocity_change_kms"],physical_force_kms=new_int["total_physical_kms"][0],
                physical_force_se_kms=new_int["total_physical_se_kms"][0]))
    tl=[r for r in rows if r["pair"]=="ThelmaLouise"]
    if len(tl)!=1:raise ValueError("Expected registered target")
    result=dict(protocol_commit="92fb0d3",original_passing=original["heldout_passing"],original_eligible=original["heldout_eligible"],
                new_particle_rows=new_rows,full_grid_passing=sum(r["settings"][0]["companion_ranks_first"] for r in rows),
                thelma_outside_beats_companion_by_two_se_at_all_settings=all(c["contrast_above_two_se"] for c in tl[0]["settings"]),
                measurements=rows)
    (OUT/"cadence_score.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result["full_grid_passing"],result["thelma_outside_beats_companion_by_two_se_at_all_settings"])


if __name__=="__main__":
    main()
