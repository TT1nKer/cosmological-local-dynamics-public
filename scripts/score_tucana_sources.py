"""Score the prospective source ranking and compare the force sum to halo velocities."""
import json
import numpy as np
from check_tucana_particles import OUT,velocity_impulse
from passage_forcing import KPC_OVER_KMS_GYR as UNIT

TESTS=np.array([[1,0,0],[1,1,0],[1,-1,0],[1,0,1],[1,0,-1]],float)


def position_clock(tracks,i,axis,width):
    good=~tracks[f"phantom_{i}"]
    t=tracks["clock"][tracks[f"snap_{i}"][good],4]
    r=tracks[f"r_{i}"][good].astype(float)
    times=np.r_[t[t<11.],11.]
    radius=np.interp(times,t,np.linalg.norm(r,axis=1))
    proj=r@axis
    b=[]
    for s in times:
        # A one-sided fit at the present uses at least the same total span.
        left=max(0,s-width)
        idx=(t>=left)&(t<=left+2*width)
        if idx.sum()<5:raise ValueError("Insufficient precise snapshots")
        coeff=np.polynomial.polynomial.polyfit(t[idx]-s,proj[idx],2)
        b.append(-UNIT*coeff[1])
    return float(velocity_impulse(radius,np.array(b))),b[0]


def main():
    summaries=[];allrows=[];mass_checks=[]
    for pair in ("RomeoJuliet","RomulusRemus","ThelmaLouise"):
        dest=OUT if pair=="RomeoJuliet" else OUT/pair
        data=json.loads((dest/"particle_forces.json").read_text())
        geo=json.loads((dest/"fire_geometry.json").read_text())
        info={v["i"]:v for v in geo["tracks"]}
        base=OUT.parent/"tucana_forcing"
        source=base if pair=="RomeoJuliet" else base/pair
        tracks=np.load(source/"fire_tracks.npz")
        epochs=geo["snapshots"]
        h,om=geo["hubble"],geo["omega_m"]
        rho=3*h*h*om/(8*np.pi*4.30091e-6)
        box=epochs[0]["box_kpc"]
        estimated=np.array([e["estimated_fullbox_msun"] for e in data["epochs"]])/(box**3*rho)
        mass_checks.append(dict(pair=pair,rows=sum(e["particle_rows"] for e in data["epochs"]),
             full_box_mass_ratio_range=[float(min(estimated)),float(max(estimated))],max_fd_error=max(e["force_fd_error"] for e in data["epochs"])))
        rows=[]
        for r in data["integrals"]:
            i=r["i"];tr=info[i];include=tr["analogue"] and r["base"]["exterior_gyr"]>=1.
            def margins(cadence,config=0):
                record=r[cadence]
                m=np.array(record["signed_kms"][config])
                c=np.array(record["source_sampling_covariance"][config])
                return TESTS@m,np.sqrt(np.maximum(0,np.diag(TESTS@c@TESTS.T)))
            m,err=margins("base")
            mh,_=margins("half_epochs")
            variants=[bool(min(margins("base",k)[0])>0) for k in range(4)]
            snapshots=[next((o for o in s["objects"] if o["i"]==i),None) for s in epochs]
            if any(s is None for s in snapshots):raise ArithmeticError("Missing velocity reference")
            vr=np.array([s["B_at_snap_kms"] for s in snapshots])
            radii=np.array([np.linalg.norm(s["r"]) for s in snapshots])
            vchange=velocity_impulse(radii,vr)
            kin=[position_clock(tracks,i,tr["axis"],window) for window in (.15,.3)]
            val=r["base"]["total_physical_kms"][0];se=r["base"]["total_physical_se_kms"][0]
            rows.append(dict(pair=pair,i=i,root=tr["root"],eligible=bool(include),point_pass=bool(min(m)>0),
                             all_margins_above_one_sampling_se=bool(min(m-err)>0),half_cadence_pass=bool(min(mh)>0),
                             all_aperture_softening_pass=all(variants),B_kms=tr["B_kms"],
                             exterior_gyr=r["base"]["exterior_gyr"],signed_source_kms=r["base"]["signed_kms"][0],
                             source_se_kms=r["base"]["source_sampling_se_kms"][0],monopole_companion_kms=r["base"]["companion_monopole_kms"],
                             catalog_half_gyr_impulse_kms=vchange,particle_physical_kms=val,particle_physical_se_kms=se,
                             position_based_impulse_kms=[v[0] for v in kin],present_position_derivative_B_kms=[v[1] for v in kin],
                             physical_with_self_shell_kms=r["base"]["including_self_outer_shell_kms"],
                             physical_with_self_shell_se_kms=r["base"]["shell_total_se_kms"],
                             closure_error_kms=float(val-vchange)))
        eligible=[r for r in rows if r["eligible"]]
        summaries.append(dict(pair=pair,eligible=len(eligible),point_pass=sum(r["point_pass"] for r in eligible),
                              one_sampling_se_pass=sum(r["all_margins_above_one_sampling_se"] for r in eligible),
                              half_cadence_pass=sum(r["half_cadence_pass"] for r in eligible)))
        allrows+=rows
    held=[r for r in allrows if r["pair"]!="RomeoJuliet" and r["eligible"]]
    passes=sum(r["point_pass"] for r in held)
    result=dict(registered_commit="f7ef824",heldout_eligible=len(held),heldout_passing=passes,
                condition_met=(passes*4>=3*len(held)) if len(held)>=4 else None,pairs=summaries,mass_checks=mass_checks,tracks=allrows)
    (OUT/"source_score.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(summaries,result["condition_met"])


if __name__=="__main__":
    main()
