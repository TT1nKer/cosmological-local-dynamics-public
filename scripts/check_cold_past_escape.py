"""Test past-history fate changes on the cold shared-launch branch at 32 catalog positions."""
import json

import numpy as np

from check_group_flow_3d import H0, integrate, sources, time_grid
from condition_escape_edge_histories import APEX, DEST, shoot
from escape_edge_future import Future
from fit_observed_group_flow import observations, sky_unit
from group_flow_orbits import G

FATE = {-1:"retained", 0:"undecided", 1:"escaped"}
HORIZON = 25.  # H0 times future elapsed time, including the late separatrix searches.


def seed(target, center, mass):
    clock = time_grid(-.003,64)
    src = sources(center,mass,0.)
    radii = np.linalg.norm(target,axis=1)
    scale = (G*mass/H0**2)**(1/3)
    trials = np.zeros((501,3))
    trials[:,0] = np.linspace(.25*scale,radii.max()+4.*scale,len(trials))
    ends,_,_,sep = integrate(trials,src,clock)
    ordered = np.logical_and.accumulate(((ends[:,0]>.12)&(sep[:,0]>.12))[::-1])[::-1]
    x = ends[ordered,0]
    if min(x)>min(radii) or max(x)<max(radii) or np.any(np.diff(x)<=0):
        raise ArithmeticError("Initial comoving radius outside ordered cold branch")
    guess = target*(np.interp(radii,x,trials[ordered,0])/radii)[:,None]
    for beta in (0.,.25,.5,.75,1.):
        guess,_,_ = shoot(target,guess,sources(center,mass,beta),clock)
    return guess


def past(target, center, mass, guess, steps):
    src = sources(center,mass,1.)
    clocks = [time_grid(d,steps) for d in (-.003,.003)]
    q0,_,audit=shoot(target,guess,src,clocks[0])
    runs=[]
    for clock in clocks:
        q,p,jac,near = integrate(q0,src,clock)
        if np.min(np.linalg.det(jac))<=0 or np.min(near)<=.12:
            raise ArithmeticError("Unresolved cold solution")
        runs.append((q,H0*(q+p)))
    return q0,runs,audit


def run(rows,center,mass):
    n=sky_unit([r["l_deg"] for r in rows],[r["b_deg"] for r in rows])
    d=np.array([r["distance_mpc"] for r in rows])
    target=d[:,None]*n-center
    s=seed(target,center,mass)
    launch,coarse,_=past(target,center,mass,s,128)
    launch,runs,check=past(target,center,mass,launch,256)
    future=Future(center,mass=mass/1e12)
    output=[]
    for i,(q,v) in enumerate(runs):
        geom=q+center
        dist=np.linalg.norm(geom,axis=1)
        sight=geom/dist[:,None]
        theta=np.rad2deg(np.arctan2(np.linalg.norm(np.cross(n,sight),axis=1),np.sum(n*sight,axis=1)))*3600
        vr=np.sum((v-APEX)*sight,axis=1)
        fate,t=future.classify(q,v,step=.002,duration=HORIZON)
        fine,_=future.classify(q,v,step=.001,duration=HORIZON)
        if not np.array_equal(fate,fine):
            raise ArithmeticError("Future labels changed on timestep refinement")
        output.append([dict(position_mpc=pos.tolist(),velocity_group_kms=vel.tolist(),
                            sky_offset_arcsec=offset,distance_offset_mpc=dd-d[j],
                            predicted_heliocentric_vlos_kms=y,
                            vlos_residual_kms=y-r["vhel_kms"],
                            vlos_residual_spectroscopic_sigma=(y-r["vhel_kms"])/r["vhel_error_kms"],
                            fate=FATE[lbl],witness_time_H0=tval)
                       for j,(pos,vel,offset,dd,y,r,lbl,tval) in enumerate(zip(q,v,theta,dist,vr,rows,fate,t,strict=True))])
    records=[dict(name=r["name"],distance_mpc=r["distance_mpc"],observed_vhel_kms=r["vhel_kms"],
                  vhel_error_kms=r["vhel_error_kms"],cold_launch_q_mpc=q.tolist(),minus=m,plus=p)
             for r,q,m,p in zip(rows,launch,*output,strict=True)]
    return dict(mass_1e12=mass/1e12,rows=records,
                counts={sign:{f:sum(row[sign]["fate"]==f for row in records) for f in FATE.values()} for sign in ("minus","plus")},
                opposite=[row["name"] for row in records if {row["minus"]["fate"],row["plus"]["fate"]}=={"retained","escaped"}],
                refinement=dict(max_velocity_difference_kms=max(np.linalg.norm(x[1]-y[1],axis=1).max() for x,y in zip(coarse,runs,strict=True)),
                                max_position_difference_mpc=max(np.linalg.norm(x[0]-y[0],axis=1).max() for x,y in zip(coarse,runs,strict=True)),
                                future_label_changes=0),negative_history_shoot=check)


def main():
    rows,m31=observations()
    center=.5*m31["distance_mpc"]*sky_unit(m31["l_deg"],m31["b_deg"])
    updates=json.loads((DEST/"edge_updates.json").read_text())["targets"]
    for i,r in enumerate(rows):
        if r["name"] in updates:
            up=updates[r["name"]]
            rows[i]=dict(r,distance_mpc=up["distances"][0]["distance_mpc"],
                         vhel_kms=up["vhel_kms"],vhel_error_kms=up["vhel_error_kms"])
    results=[run(rows,center,mass*1e12) for mass in (2.,1.3644)]
    result=dict(method="For every observed nominal sightline, set a_ref=.1 comoving P=0 and shoot its initial comoving position so the negative registered expansion pulse ends exactly at the measured present position. Reuse that identical initial position and zero momentum for the positive pulse. Both past integrations include full differential forces of IC 342, Cen A and M81, and all excess masses grow with a_ref. Pass the two full (position, velocity) endpoints into the same future classifier (fixed softened host mass, receding neighbors, shared LCDM future), at the same mass as the past. Lower mass selected from the separate post-hoc And XVIII common-launch experiment. No velocity was used to tune this cold solution. Labels are numerical evaluations of sufficient future bounds.",
                inputs=["results/group_flow/galaxies.json","results/escape_edge/edge_updates.json"],
                scope="32 nominal directions with HIZSS collapsed. And XVIII and Aquarius (DDO 210) use the short targeted measurement where indicated in edge_updates. Radial velocities refer to the measured heliocentric line of sight in each model; sigma residuals use instrument error only, omitting intrinsic scatter. Sightline offsets refer to the same rounded catalog direction in each case. This finite selection is not exhaustive over distances, angular coordinates, mass models or initial states.",
                updated_distances={n:o["distances"][0]["source"] for n,o in updates.items()},
                observer_motion_galactic_kms=APEX.tolist(),horizon_H0=HORIZON,result=results)
    (DEST/"cold_past.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for r in results:
        print(r["mass_1e12"],r["counts"],r["opposite"],r["refinement"])
        for row in r["rows"]:
            if row["name"] in updates:
                print(row["name"],[(row[k]["fate"],row[k]["sky_offset_arcsec"],row[k]["vlos_residual_kms"]) for k in ("minus","plus")])


if __name__=="__main__":
    main()
