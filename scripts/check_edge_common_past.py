"""A shared-past counterfactual at the observed escape boundary of Andromeda XVIII."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from check_group_flow_3d import NEIGHBORS, los
from escape_edge_future import Future, H0
from group_flow_orbits import G, background, cosmic_time

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT/"results/escape_edge"
START, END, TODAY = cosmic_time(np.array([.3,.9,1.]))
NAME = "Andromeda XVIII"


def past(source_xyz, mu, soft, y0, delta, reverse=False, refine=False, extend_early=False):
    """P=a² dq/d(H0*t); masses grow as a_ref, lengths of Plummer cores are comoving."""
    common = np.sum(mu[1:,None]*source_xyz[1:] /
                    (np.sum(source_xyz[1:]**2,axis=1)+soft[1:]**2)[:,None]**1.5,axis=0)
    def rhs(t,y):
        ref,a = background(t,delta)
        dr = source_xyz-y[:3]
        accel = np.sum(mu[:,None]*dr/(np.sum(dr*dr,axis=1)+soft**2)[:,None]**1.5,axis=0)-common
        return np.r_[y[3:]/a**2,ref/a*accel]
    times = (TODAY,END,START) if reverse else (START,END,TODAY)
    if extend_early:
        times = (START,float(cosmic_time(.1)))
    closest = np.full(len(mu),np.inf)
    y = y0
    for begin,stop in zip(times,times[1:]):
        sol = solve_ivp(rhs,(begin,stop),y,method="DOP853",rtol=3e-12 if refine else 3e-10,
                        atol=2e-13 if refine else 2e-11,max_step=.006 if refine else .014,
                        dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        t = np.linspace(begin, stop, 201)
        _, a = background(t,delta)
        pos = sol.sol(t)[:3].T
        sep = a[:,None]*np.linalg.norm(pos[:,None,:]-source_xyz,axis=2)
        closest = np.minimum(closest,sep.min(axis=0))
        y = sol.y[:,-1]
    return y,closest


def precise_basis():
    from read_escape_edge_astrometry import equatorial_basis_galactic
    n,east,north = equatorial_basis_galactic(15*(2/60+14.5/3600),45+5/60+20/3600)
    n /= np.linalg.norm(n)
    east -= n*(n@east)
    east /= np.linalg.norm(east)
    return n,east,np.cross(n,east)


def data():
    update = json.loads((DEST/"edge_updates.json").read_text())["targets"][NAME]
    history = json.loads((DEST/"history_field.json").read_text())
    field = next(r for r in history["rows"] if r["name"]==NAME)
    observer,center = np.array(history["observer_velocity_kms"]),np.array(history["barycenter_mpc"])
    n,_,_ = precise_basis()
    east = los(np.rad2deg(np.arctan2(n[1],n[0]))+90,0.)
    north = np.cross(n,east)
    d = update["distances"][0]["distance_mpc"]
    v = CubicSpline(field["distance_mpc"],np.array(field["velocity_kms"]["-0.003"]),axis=0)(d)
    v += n*(update["vhel_kms"]+observer@n - v@n)
    return update, observer, center, n, east, north, d, v


def solve_matched_sky(future, center, observer, update, distance_grid=None, distance_reference=None, offsets=(-1.,0.,1.), resolved_past=False):
    """Shoot two unmeasured velocity components to put the alternate on the same sightline."""
    n,east,north = precise_basis()
    basis = np.array([east,north])
    # Galactic coordinates of the full published center from McConnachie et al.
    # The held-fixed group model and observer velocity remain as in the main fit.
    dbase = np.arange(1.100,1.531,.002) if distance_grid is None else distance_grid
    d = np.tile(dbase,len(offsets))
    vlo = update["vhel_kms"]+np.repeat(offsets,len(dbase))*update["vhel_error_kms"]
    x = d[:,None]*n-center
    v0 = (vlo+observer@n)[:,None]*n
    xyz = np.vstack([np.zeros(3),future.sources[:,:3]])
    mu = np.r_[future.mu,future.sources[:,3]]
    ss = np.r_[future.core,np.full(len(future.sources),future.external_core)]
    if resolved_past:
        # A zero-mass origin keeps the same convention for the acceleration
        # subtraction in past(). The two equal masses at +/-center cancel there.
        xyz = np.vstack([np.zeros(3),-center,center,future.sources[:,:3]])
        mu = np.r_[0.,future.mu/2,future.mu/2,future.sources[:,3]]
        ss = np.r_[np.repeat(future.core,3),np.full(len(future.sources),future.external_core)]
    common = np.sum(mu[1:,None]*xyz[1:]/(np.sum(xyz[1:]**2,axis=1)+ss[1:]**2)[:,None]**1.5,axis=0)
    clock = np.r_[np.linspace(START,END,121),np.linspace(END,TODAY,25)[1:]]
    def advance(q,p,delta,back):
        ts = clock[::-1] if back else clock
        nt = np.array([ts[:-1],(ts[1:]+ts[:-1])/2,ts[1:]])
        ref,a = background(nt,delta)
        drift,kick = 1/a**2,ref/a
        def acc(q):
            f = np.zeros_like(q)-common
            for src,ms,eps in zip(xyz,mu,ss):
                dif = src-q
                f += ms*dif/(np.einsum("ij,ij->i",dif,dif)+eps**2)[:,None]**1.5
            return f
        for j,h in enumerate(np.diff(ts)):
            k0,km,k1=kick[:,j]
            g0,gm,g1=drift[:,j]
            a0=k0*acc(q)
            w0=g0*p
            a1=km*acc(q+.5*h*w0)
            w1=gm*(p+.5*h*a0)
            a2=km*acc(q+.5*h*w1)
            w2=gm*(p+.5*h*a1)
            a3=k1*acc(q+h*w2)
            w3=g1*(p+h*a2)
            q=q+h*(w0+2*w1+2*w2+w3)/6
            p=p+h*(a0+2*a1+2*a2+a3)/6
        return q,p
    def propagate(x,v):
        q,p=advance(x,v/H0-x,-.003,True)
        q,p=advance(q,p,.003,False)
        return q,H0*(q+p)
    u=np.zeros((len(x),2))
    # Solve all distances and radial-velocity choices together using finite-
    # difference Jacobians. Reject unresolved pointings below.
    for _ in range(7):
        base=v0+u@basis
        h=.05
        q,_=propagate(np.tile(x,(3,1)),np.vstack((base,base+h*basis[0],base+h*basis[1])))
        a,b,c=np.split(q+center,3)
        f=a@basis.T
        jac=np.stack(((b-a)@basis.T,(c-a)@basis.T),axis=-1)/h
        if np.max(np.linalg.norm(f,axis=1))<3e-11:break
        step=np.linalg.solve(jac,f[:,:,None])[:,:,0]
        u-=step*np.minimum(1.,50/np.maximum(1e-9,np.linalg.norm(step,axis=1)))[:,None]
    v = v0+u@basis
    q,w=propagate(x,v)
    miss=np.rad2deg(np.arctan2(np.linalg.norm((q+center)@basis.T,axis=1),(q+center)@n))*3600
    if np.max(miss)>.01:raise ArithmeticError(f"Unresolved sky alignment: {max(miss)} arcsec")
    neg,_=future.classify(x,v,step=.002,duration=25.)
    pos,_=future.classify(q,w,step=.002,duration=25.)
    changes = np.flatnonzero(neg*pos==-1)
    def pulls(i):
        pd=np.linalg.norm(q[i]+center)
        newvr=(q[i]+center)@(w[i]-observer)/pd
        def score(m):
            def dscore(dist):
                scale = m["distance_error_plus_mpc"] if dist>m["distance_mpc"] else m["distance_error_minus_mpc"]
                return (dist-m["distance_mpc"])/scale
            return max(abs(dscore(d[i])),abs(dscore(pd)))
        best=min(update["distances"],key=score) if distance_reference is None else distance_reference
        return dict(distance_source=best["source"],distance_max_abs_sigma=score(best),
                    velocity_max_abs_sigma=max(abs(vlo[i]-update["vhel_kms"]),
                                       abs(newvr-update["vhel_kms"]))/update["vhel_error_kms"])
    summary=dict(central_mass_1e12=future.mu*H0**2/(G*1e12),distance_grid_step_mpc=float(dbase[1]-dbase[0]) if len(dbase)>1 else 0.,vlos_grid_sigma=list(offsets),center_icrs_deg=[15*(2/60+14.5/3600),45+5/60+20/3600],
                 centroid_error_per_coordinate_arcsec=10,
                 center_source="McConnachie et al. 2008 Table 1, https://pure.southwales.ac.uk/files/534792/McConnachie_2008_ApJ_688_1009.pdf",
                 method="Post-hoc grid over heliocentric distance and line-of-sight velocity; solve two tangential components so both histories arrive on the same precise observed sky direction from the same past state. Distance step is given separately. Offsets from systemic LOS velocity in standard errors are given separately. Common central and external masses. For any proposed flip re-integrate independently with DOP853 and use three future step sizes.",
                 distance_grid_mpc=[min(dbase),max(dbase)],grid_count=len(d),max_offset_arcsec=max(miss),
                 distinct_fate_pairs={f"{a},{b}":int(np.sum((neg==a)&(pos==b))) for a,b in sorted(set(zip(neg,pos)))},
                 passing_rows=[],witness=None)
    for i in changes:
        measures=pulls(i)
        summary["passing_rows"].append(dict(negative_distance_mpc=d[i],negative_los_kms=vlo[i],
                                             negative_label=int(neg[i]),positive_label=int(pos[i]),**measures))
    if not len(changes):return summary
    i=min(changes,key=lambda i:max(pulls(i)['distance_max_abs_sigma'],pulls(i)['velocity_max_abs_sigma']))
    old,c0=past(xyz,mu,ss,np.r_[x[i],v[i]/H0-x[i]],-.003,reverse=True,refine=True)
    y1,c1=past(xyz,mu,ss,old,-.003,refine=True)
    y2,c2=past(xyz,mu,ss,old,.003,refine=True)
    def observable(y):
        ray=y[:3]+center
        curd=np.linalg.norm(ray)
        ray=ray/curd
        vel=H0*(y[:3]+y[3:])
        return dict(distance_mpc=curd,group_x_mpc=y[:3].tolist(),group_v_kms=vel.tolist(),
                    heliocentric_vlos_kms=(vel-observer)@ray,
                    predicted_heliocentric_pm_masyr=(basis@(vel-observer)/(4740.4704635*curd)).tolist(),
                    sky_offset_arcsec=np.rad2deg(np.arctan2(np.linalg.norm(ray@basis.T),ray@n))*3600)
    assays=[]
    for step in (.002,.001,.0005):
        label,t=future.classify(np.stack((y1[:3],y2[:3])),np.stack((H0*(y1[:3]+y1[3:]),H0*(y2[:3]+y2[3:]))),
                                step=step,duration=25.)
        assays.append(dict(step_H0t=step,labels=label.tolist(),times_H0t=t.tolist()))
    if any(a['labels'] != [int(neg[i]),int(pos[i])] for a in assays):
        raise ArithmeticError("Independent calculation changed witness fate")
    outcomes={}
    xm=np.stack((y1[:3],y2[:3]))
    vm=np.stack((H0*(y1[:3]+y1[3:]),H0*(y2[:3]+y2[3:])))
    for tag,mass,ns in (("mass_1",1.,1.),("mass_4",4.,1.),
                        ("half_neighbors",summary["central_mass_1e12"],.5),
                        ("double_neighbors",summary["central_mass_1e12"],2.)):
        labels,wtime=Future(center,mass=mass,neighbors=ns,merging_pair=future.merge_time>0).classify(xm,vm,step=.001,duration=25.)
        outcomes[tag]=dict(labels=labels.tolist(), times_H0t=wtime.tolist())
    early,early_close=past(xyz,mu,ss,old,0.,refine=True,extend_early=True)
    rays = np.array([y1[:3]+center,y2[:3]+center])
    relative_sky = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(*rays)),rays[0]@rays[1]))*3600
    summary["witness"]=dict(early_extension_to_a01_peculiar_speed_kms=H0*np.linalg.norm(early[3:])/.1,
                             early_extension_sampled_approaches_mpc=early_close.tolist(),
                             initial_peculiar_speed_kms=H0*np.linalg.norm(old[3:])/.3,
                             separation_between_predicted_sky_positions_arcsec=relative_sky,
                             negative=observable(y1),positive=observable(y2),velocity_tangent_group_frame_equatorial_kms=u[i].tolist(),
                             changed_future_potential_same_current_states=outcomes,
                             smallest_joint_max_pulls=pulls(i),common_q_mpc=old[:3].tolist(),common_P_mpc=old[3:].tolist(),
                             refined_integrations=assays,approaches_mpc=np.minimum.reduce((c0,c1,c2)).tolist())
    return summary


def main():
    update, observer, center, n, east, north, d, vbase = data()
    target = d*n-center
    future = Future(center,mass=2.,neighbors=1.)
    xyz = np.vstack([np.zeros(3),future.sources[:,:3]])
    mu = np.r_[future.mu,future.sources[:,3]]
    soft = np.r_[future.core,np.full(len(future.sources),future.external_core)]
    def fate(v, step=.002, x=target, duration=25.):
        p,times = future.classify(np.atleast_2d(x),np.atleast_2d(v),step=step,duration=duration)
        return int(p[0]),float(times[0])
    def states(v,refine=False):
        y0 = np.r_[target,v/H0-target]
        old,close0 = past(xyz,mu,soft,y0,-.003,reverse=True,refine=refine)
        neg,close1 = past(xyz,mu,soft,old,-.003,refine=refine)
        pos,close2 = past(xyz,mu,soft,old,.003,refine=refine)
        return old, (neg[:3],H0*(neg[:3]+neg[3:])), (pos[:3],H0*(pos[:3]+pos[3:])), np.minimum.reduce((close0,close1,close2))

    trials = []
    for axis in (east,north,-east,-north,(east+north)/np.sqrt(2)):
        speeds = np.linspace(-80.,80.,81)
        vgrid = vbase+speeds[:,None]*axis
        labels,_ = future.classify(np.repeat(target[None,:],len(speeds),axis=0),vgrid,step=.002,duration=25.)
        boundaries = [(s1,s2,int(l1),int(l2)) for s1,s2,l1,l2 in
                      zip(speeds,speeds[1:],labels,labels[1:]) if l1*l2==-1]
        for lo,hi,left,right in sorted(boundaries,key=lambda e:abs(e[0]+e[1])):
            s0,s1 = lo,hi
            for _ in range(14):
                mid = (s0+s1)/2
                label,_ = fate(vbase+mid*axis)
                if label==left: s0=mid
                elif label==right: s1=mid
                else: break
            # The perturbation can make escape easier or harder. Search both
            # sides by fixed offsets, then refine any genuine sign reversal.
            for offset in (-.02,.02,-.08,.08,-.005,.005,-.3,.3,-.001,.001):
                s = (s0+s1)/2+offset
                v = vbase+s*axis
                old,neg,pos,close = states(v)
                label_n,t_n = fate(neg[1],x=neg[0])
                label_p,t_p = fate(pos[1],x=pos[0])
                trials.append(dict(axis=axis.tolist(),speed_kms=s,offset_from_boundary_kms=offset,
                                   negative_label=label_n,positive_label=label_p))
                if label_n*label_p != -1:
                    continue
                old2,neg2,pos2,close2 = states(v,refine=True)
                audits = []
                for dt in (.002,.001,.0005):
                    a,ta = fate(neg2[1],step=dt,x=neg2[0])
                    b,tb = fate(pos2[1],step=dt,x=pos2[0])
                    audits.append(dict(step_H0t=dt,labels=[a,b],witness_times_H0t=[ta,tb]))
                if any(z['labels'] != [label_n,label_p] for z in audits):
                    continue
                def observed(pair):
                    x,w = pair
                    displacement = x+center
                    dist = np.linalg.norm(displacement)
                    ray = displacement/dist
                    return dict(group_x_mpc=x.tolist(),group_v_kms=w.tolist(),heliocentric_D_mpc=float(dist),
                                sky_unit=ray.tolist(),heliocentric_vlos_kms=float(ray@(w-observer)))
                a,b = observed(neg2),observed(pos2)
                angle = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(a['sky_unit'],b['sky_unit'])),
                                      np.dot(a['sky_unit'],b['sky_unit'])))*3600
                witness = dict(tangent_search_axis=axis.tolist(),axis_offset_from_negative_mean_kms=s,
                               negative_boundary_bracket_kms=[s0,s1], offset_from_boundary_kms=offset,
                               initial_at_reference_a_0p3=dict(comoving_q_mpc=old2[:3].tolist(),P_mpc=old2[3:].tolist()),
                               state_today_at_negative=a,state_today_at_positive=b,
                               present_position_difference_kpc=float(np.linalg.norm(neg2[0]-pos2[0])*1000),
                               present_velocity_difference_kms=float(np.linalg.norm(neg2[1]-pos2[1])),
                               heliocentric_sky_separation_arcsec=float(angle),
                               sampled_minimum_physical_approach_mpc=dict(zip(["LG",*NEIGHBORS],close2.tolist())),
                               negative_roundtrip_pos_mpc=float(np.linalg.norm(target-neg2[0])),
                               negative_roundtrip_v_kms=float(np.linalg.norm(v-neg2[1])),
                               refined_positive_change_kms=float(np.linalg.norm(pos2[1]-pos[1])),
                               future_refinements=audits)
                break
            else:
                continue
            break
        else:
            continue
        break
    else:
        witness=None
    result = dict(target=NAME,observational_inputs=dict(vhel_kms=update['vhel_kms'],
                  vhel_error_kms=update['vhel_error_kms'],distance=update['distances'][0],
                  negative_history_tangent_reference_galactic_kms=vbase.tolist()),
                  method="Post-screen physical counterfactual. Search across unmeasured tangential velocity about a negative-history cold-flow prediction at the updated catalog distance and LOS velocity. Find a boundary in the specified common future; rewind that present state on the negative history to the start of the pulse and launch exactly those six phase coordinates under both histories. At the start a and its first derivative match. In the past the central and three neighboring excess masses grow as a_ref(t), external sources have fixed comoving locations, central and external Plummer radii are comoving 0.12 and 0.22 Mpc. From today onward these lengths and masses are fixed physical values in both models. Positive and negative histories run from a_ref=.3 to .9 and are identical thereafter. All velocities relative to Local Group barycenter in Galactic Cartesian coordinates unless labelled heliocentric. Future signed labels -1 retained and +1 escaped are analytic sufficient criteria checked on finite numerical trajectories.",
                  scope="The endpoint of the negative branch is on the published sightline by construction. Compare predicted sky position of the positive branch independently, along with distance and velocity; a fitted finite change of eventual fate does not establish an observationally common present sky position, initial state, or missing proper motion. Initial phase coordinates at a=.3 are constructed by rewinding and are not observed; unlike the primary statistical inference this search does not impose cold initial momentum at a=.1. This selected witness test does not give the probability of a flip.",
                  trials=trials,witness=witness,matched_sky=solve_matched_sky(future,center,observer,update))
    # A second, explicitly exploratory mass scan targets the shortest recent
    # distance. Keep each chosen mass the same in the past and future run.
    nearby=update['distances'][0]
    subgrid=np.arange(nearby["distance_mpc"]-nearby["distance_error_minus_mpc"],
                      nearby["distance_mpc"]+nearby["distance_error_plus_mpc"]+.0001,.0005)
    result["short_distance_mass_search"]=[]
    for mass in (1.,1.25,1.5,1.75):
        scenario=solve_matched_sky(Future(center,mass=mass),center,observer,update,subgrid,nearby)
        result["short_distance_mass_search"].append(scenario)
        print("short D", mass,scenario["distinct_fate_pairs"],
              (scenario['witness'] or {}).get('smallest_joint_max_pulls'),flush=True)
    # Explicitly tune a common mass *after* finding candidate windows. This
    # inversion seeks existence at fixed measurements and is not a mass fit.
    cache = {}
    def fixed_measurement(m):
        if m not in cache:
            cache[m]=solve_matched_sky(Future(center,mass=m),center,observer,update,
                            np.array([1.172]),nearby,offsets=(-.6/update["vhel_error_kms"],))
        return cache[m]
    def labels_at(m):
        pairs=fixed_measurement(m)["distinct_fate_pairs"]
        return [int(z) for z in next(iter(pairs)).split(",")]
    coarse=np.linspace(1.20,1.65,10)
    brackets=[]
    for sign in (0,1):
        possible=[(a,b) for a,b in zip(coarse[:-1],coarse[1:])
                  if labels_at(a)[sign]==1 and labels_at(b)[sign]==-1]
        if len(possible)!=1:
            raise RuntimeError("Unique local transition bracket not found in coarse mass scan")
        a,b=possible[0]
        for _ in range(16):
            if b-a < .0001: break
            middle=(a+b)/2
            k=labels_at(middle)[sign]
            if k==1: a=middle
            elif k==-1: b=middle
            else: break
        brackets.append([a,b])
    if brackets[0][1] >= brackets[1][0]:
        raise RuntimeError("Negative and positive transition brackets overlap")
    inside=(brackets[0][1]+brackets[1][0])/2
    at_middle=fixed_measurement(inside)
    if not at_middle["witness"]:
        raise RuntimeError("Midpoint of separated transition brackets should have opposite outcomes")
    result["fixed_measurement_mass_search"]=dict(
           description="Exploratory parameter search. Fixed negative-history distance 1.172 Mpc and velocity -337.8 km/s. Vary the common past and future group mass, shooting the two tangential velocities separately at each mass to match the precise sky direction under both histories. Report local escape-to-retention brackets and a tested interior witness; do not interpret test counts or interval width as posterior probabilities. Brackets use RK4 on the past paths and finite future witness tests, not interval arithmetic.",
           coarse_mass_1e12=coarse.tolist(),coarse_labels=[labels_at(m) for m in coarse],
           negative_transition_mass_1e12=brackets[0],positive_transition_mass_1e12=brackets[1],
           mass_1e12=inside,witness=at_middle["witness"],
           tests=[dict(mass_1e12=m,labels=labels_at(m)) for m in sorted(cache)])
    print("fixed measurements, mass and brackets",inside,brackets,at_middle["witness"],flush=True)
    (DEST/"common_past.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("physical example:", witness is not None, "same-sky results:",result["matched_sky"]["distinct_fate_pairs"], result["matched_sky"]["witness"],flush=True)


if __name__=="__main__":
    main()
