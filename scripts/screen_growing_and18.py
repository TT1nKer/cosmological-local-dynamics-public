"""Distance-conditioned And XVIII orbits on the regular outer branch of the archived field."""
import json

import numpy as np

from audit_expansion_history import A1, A2, Background, DUST, OUT
from audit_escape_initial_state import ComovingField, load_states, past_endpoint
from check_edge_common_past import precise_basis
from validate_common_past_edge import H0, PhysicalModel

# The metric tests use the cataloged centroid uncertainty per coordinate in arcsec.
PERTURB = .003
ARCSEC = 180*3600/np.pi


class Family:
    def __init__(self, center, masses, env, resolved, separation=1.):
        base = PhysicalModel(1.,center,resolved)
        field = ComovingField(base)
        self.xyz,self.soft2 = field.xyz,field.eps**2
        if resolved:
            self.xyz[:2] *= separation
        num_host = 2 if resolved else 1
        self.mass = field.mu[None,:]*np.c_[np.tile(masses[:,None],num_host),np.tile(env[:,None],3)]
        self.origin = env[:,None]*field.origin

    def force(self,q):
        # Distinct rows may use distinct host masses and neighbor masses.
        total = -self.origin.copy()
        for j,(xyz,soft2) in enumerate(zip(self.xyz,self.soft2,strict=True)):
            diff = xyz-q
            total += diff*(self.mass[:,j]/(np.einsum('ij,ij->i',diff,diff)+soft2)**1.5)[:,None]
        return total


def initial_series(force,q0,A):
    # U=P/A^(3/2). Differentiating F along the first-order q drift gives
    # the second-order regular expansion without propagating a singular mode.
    F = force(q0)
    q1 = 2*F/(3*DUST)
    step = 1e-6
    Jq1 = (force(q0+step*q1)-force(q0-step*q1))/(2*step)
    q2 = Jq1/(5*DUST)
    return q0+A*(q1+A*q2),np.sqrt(DUST)*(q1+2*A*q2)


def clock(bg,delta,start,num):
    split = [np.log(start),np.log(A1),np.log(A2),0.]
    edges = np.concatenate([np.linspace(l,r,max(2,int(np.ceil((r-l)*num/(-split[0])))),endpoint=False)
                            for l,r in zip(split,split[1:])]+[[0.]])
    dt = np.diff(edges)
    A = np.exp(np.column_stack([edges[:-1],edges[:-1]+dt/2,edges[1:]]))
    shift = np.exp(-delta*bg.shape(A)[0])
    inv_L = 1/(A**1.5*bg.reference(A)[0])
    return dt,A*shift**2*inv_L,shift*inv_L


def advance(family,q0,grid,start):
    force = family.force
    q,u = initial_series(force,q0,start)
    for dt,D,K in zip(*grid,strict=True):
        q1,u1 = D[0]*u,K[0]*force(q)-1.5*u
        mid = u+.5*dt*u1
        q2,u2 = D[1]*mid,K[1]*force(q+.5*dt*q1)-1.5*mid
        mid = u+.5*dt*u2
        q3,u3 = D[1]*mid,K[1]*force(q+.5*dt*q2)-1.5*mid
        end = u+dt*u3
        q4,u4 = D[2]*end,K[2]*force(q+dt*q3)-1.5*end
        q = q+dt/6*(q1+2*q2+2*q3+q4)
        u = u+dt/6*(u1+2*u2+2*u3+u4)
    return q,u


def shoot(center,M,B,resolved,q0,target,grid,start,separation=1.,alternate_grid=None):
    # Four adjacent rows propagate the central position and three perturbed copies.
    fam = Family(center,np.repeat(M,4),np.repeat(B,4),resolved,separation)
    step = 1e-5
    offsets = step*np.vstack([np.zeros(3),np.eye(3)])
    for _ in range(16):
        pts = (q0[:,None,:]+offsets[None,:,:]).reshape(-1,3)
        ends,_ = advance(fam,pts,grid,start)
        if alternate_grid is not None:
            alternate,_ = advance(fam,pts,alternate_grid,start)
            ends=(ends+alternate)/2
        ends = ends.reshape(-1,4,3)
        diff = target-ends[:,0]
        error = np.linalg.norm(diff,axis=1)
        jac = ((ends[:,1:]-ends[:,:1])/step).transpose(0,2,1)
        if error.max()<1e-9:
            if np.min(np.linalg.det(jac))<=0:
                raise ArithmeticError("Folded endpoint map in the outer-branch continuation")
            return q0, np.linalg.det(jac)
        update = np.linalg.solve(jac,diff[...,None])[...,0]
        cap = np.minimum(1.,.30/np.maximum(np.linalg.norm(update,axis=1),1e-14))
        q0 = q0+cap[:,None]*update
    raise ArithmeticError(f"Growing-mode shooting residual {error.max()} Mpc")


def outer_guess(center,M,B,resolved,target,grid,start):
    masses=np.unique(M)
    # Invert the monotonically ordered outer radial branch before moving
    # the two centers apart and increasing the three neighboring forces.
    launches=np.linspace(.45,4.6,260)
    radial_mass=np.repeat(masses,len(launches))
    rad=np.zeros((len(radial_mass),3))
    rad[:,0]=np.tile(launches,len(masses))
    base=Family(center,radial_mass,np.zeros_like(radial_mass),False)
    ends,_=advance(base,rad,grid,start)
    q0=target.copy()
    for m in masses:
        x=ends[radial_mass==m,0]
        ordered=np.logical_and.accumulate(((x>.2)&np.r_[np.diff(x)>0,True])[::-1])[::-1]
        radii=np.linalg.norm(target[M==m],axis=1)
        if x[ordered].min()>radii.min() or x[ordered].max()<radii.max():
            raise ArithmeticError("Insufficient noncolliding radial bracket")
        q0[M==m]*=(np.interp(radii,x[ordered],launches[ordered])/radii)[:,None]
    if resolved:
        for sep in (.4,.75,1.):
            q0,_=shoot(center,M,B*0.,True,q0,target,grid,start,sep)
    for weight in (.3,.65,1.):
        q0,_=shoot(center,M,B*weight,resolved,q0,target,grid,start)
    return q0


def run(resolved,inputs,masses,distances,environments):
    from itertools import product
    M,D,B = np.array(list(product(masses, distances, environments))).T
    n,east,north = precise_basis()
    center = inputs['center']
    target = D[:,None]*n-center
    bg=Background()
    start = .002
    grid=clock(bg,-PERTURB,start,94)
    q0=outer_guess(center,M,B,resolved,target,grid,start)
    fam = Family(center,M,B,resolved)
    last=None
    for start,num in ((.002,320),(.001,640)):
        negative=clock(bg,-PERTURB,start,num)
        q0,jac=shoot(center,M,B,resolved,q0,target,negative,start,1.)
        arms=[]
        for delta in (-PERTURB,PERTURB):
            q,p=advance(fam,q0,clock(bg,delta,start,num),start)
            loc=q+center
            ray=loc/np.linalg.norm(loc,axis=1)[:,None]
            angles=np.column_stack([np.arctan2(ray@east,ray@n),np.arctan2(ray@north,ray@n)])*ARCSEC
            vr=np.einsum('ij,ij->i',H0*(q+p)-inputs['observer'],ray)
            arms.append((q,p,angles,vr))
        if last is not None:
            change_sky=max(np.abs(a[2]-b[2]).max() for a,b in zip(arms,last))
            change_v=max(np.abs(a[3]-b[3]).max() for a,b in zip(arms,last))
        last=arms
    # One independent adaptive integration for each host description cross-checks
    # the log-scale RK4, including its initialization and acceleration weights.
    i=len(M)//2
    field=ComovingField(PhysicalModel(M[i],center,resolved),B[i])
    qi,ui=initial_series(field.force,q0[i],start)
    direct=past_endpoint(bg,PERTURB,field,np.r_[qi,start**1.5*ui],start=start)
    direct_dq=np.linalg.norm(direct[:3]-arms[1][0][i])
    direct_dv=H0*np.linalg.norm(direct[:3]+direct[3:]-arms[1][0][i]-arms[1][1][i])
    if change_sky>.08 or change_v>.002 or direct_dq>1e-7 or direct_dv>1e-5:
        raise ArithmeticError(f"Growing-branch convergence: {change_sky=} {change_v=} {direct_dq=} {direct_dv=}")
    # Release the exact negative center and shoot the mean Cartesian endpoint
    # onto the observed position. Each branch can now use its own centroid error.
    positive=clock(bg,PERTURB,start,num)
    middle,_=shoot(center,M,B,resolved,q0,target,negative,start,alternate_grid=positive)
    midpoint_sky=[]
    midpoint_vel=[]
    midpoint_distance=[]
    positions=[]
    for g in (negative,positive):
        x,p=advance(fam,middle,g,start)
        positions.append(x)
        pos=x+center
        distance=np.linalg.norm(pos,axis=1)
        ray=pos/distance[:,None]
        midpoint_sky.append(np.column_stack([np.arctan2(ray@east,ray@n),np.arctan2(ray@north,ray@n)])*ARCSEC)
        midpoint_vel.append(np.einsum('ij,ij->i',H0*(x+p)-inputs['observer'],ray))
        midpoint_distance.append(distance)
    midpoint_max=np.max(np.abs(midpoint_sky),axis=(0,2))
    up=inputs['update']
    records=[]
    for i,(mass,d,beta) in enumerate(zip(M,D,B,strict=True)):
        record=dict(mass_1e12=mass,target_distance_mpc=d,neighbor_mass_multiplier=beta,initial_q_at_a0_mpc=q0[i].tolist())
        for name,(q,p,angles,vr) in zip(('negative','positive'),arms,strict=True):
            record[name]=dict(sky_offset_east_north_arcsec=angles[i].tolist(),distance_mpc=np.linalg.norm(q[i]+center),
                              vhel_kms=vr[i], vhel_residual_kms=vr[i]-up['vhel_kms'])
        record['midpoint_shoot']=dict(initial_q_at_a0_mpc=middle[i].tolist(),
            negative_sky_east_north_arcsec=midpoint_sky[0][i].tolist(),
            positive_sky_east_north_arcsec=midpoint_sky[1][i].tolist(),
            vhel_pair_kms=[v[i] for v in midpoint_vel],distance_pair_mpc=[d[i] for d in midpoint_distance])
        records.append(record)
    max_axis=np.max(np.abs(arms[1][2]),axis=1)
    vmiss=np.maximum(np.abs(arms[0][3]-up['vhel_kms']),np.abs(arms[1][3]-up['vhel_kms']))
    return dict(records=records,n=len(M), n_both_sky_one_sigma_per_axis=int(sum(max_axis<=10)),
                n_both_vlos_one_sigma=int(sum(vmiss<=up['vhel_error_kms'])),
                n_both_sky_and_vlos_one_sigma=int(sum((max_axis<=10)&(vmiss<=up['vhel_error_kms']))),
                smallest_positive_max_axis_arcsec=max_axis.min(), smallest_max_abs_vlos_residual_kms=vmiss.min(),
                midpoint_minimum_worst_sky_axis_arcsec=midpoint_max.min(),
                midpoint_count_both_skies_one_sigma_per_axis=int(sum(midpoint_max<=10)),
                midpoint_max_mean_position_error_mpc=np.linalg.norm(np.mean(positions,axis=0)-target,axis=1).max(),
                positive_min_angular_separation_arcsec=np.linalg.norm(arms[1][2],axis=1).min(),
                maximum_negative_endpoint_error_mpc=np.linalg.norm(arms[0][0]-target,axis=1).max(),
                min_shooting_determinant=jac.min(),max_refinement_sky_arcsec=change_sky,
                max_refinement_vlos_kms=change_v,independent_position_difference_mpc=direct_dq,
                independent_velocity_difference_kms=direct_dv)


def main():
    inputs,cases=load_states()
    masses = sorted({1.,1.25,1.5,2.,2.5,3.,3.5,4.,*(m for _,m,_ in cases)})
    distances = {1.172}
    for r in inputs['update']['distances']:
        d = r['distance_mpc']
        distances.update([d-r['distance_error_minus_mpc'],d,d+r['distance_error_plus_mpc']])
    distances=sorted(distances)
    scales=[.5,1.,1.5]
    out=dict(mass_axis_1e12=masses,target_distance_axis_mpc=distances,neighbor_mass_multipliers=scales)
    for resolved,name in [(False,'central_host'),(True,'resolved_hosts')]:
        result=run(resolved,inputs,masses,distances,scales)
        out[name]=result
        print(name,{k:v for k,v in result.items() if k!='records'},flush=True)
    (OUT/'growing_screen.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
