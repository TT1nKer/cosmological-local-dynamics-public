"""Predict transverse motions conditional on regular early orbits and measured positions."""
import json

import numpy as np

from audit_escape_initial_state import BASE, load_states
from audit_expansion_history import Background, OUT
from check_edge_common_past import precise_basis
from condition_escape_edge_histories import SCATTER
from read_escape_edge_astrometry import equatorial_basis_galactic
from screen_growing_and18 import Family, advance, clock, outer_guess, shoot
from validate_common_past_edge import H0

KMS_PER_MUAS_MPC = 4.7404704635


def predict(bg, delta, env, resolved, M, B, D, basis, guess, start=.001, steps=640):
    """Solve the three observed coordinates; the velocity components do not enter shooting."""
    center=env['center']
    target=D[:,None]*basis[:,0,:]-center
    g=clock(bg,delta,start,steps)
    launch,det=shoot(center,M,B,resolved,guess,target,g,start)
    q,p=advance(Family(center,M,B,resolved),launch,g,start)
    if np.max(np.abs(q-target))>1e-9:
        raise ArithmeticError("Present-day shooting accuracy failed")
    components=np.einsum('nij,nj->ni',basis,H0*(q+p)-env['observer'])
    pm=components[:,1:]/(KMS_PER_MUAS_MPC*D[:,None])
    return pm,components[:,0],launch,det


def limits(values):
    return dict(min=np.min(values,axis=0).tolist(),max=np.max(values,axis=0).tolist())


def target_forecast(env,resolved,prior,bg,amp):
    rows=prior['records']
    M,D,B=np.array([[r['mass_1e12'],r['target_distance_mpc'],r['neighbor_mass_multiplier']] for r in rows]).T
    basis=np.tile(np.stack(precise_basis()),(len(D),1,1))
    seed=np.array([r['initial_q_at_a0_mpc'] for r in rows])
    predictions=[]
    for delta in (-amp,amp):
        pm,vr,seed,_=predict(bg,delta,env,resolved,M,B,D,basis,seed)
        predictions.append((pm,vr))
    points=np.array([p for p,_ in predictions])
    radial=np.stack([v for _,v in predictions],axis=1)
    contrast=points[1]-points[0]
    residual=np.max(np.abs(radial-env['update']['vhel_kms']),axis=1)
    measured=env['update']['distances'][0]
    INT=(D>=measured['distance_mpc']-measured['distance_error_minus_mpc'])&(D<=measured['distance_mpc']+measured['distance_error_plus_mpc'])
    sig=env['update']['vhel_error_kms']
    masks={'all_distances_scatter':residual<=np.hypot(sig,SCATTER),'INT_scatter':INT&(residual<=np.hypot(sig,SCATTER)),
           'all_distances_instrument':residual<=sig,'INT_instrument':INT&(residual<=sig)}
    summary={}
    for key,use in masks.items():
        if not use.any():
            summary[key]=dict(n=0)
            continue
        arr=points[:,use].reshape(-1,2)
        summary[key]=dict(n=int(sum(use)),pm_east_north_muasyr=limits(arr),
                          component_contrast_muasyr=limits(contrast[use]),
                          max_vector_contrast_muasyr=np.linalg.norm(contrast[use],axis=1).max(),
                          max_transverse_velocity_contrast_kms=(KMS_PER_MUAS_MPC*D[use]*np.linalg.norm(contrast[use],axis=1)).max())
    # Resolve the signal itself on a second grid. Include the largest
    # one-sign difference before and after the velocity condition.
    size=np.linalg.norm(contrast,axis=1)
    ids=np.unique([0,len(M)//2,len(M)-1,int(size.argmax()),
                   int(np.where(masks['all_distances_scatter'],size,-1).argmax())])
    fine=np.array([predict(bg,delta,env,resolved,M[ids],B[ids],D[ids],basis[ids],seed[ids],
                           start=.0005,steps=1280)[0] for delta in (-amp,amp)])
    abs_err=np.max(np.abs(fine-points[:,ids]))
    contrast_err=np.max(np.abs(fine[1]-fine[0]-contrast[ids]))
    if abs_err>1e-4 or contrast_err>1e-6:
        raise ArithmeticError(f"Proper-motion refinement failed {abs_err=} {contrast_err=}")
    return dict(summary=summary,refinement=dict(tested_indices=ids.tolist(),max_component_change_muasyr=abs_err,
                 max_change_in_sign_contrast_muasyr=contrast_err),rows=[dict(mass_1e12=m,distance_mpc=d,neighbor_multiplier=b,
        pm_minus_muasyr=points[0,i].tolist(),pm_plus_muasyr=points[1,i].tolist(),vhel_pair_kms=radial[i].tolist())
        for i,(m,d,b) in enumerate(zip(M,D,B,strict=True))])


def observer_check(rows,basis):
    """Fit one constant observer velocity correction to eight systems, predict the ninth."""
    # The design maps a Galactic Cartesian observer-velocity shift to the
    # heliocentric transverse-velocity shift in km/s on each tangent plane.
    design=-basis[:,1:,:]
    covariances=np.stack([np.array(r['observation_cov_muasyr_squared'])*(KMS_PER_MUAS_MPC*r['D_mpc'])**2
                          +np.eye(2)*SCATTER**2 for r in rows])
    weights=np.linalg.inv(covariances)
    information=design.transpose(0,2,1)@weights@design
    for key in rows[0]['models']:
        residuals=np.array([r['models'][key]['residual_kms'] for r in rows])
        rhs=(design.transpose(0,2,1)@weights@residuals[...,None])[...,0]
        for i,row in enumerate(rows):
            keep=np.arange(len(rows))!=i
            fit_cov=np.linalg.inv(np.sum(information[keep],axis=0))
            offset=fit_cov@np.sum(rhs[keep],axis=0)
            residual=residuals[i]-design[i]@offset
            predictive_cov=covariances[i]+design[i]@fit_cov@design[i].T
            row['models'][key]['exploratory_observer_leave_one_out']=dict(
                observer_delta_galactic_kms=offset.tolist(),residual_kms=residual.tolist(),
                predictive_chi2=float(residual@np.linalg.solve(predictive_cov,residual)))


def external_check(env,bg):
    rows=json.loads((BASE/'astrometry.json').read_text())['rows']
    aquarius=json.loads((BASE/'edge_updates.json').read_text())['targets']['Aquarius (DDO 210)']['distances'][0]['distance_mpc']
    D=np.array([aquarius if r['name']=='Aquarius (DDO 210)' else r['distance_mpc'] for r in rows])
    basis=np.stack([equatorial_basis_galactic(r['ra_deg'],r['dec_deg']) for r in rows])
    M=np.full(len(rows),2.); B=np.ones_like(M)
    targets=D[:,None]*basis[:,0,:]-env['center']
    no_force=np.einsum('nij,nj->ni',basis[:,1:,:],H0*targets-env['observer'])/(KMS_PER_MUAS_MPC*D[:,None])
    predictions={'homogeneous':no_force}
    for resolved,name in ((False,'central_host'),(True,'resolved_hosts')):
        guess=outer_guess(env['center'],M,B,resolved,targets,clock(bg,0.,.002,94),.002)
        predictions[name]=predict(bg,0.,env,resolved,M,B,D,basis,guess)[0]
    result=[]
    for i,r in enumerate(rows):
        measured=1000*np.array([r['pmra_masyr'],r['pmdec_masyr']])
        cov=1e6*np.array(r['cov_masyr2'])+np.eye(2)*(SCATTER/(KMS_PER_MUAS_MPC*D[i]))**2
        record=dict(name=r['name'],D_mpc=D[i],source=r['source'],observed_muasyr=measured.tolist(),
                    observation_cov_muasyr_squared=(1e6*np.array(r['cov_masyr2'])).tolist(),models={})
        for key,pm in predictions.items():
            residual=measured-pm[i]
            record['models'][key]=dict(predicted_muasyr=pm[i].tolist(),
                chi2=float(residual@np.linalg.solve(cov,residual)),
                residual_kms=(residual*KMS_PER_MUAS_MPC*D[i]).tolist())
        result.append(record)
    observer_check(result,basis)
    sums={k:sum(r['models'][k]['chi2'] for r in result) for k in predictions}
    advantage={k:sum(r['models'][k]['chi2']<r['models']['homogeneous']['chi2'] for r in result) for k in predictions if k!='homogeneous'}
    return dict(rows=result,chi2_sums=sums,n_lower_chi2_than_homogeneous=advantage)


def main():
    env,_=load_states()
    grid=json.loads((OUT/'growing_screen.json').read_text())
    amp=json.loads((OUT/'background.json').read_text())['control_amplitude']
    bg=Background(rolling=.02)
    out={'control_amplitude':amp,'velocity_scatter_per_axis_kms':SCATTER}
    for resolved,name in ((False,'central_host'),(True,'resolved_hosts')):
        out[name]=target_forecast(env,resolved,grid[name],bg,amp)
        print(name,out[name]['summary'],flush=True)
    out['external']=external_check(env,bg)
    print('External',out['external']['chi2_sums'],out['external']['n_lower_chi2_than_homogeneous'],flush=True)
    (OUT/'astrometry_forecast.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
