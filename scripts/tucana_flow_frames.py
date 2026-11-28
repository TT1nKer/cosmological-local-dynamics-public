"""Stress the earlier regular-flow transverse-velocity residual for Tucana."""
import json
from itertools import product

import numpy as np

from audit_escape_initial_state import load_states
from audit_expansion_history import Background
from check_growing_astrometry import predict
from check_group_flow_3d import los
from local_group_neighbors import EQ_TO_GAL
from screen_growing_and18 import clock,outer_guess
from tucana_passage import K,OUT,basis,quasi_normals


def main():
    inputs,_=load_states()
    data=json.loads((OUT/'measurements.json').read_text())
    row=data['galaxies']['Tucana']
    b=basis(row['center_deg'])@EQ_TO_GAL.T
    sky_pm=np.array([row['pm_east_masyr'][0],row['pm_north_masyr'][0]])
    M,B,D=np.array(list(product((1.,1.5,2.,3.,4.),(.5,1.,1.5),(.819,.855,.887,.936)))).T
    bases=np.tile(b,(len(D),1,1))
    bg=Background(rolling=.02)
    recorded=inputs['observer']
    literature=306*los(99.,-4.)
    # Draw the solar-apex uncertainty only. For the present solar-frame stress
    # the rest of the measured dwarf state and each local field is held fixed.
    u=quasi_normals(15,3,7742)
    ls=np.deg2rad(99+5*u[:,1]);bs=np.deg2rad(-4+4*u[:,2])
    sampled=(306+18*u[:,:1])*np.stack([np.cos(bs)*np.cos(ls),np.cos(bs)*np.sin(ls),np.sin(bs)],axis=1)
    out=dict(apex_galactic_kms={'archived':recorded.tolist(),'Courteau_van_den_Bergh_1999':literature.tolist()},
             solar_apex_source='https://arxiv.org/abs/astro-ph/9903298',rows=[])
    for resolved in (False,True):
        seed=outer_guess(inputs['center'],M,B,resolved,D[:,None]*b[0]-inputs['center'],clock(bg,0.,.002,94),.002)
        pm,_,_,_=predict(bg,0.,inputs,resolved,M,B,D,bases,seed)
        for i,(m,beta,d) in enumerate(zip(M,B,D,strict=True)):
            residual=K*d*(1000*sky_pm-pm[i])
            alt=residual+b[1:]@(literature-recorded)
            variable=residual+(sampled-recorded)@b[1:].T
            out['rows'].append(dict(resolved=resolved,mass_1e12=m,neighbor_multiplier=beta,D_mpc=d,
                archived_residual_kms=np.linalg.norm(residual),literature_residual_kms=np.linalg.norm(alt),
                literature_apex_only_residual_percentiles_kms=np.quantile(np.linalg.norm(variable,axis=1),[.05,.5,.95]).tolist()))
    for label in ('archived_residual_kms','literature_residual_kms'):
        vals=[r[label] for r in out['rows']]
        out[label+'_range']=[min(vals),max(vals)]
    fid=[r for r in out['rows'] if r['mass_1e12']==2 and r['D_mpc']==.887 and r['neighbor_multiplier']==1]
    print('ranges',out['archived_residual_kms_range'],out['literature_residual_kms_range'],'previous center and split',fid)
    (OUT/'flow_frames.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
