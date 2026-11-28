"""Test growing-mode compatibility and transfer the archived phase points without refitting."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from audit_expansion_history import A1, A2, Background, OUT
from validate_common_past_edge import BASE, H0, HUBBLE_GYR, PhysicalModel, observables


def load_states():
    def read(name):
        return json.loads((BASE/name).read_text())
    original = read('common_past.json')
    fixed = original['fixed_measurement_mass_search']
    pair = read('resolved_hosts.json')['witnesses'][0]
    field = read('history_field.json')
    inputs = dict(center=np.array(field['barycenter_mpc']), observer=np.array(field['observer_velocity_kms']),
                  position=original['matched_sky']['center_icrs_deg'],
                  update=read('edge_updates.json')['targets']['Andromeda XVIII'])
    cases = [(False,fixed['mass_1e12'],fixed['witness']), (True,pair['mass_1e12'],pair['details'])]
    return inputs,cases


class ComovingField:
    def __init__(self, model, neighbor_scale=1.):
        centers = [model.center,-model.center] if model.resolved else [np.zeros(3)]
        self.xyz = np.vstack([centers,model.xyz])
        self.mu = np.r_[np.full(len(centers),model.mu/len(centers)),neighbor_scale*model.ext]
        self.eps = np.r_[np.full(len(centers),.12),np.full(len(model.ext),.22)]
        self.origin = neighbor_scale*model.ext @ (model.xyz/(np.sum(model.xyz**2,axis=1)+.22**2)[:,None]**1.5)
        self.force_bound = (2/(3*np.sqrt(3)))*np.sum(self.mu/self.eps**2)+np.linalg.norm(self.origin)

    def force(self,pos):
        diff = self.xyz-pos[...,None,:]
        return np.sum(diff*(self.mu/(np.sum(diff**2,axis=-1)+self.eps**2)**1.5)[...,None],axis=-2)-self.origin


def past_endpoint(bg, delta, field, state, start=A1, stop=1., rtol=2e-11):
    def rhs(A,u):
        a = A*np.exp(delta*bg.shape(A)[0]) if A1<A<A2 else A
        factor = 1/(A*bg.reference(A)[0])
        return factor*np.r_[u[3:]/a**2, A/a*field.force(u[:3])]
    nodes = [start]+[v for v in (A1,A2) if start<v<stop]+[stop]
    for lo,hi in zip(nodes,nodes[1:]):
        sol = solve_ivp(rhs,(lo,hi),state,method='DOP853',rtol=rtol,atol=rtol*.02,max_step=.045)
        if not sol.success:
            raise RuntimeError(sol.message)
        state = sol.y[:,-1]
    return state


def early_bound(bg, field, q, p):
    cutoffs = [.1,.05,.03,.02,.01,.005,.002]
    def rhs(A,u):
        E = bg.reference(A)[0]
        return np.r_[u[3:]/(A**3*E),field.force(u[:3])/(A*E)]
    runs = []
    for tol in (1e-10,2e-13):
        sol = solve_ivp(rhs,(A1,min(cutoffs)),np.r_[q,p],t_eval=cutoffs,method='DOP853',rtol=tol,atol=.02*tol)
        if not sol.success:
            raise RuntimeError(sol.message)
        runs.append(sol.y[3:].T)
    refinement = H0*np.max(np.linalg.norm(runs[1]-runs[0],axis=1))
    records=[]
    for A, momentum in zip(cutoffs,runs[-1],strict=True):
        norm = H0*np.linalg.norm(momentum)
        max_impulse = H0*field.force_bound*bg.clock(A)
        records.append(dict(cutoff_a=A,peculiar_speed_kms=norm/A,H0_P_vector_kms=(H0*momentum).tolist(),
                            H0_P_norm_kms=norm, H0_remaining_impulse_upper_kms=max_impulse,
                            H0_P0_norm_interval_kms=[max(0.,norm-max_impulse),norm+max_impulse]))
    return dict(force_upper_mpc_per_Hubble_time_squared=field.force_bound,
                refinement_max_H0_P_difference_kms=refinement,cutoffs=records)


def future_outcome(bg,model,today):
    """Integrate physical position and velocity, with log(a) as the future clock."""
    def rhs(log_a,state):
        A = np.exp(log_a)
        E,_,X,Y = bg.reference(A)
        alpha = X-1.5*Y-.5*bg.omega/A**3
        r,v,elapsed = state[:3],state[3:6],state[6]
        xyz = A*model.xyz
        def plummer(diffs,eps):
            return diffs/(np.einsum('ij,ij->i',diffs,diffs)+eps**2)[:,None]**1.5
        tides = model.ext @ (plummer(xyz-r,.22)-plummer(xyz,.22))
        if model.resolved:
            shift = model.center*np.exp(-2*elapsed)
            central = .5*model.mu*plummer(np.stack([shift-r,-shift-r]),.12).sum(axis=0)
        else:
            central = -model.mu*r/(r@r+.12**2)**1.5
        return np.r_[v,alpha*r+central+tides,1.]/E
    state = np.r_[today,0.]
    for start in np.arange(0.,20.,.5):
        grid = np.linspace(start,start+.5,21)
        sol = solve_ivp(rhs,(grid[0],grid[-1]),state,t_eval=grid,rtol=2e-11,atol=3e-13,method='DOP853',max_step=.045)
        if not sol.success:
            raise RuntimeError(sol.message)
        for loga,u in zip(sol.t,sol.y.T,strict=True):
            A = np.exp(loga)
            _,_,X,Y = bg.reference(A)
            alpha = X-1.5*Y-.5*bg.omega/A**3
            cert = model.future_bounds(u[:6], A, alpha, bg.asymptote, u[6])
            if cert:
                return dict(**cert,elapsed_gyr=u[6]*HUBBLE_GYR)
        state = sol.y[:,-1]
    return dict(fate='undecided',elapsed_gyr=HUBBLE_GYR*state[-1])


def run():
    inputs,cases = load_states()
    amp = json.loads((OUT/'background.json').read_text())['control_amplitude']
    original,rolling = Background(),Background(rolling=.02)
    out={}
    for resolved,mass,wit in cases:
        model = PhysicalModel(mass,inputs['center'],resolved)
        field = ComovingField(model)
        q,p = np.array(wit['common_q_mpc']),np.array(wit['common_P_mpc'])
        initial_r = A1*q
        initial_v = original.reference(A1)[0]*initial_r + p/A1
        entry = dict(mass_1e12=mass,early=early_bound(original,field,q,p),transfers={})
        # The diagonal is the registered transfer. The other two combinations
        # change one ingredient at a time and are exploratory diagnostics.
        for kind,bg,d in [('archived',original,.003),('rolling',rolling,amp),
                          ('archived_small_amplitude',original,amp),('rolling_large_amplitude',rolling,.003)]:
            converted = A1*(initial_v-bg.reference(A1)[0]*initial_r)
            branches={}
            for sign,name in [(-1,'negative'),(1,'positive')]:
                end = past_endpoint(bg,sign*d,field,np.r_[q,converted])
                today = np.r_[end[:3],end[:3]+end[3:]]  # H(now)=H0 and a(now)=1
                obs = observables(today,inputs['center'],inputs['observer'],*inputs['position'],inputs['update'])
                fate = future_outcome(bg,model,today)
                branches[name]=dict(delta=sign*d,observables=obs,outcome=fate)
                if kind in ('archived','rolling'):
                    other = rolling if kind=='archived' else original
                    branches[name]['exploratory_outcome_swapping_only_future'] = future_outcome(other,model,today)
                if kind=='archived':
                    dx=np.linalg.norm(today[:3]-wit[name]['group_x_mpc'])
                    dv=np.linalg.norm(H0*today[3:]-wit[name]['group_v_kms'])
                    expected={-1:'retained',1:'escape'}[wit['refined_integrations'][-1]['labels'][int(sign>0)]]
                    if dx>2e-7 or dv>1e-4 or fate['fate']!=expected:
                        raise ArithmeticError(f"Archived common state did not reproduce: {dx} {dv} {fate}")
                    branches[name]['archive_comparison']=dict(position_mpc=dx,velocity_kms=dv)
            entry['transfers'][kind]=branches
        out['resolved_hosts' if resolved else 'central_host']=entry
    return out


if __name__=='__main__':
    result=run()
    (OUT/'orbits.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for case,res in result.items():
        print(case,'early P0 interval',res['early']['cutoffs'][-1]['H0_P0_norm_interval_kms'])
        for kind,arms in res['transfers'].items():
            print(kind,[(b['outcome']['fate'],b['observables']['vhel_kms'],b['observables']['sky_offset_east_north_arcsec']) for b in arms.values()])
