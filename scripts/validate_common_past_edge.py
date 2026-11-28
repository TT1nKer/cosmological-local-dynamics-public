"""Independently propagate And XVIII common-history witnesses in physical coordinates."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from check_group_flow_3d import NEIGHBORS
from local_group_neighbors import EQ_TO_GAL

BASE = Path(__file__).resolve().parents[1] / "results/escape_edge"
H0, G, OM, OL = 70., 4.30091e-9, .3, .7
HUBBLE_GYR = 977.79222 / H0


def clock(a):
    return 2 * np.arcsinh(np.sqrt(OL / OM) * a ** 1.5) / (3 * np.sqrt(OL))


START, END, NOW = map(clock, (.3, .9, 1.))
ELL = np.pi / (END - START)


def cosmology(t, amplitude):
    ref = (np.sqrt(OM / OL) * np.sinh(1.5 * np.sqrt(OL) * t)) ** (2/3)
    expansion = np.sqrt(OM / ref**3 + OL)
    acceleration = OL - .5 * OM / ref**3
    if START < t < END:
        sine, cosine = np.sin(ELL*(t-START)), np.cos(ELL*(t-START))
        log_offset = amplitude * sine**4
        first = 4 * amplitude * ELL * sine**3 * cosine
        second = 4 * amplitude * ELL**2 * (3*sine**2*cosine**2 - sine**4)
        return ref, ref*np.exp(log_offset), acceleration + 2*expansion*first + second + first**2
    return ref, ref, acceleration


class PhysicalModel:
    def __init__(self, mass, center, resolved=False):
        self.center, self.resolved = np.asarray(center), resolved
        locations, masses = [], []
        for longitude, latitude, distance, source_mass in NEIGHBORS.values():
            lon, lat = np.deg2rad([longitude, latitude])
            ray = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
            locations.append(distance*ray-center)
            masses.append(source_mass)
        self.xyz = np.array(locations)
        self.mu = G * mass * 1e12 / H0**2
        self.ext = G * np.array(masses) / H0**2

    def rhs(self, t, state, amplitude):
        r, v = state[:3], state[3:]
        ref, a, alpha = cosmology(t, amplitude)
        # Source positions follow a(t). Their cores are comoving in the past and
        # fixed physical lengths in the future. Source masses grow as a_ref until today.
        scale, growth = (a, ref) if t < NOW else (1., 1.)
        core, ext_core = .12 * scale, .22 * scale
        source = a*self.xyz
        diff = source - r
        def kernel(displacements):
            norms = np.einsum('ij,ij->i', displacements, displacements)
            return displacements / (norms + ext_core**2)[:, None]**1.5
        tides = self.ext @ (kernel(diff)-kernel(source))
        central = -self.mu * r / (r @ r + core**2)**1.5
        if self.resolved:
            offset = self.center*(a if t < NOW else np.exp(-2*(t-NOW)))
            shifts = np.stack([offset-r,-offset-r])
            central = .5*self.mu*np.sum(shifts/(np.sum(shifts**2,axis=1)+core**2)[:,None]**1.5,axis=0)
        return np.r_[v, alpha*r + growth*(central + tides)]

    def certificate(self, state, t):
        _, a, alpha = cosmology(t, 0.)
        return self.future_bounds(state, a, alpha, OL, t-NOW)

    def future_bounds(self, state, a, alpha, alpha_limit, elapsed):
        """Require nondecreasing alpha <= alpha_limit and H/H0 >= sqrt(alpha_limit)."""
        rvec, v = state[:3], state[3:]
        r = np.linalg.norm(rvec)
        d = a*np.linalg.norm(self.xyz, axis=1)
        offset = np.exp(-2*elapsed)*self.center if self.resolved else np.zeros(3)
        cdist = np.linalg.norm(offset)
        host_bound = self.mu/(r-cdist)**2 if r>cdist else np.inf
        inward = host_bound + sum(2*self.ext/(3*np.sqrt(3)*.22**2) + self.ext/d**2)
        if v @ rvec > 0 and alpha*r > inward:
            return dict(fate="escape", radius_mpc=r, radial_acceleration_lower_H0sq_mpc=alpha*r-inward)
        # For r<b the differential neighbor acceleration is <=2*b*sum(mu/(d-b)^3).
        # The time integral I bounds both its work and angular impulse. With
        # C=mu/core+alpha_limit*b^2/2, d sqrt(2(E+C))/ds <= |tidal acceleration|.
        barrier_radius = (self.mu/alpha_limit)**(1/3)
        b = np.linspace(.35,1.35,501)*barrier_radius
        b = b[(b>r) & (b<min(d))]
        if not len(b):
            return None
        impulse = 2*b/(3*np.sqrt(alpha_limit)) * np.sum(self.ext/(d[None,:]-b[:,None])**3,axis=1)
        energ = .5*(v@v) - self.mu / np.hypot(r,.12) - .5*alpha*r**2
        c = self.mu/.12 + .5*alpha_limit*b**2
        lim = .5*(np.sqrt(2*(energ+c))+impulse)**2-c
        angular = np.maximum(0.,np.linalg.norm(np.cross(rvec,v))-b*impulse)
        barrier = -.5*alpha_limit*b**2 - self.mu/np.hypot(b,.12) + .5*(angular/b)**2
        if self.resolved:
            radii = np.linalg.norm(np.stack([rvec-offset,rvec+offset]),axis=1)
            energ = .5*(v@v)-.5*self.mu*np.sum(1/np.hypot(radii,.12))-.5*alpha*r*r
            angular = np.maximum(0.,np.linalg.norm(np.cross(rvec,v))-b*(impulse+.5*self.mu*cdist/.12**3))
            barrier = -.5*alpha_limit*b*b-self.mu/np.hypot(np.maximum(b-cdist,0.),.12)+.5*(angular/b)**2
            source_work = 2*self.mu*cdist/(3*np.sqrt(3)*.12**2)
            lim = energ+source_work+impulse*np.sqrt(np.maximum(0.,2*(barrier+c)))
        margin = barrier-lim
        i = np.argmax(margin)
        if margin[i] > 1e-9:
            return dict(fate="retained", radius_mpc=r, enclosing_barrier_mpc=b[i],
                        energy_margin_kms2=margin[i]*H0**2)
        return None


def integrate(model, state, amplitude):
    spans = [(START, END, 'Radau'), (END, NOW, 'Radau'), (NOW, NOW+15., 'DOP853')]
    pieces = []
    for t0, t1, method in spans:
        sol = solve_ivp(model.rhs, (t0,t1), state, args=(amplitude,), method=method,
                        rtol=3e-12, atol=3e-14, dense_output=True,
                        max_step=.035 if method=='Radau' else .065)
        if not sol.success:
            raise RuntimeError(sol.message)
        pieces.append(sol.sol)
        state = sol.y[:,-1]
    return pieces


def observables(state, center, observer, alpha_deg, dec_deg, update):
    r, v = state[:3]+center, H0*state[3:]-observer
    d = np.linalg.norm(r)
    ray = EQ_TO_GAL.T @ (r/d)
    lon, lat = np.arctan2(ray[1],ray[0]), np.arctan2(ray[2],np.hypot(*ray[:2]))
    east = np.array([-np.sin(lon),np.cos(lon),0.])
    north = np.cross(ray,east)
    v_eq = EQ_TO_GAL.T @ v
    vlos = v_eq @ ray
    ref = update['distances'][0]
    err = ref['distance_error_minus_mpc'] if d<ref['distance_mpc'] else ref['distance_error_plus_mpc']
    offset_e = np.rad2deg(np.arctan2(np.sin(lon-np.deg2rad(alpha_deg)),np.cos(lon-np.deg2rad(alpha_deg))))*3600*np.cos(lat)
    offset_n = (np.rad2deg(lat)-dec_deg)*3600
    return dict(distance_mpc=d, vhel_kms=vlos,
                predicted_pmra_pmdec_masyr=(np.array([east,north]) @ v_eq / (4740.4704635*d)).tolist(),
                ra_dec_deg=[np.rad2deg(lon)%360,np.rad2deg(lat)],
                sky_offset_east_north_arcsec=[offset_e,offset_n],
                distance_sigma=(d-ref['distance_mpc'])/err, vhel_sigma=(vlos-update['vhel_kms'])/update['vhel_error_kms'])


def validate(mass, witness, center, observer, position, update, record_trajectory, resolved=False):
    model = PhysicalModel(mass, center, resolved)
    q, p = np.array(witness['common_q_mpc']), np.array(witness['common_P_mpc'])
    initial_r = .3*q
    initial_v = np.sqrt(OM/.3**3+OL)*initial_r + p/.3
    state = np.r_[initial_r, initial_v]
    data = dict(mass_1e12=mass, initial_group_r_mpc=initial_r.tolist(), initial_group_v_kms=(H0*initial_v).tolist())
    for branch, amplitude in [('negative',-.003),('positive',.003)]:
        early, late, future = integrate(model, state, amplitude)
        today = late(NOW)
        obs = observables(today,center,observer,*position,update)
        ref = witness[branch]
        drift_r = np.linalg.norm(today[:3]-ref['group_x_mpc'])
        drift_v = np.linalg.norm(H0*today[3:]-ref['group_v_kms'])
        cert = None
        for elapsed in np.arange(0,15.0001,.025):
            cert = model.certificate(future(NOW+elapsed),NOW+elapsed)
            if cert:
                cert['elapsed_gyr'] = elapsed*HUBBLE_GYR
                break
        ref_label = witness['refined_integrations'][-1]['labels'][int(amplitude>0)]
        if cert is None or cert['fate'] != {-1:'retained',1:'escape'}[ref_label] or drift_r>1e-7 or drift_v>1e-4:
            raise ArithmeticError(f"{branch=} {mass=} {drift_r=} {drift_v=} {cert=}")
        horizon = np.array([0,25,50,75,100,125,150,175,200])
        radial = np.linalg.norm(future(NOW+horizon/HUBBLE_GYR)[:3],axis=0)
        data[branch] = dict(observables=obs, difference_from_comoving_solver=dict(position_mpc=drift_r,velocity_kms=drift_v),
                            outcome=cert, sampled_radii=dict(time_gyr=horizon.tolist(), radius_mpc=radial.tolist()))
        if record_trajectory:
            times = np.r_[np.linspace(START,END,60,endpoint=False),np.linspace(END,NOW,12,endpoint=False),
                          np.linspace(NOW,NOW+100/HUBBLE_GYR,201)]
            states = np.column_stack((early(times[times<END]),late(times[(times>=END)&(times<NOW)]),future(times[times>=NOW])))
            data[branch]['trajectory'] = dict(time_gyr=((times-NOW)*HUBBLE_GYR).tolist(),
                                               group_r_mpc=np.linalg.norm(states[:3],axis=0).tolist())
    return data


def main():
    past = json.loads((BASE/'common_past.json').read_text())
    fixed = past['fixed_measurement_mass_search']
    field = json.loads((BASE/'history_field.json').read_text())
    update = json.loads((BASE/'edge_updates.json').read_text())['targets']['Andromeda XVIII']
    center = np.array(field['barycenter_mpc'])
    observer = np.array(field['observer_velocity_kms'])
    pos = past['matched_sky']['center_icrs_deg']
    summary = dict(target='Andromeda XVIII', scale_factor_start=.3, hubble_time_gyr=HUBBLE_GYR,
                   method='Independent direct physical acceleration with analytic a double-dot/a, variable physical Plummer cores and masses before today, fixed afterward. Radau then DOP853 integrate forward directly from the stored common phase point. The adaptive solver and future certificate implementation do not call the original orbit propagators.',
                   interpretation='Chosen, unobserved initial state. These are conditional existence examples in the specified force model. The shared initial velocities, potential, and alternative cosmic history are not measured.',
                   observations=dict(center_source=past['matched_sky']['center_source'],center_icrs_deg=pos,
                                     centroid_sigma_arcsec_per_axis=past['matched_sky']['centroid_error_per_coordinate_arcsec'],
                                     distance=update['distances'][0],vhel_kms=update['vhel_kms'],vhel_error_kms=update['vhel_error_kms'],
                                     proper_motion=update['proper_motion']),
                   certificates='Escape: positive radial velocity and a lower bound on radial acceleration positive for all larger radii and later times. Retention: positive gap between the radial effective-energy barrier and upper mechanical-energy bound, including all remaining tidal work and torques, built by bounding the time derivative of sqrt(2(E+C)).',
                   short_distance_mass_search=[])
    for row in past['short_distance_mass_search']:
        if row['witness']:
            summary['short_distance_mass_search'].append(validate(row['central_mass_1e12'],row['witness'],center,observer,pos,update,False))
    summary['fixed_measurement_mass_search']=validate(fixed['mass_1e12'],fixed['witness'],center,observer,pos,update,True)
    pair = json.loads((BASE/'resolved_hosts.json').read_text())
    summary['resolved_hosts'] = [validate(run['mass_1e12'],run['details'],center,observer,pos,update,False,True)
                                 for run in pair['witnesses']]
    out = BASE/'common_past_validation.json'
    out.write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    for row in [*summary['short_distance_mass_search'],summary['fixed_measurement_mass_search']]:
        print(row['mass_1e12'],[(row[k]['outcome']['fate'],row[k]['outcome']['elapsed_gyr'],row[k]['difference_from_comoving_solver']) for k in ('negative','positive')])


if __name__=='__main__':
    main()
