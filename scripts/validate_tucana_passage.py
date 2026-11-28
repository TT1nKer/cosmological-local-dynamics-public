"""Independent checks of the astrometry, the limiting orbits and the quoted mass brackets."""
import json

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, roots_hermitenorm

from read_escape_edge_astrometry import equatorial_basis_galactic
from tucana_moving_hosts import SUN_V, SUN_X
from tucana_passage import G, K, KPC_OVER_KMS_GYR, M_CAP, OUT, obs_values


def sightline_checks(data, bounds):
    """Use the older Cartesian transformation, two arbitrary tangents and a common boost."""
    host = data["M31"]
    h = equatorial_basis_galactic(*host["center_deg"])
    rng = np.random.default_rng(72614)
    rows = {}
    for name, row in data["galaxies"].items():
        axes = equatorial_basis_galactic(*row["center_deg"])
        d, east, north, los, hd, host_los = obs_values(row, host)[0]
        v = np.array([los, K*d*east, K*d*north]) @ axes
        b = bounds["six_HST"][name]["nominal_B_kms"]
        host_v = host_los*h[0] + rng.normal(0, 300, (64, 2)) @ h[1:]
        boost = rng.normal(0, 500, (64, 3))
        residual = np.max(abs(((v+boost)-(host_v+boost)) @ h[0] - b))
        assert residual < 2e-7
        # Choosing both free tangents to match the dwarf attains the norm floor.
        closest = host_los*h[0] + (h[1:] @ v) @ h[1:]
        assert abs(np.linalg.norm(v-closest) - abs(b)) < 2e-7
        tab = np.array(row["published_galactocentric_xyz_vxyz"])
        dx = np.max(abs((d*axes[0]+SUN_X)-tab[:3]))
        dv = np.max(abs((v+SUN_V)-tab[3:]))
        sep = np.linalg.norm(d*axes[0]-hd*h[0])
        assert dx < 3 and dv < 1
        rows[name] = dict(max_projection_error_kms=residual, table3_max_xyz_error_kpc=dx,
                          table3_max_vxyz_error_kms=dv, from_sky_M31_separation_kpc=sep,
                          table2_M31_separation_kpc=row["published_D_m31_kpc"][0])
    return rows


def gaussian_projection_quantile(row, host, rho, probability):
    """Integrate the exact normal distribution conditional on heliocentric distance."""
    mean, sigma = obs_values(row, host)
    h = equatorial_basis_galactic(*host["center_deg"])[0]
    los, east, north = equatorial_basis_galactic(*row["center_deg"]) @ h
    nodes, weights = roots_hermitenorm(48)
    distance = mean[0]+sigma[0]*nodes
    mu = los*mean[3]-mean[5]+K*distance*(east*mean[1]+north*mean[2])
    variance = ((los*sigma[3])**2+sigma[5]**2+(K*distance)**2 *
                ((east*sigma[1])**2+(north*sigma[2])**2+2*rho*east*north*sigma[1]*sigma[2]))
    def cdf(x):
        return weights @ ndtr((x-mu)/np.sqrt(variance))/np.sqrt(2*np.pi)
    return brentq(lambda x: cdf(x)-probability, -300., 500.)


def time_to_turn(r, p, a, mass):
    """Integrate dr/|v_r| with a change of variable regular at either turning point."""
    angle = np.arctan2(np.sqrt(max(0., a-r)), np.sqrt(max(0., r-p)))
    integral = quad(lambda phi: a*np.cos(phi)**2+p*np.sin(phi)**2, 0., angle)[0]
    return np.sqrt(2*(a+p)/(G*mass))*integral  # kpc per km/s


def projected_range(radius, p, a, mass, eta_abs, sine):
    angular = np.sqrt(2*G*mass*a*p/(a+p))
    inward = np.sqrt(max(0., 2*G*mass*(a-radius)*(radius-p)/(a+p)))/radius
    return eta_abs*inward + np.array([-1., 1.])*sine*angular/radius


def scalar_return_max(radius, b, mass, age, eta_abs, sine):
    """Independent continuous search using radial time quadrature at fixed pericenter."""
    deadline = age/KPC_OVER_KMS_GYR
    def elapsed(p, a):
        return time_to_turn(b,p,a,mass)+time_to_turn(radius,p,a,mass)
    if elapsed(0., radius)>deadline:
        return None
    pmax = b if elapsed(b,radius)<=deadline else brentq(lambda p: elapsed(p,radius)-deadline, 0, b)
    def component(p):
        # z resolves a near-present turnaround without subtracting epoch-sized times.
        def gap(z):
            return elapsed(p, radius*(1+z*z))-deadline
        z = 0. if gap(0.)>=0 else brentq(gap,0,10,xtol=1e-13)
        return projected_range(radius,p,radius*(1+z*z),mass,eta_abs,sine)[1]
    grid = np.linspace(0, pmax, 91)
    values = np.array([component(p) for p in grid])
    i = np.argmax(values)
    interval = grid[[max(i-1,0),min(i+1,len(grid)-1)]]
    fitted = minimize_scalar(lambda p: -component(p), bounds=interval, method="bounded",
                             options={"xatol": 1e-10})
    return max(values.max(), -fitted.fun)


def trajectory(state, time, mass, events=None):
    def acceleration(t, y):
        return np.r_[y[2:], -G*mass*y[:2]/np.linalg.norm(y[:2])**3]
    sol = solve_ivp(acceleration, (0., time), state, method="DOP853", rtol=2e-12,
                    atol=2e-11, events=events)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def outbound_and_fall(nominal, b):
    radius = nominal["R_kpc"]
    vt = nominal["outbound_transverse_floor_kms"]
    mass = nominal["outbound_mass_floor_msun"]
    state = [radius,0.,0.,vt]
    a = .5*(radius+b)
    half_period = np.pi*np.sqrt(a**3/(G*mass))
    peri = np.linalg.norm(trajectory(state, half_period, mass).y[:2,-1])
    mlow = .99*mass
    a_low = 1/(2/radius-vt*vt/(G*mlow))
    below = np.linalg.norm(trajectory(state,np.pi*np.sqrt(a_low**3/(G*mlow)),mlow).y[:2,-1])
    assert abs(peri-b)<1e-6 and below>b
    def at_aperture(t, y):
        return np.linalg.norm(y[:2])-b
    at_aperture.terminal = True
    at_aperture.direction = -1
    fall = trajectory([radius,0.,0.,0.],30/KPC_OVER_KMS_GYR,M_CAP,events=at_aperture)
    time = fall.t_events[0][0]*KPC_OVER_KMS_GYR
    assert abs(time-nominal["return_lookback_floor_gyr"])<1e-8
    return dict(apocenter_to_pericenter_kpc=peri, with_one_percent_less_mass_kpc=below,
                radial_drop_to_aperture_gyr=time)


def verify_witness(nominal, b, case, age):
    radius, eta, sine = nominal["R_kpc"], abs(nominal["eta"]), nominal["sin_angle"]
    mass = case["necessary_mass_interval_msun"][1]
    w = case["returning_witness_at_upper_mass"]
    a, p = w["feasible_comparison_apocenter_kpc"], w["feasible_comparison_pericenter_kpc"]
    vr = np.sqrt(max(0.,2*G*mass*(a-b)*(b-p)/(a+p)))/b
    vt = np.sqrt(2*G*mass*a*p/(a+p))/b
    tau = time_to_turn(b,p,a,mass)+time_to_turn(radius,p,a,mass)
    last = trajectory([b,0.,vr,vt],tau,mass).y[:,-1]
    r = np.linalg.norm(last[:2])
    u = last[:2] @ last[2:]/r
    transverse = abs(last[0]*last[3]-last[1]*last[2])/r
    maximum = -eta*u+sine*transverse
    minimum = -eta*u-sine*transverse
    assert u<=0 and abs(r-radius)<1e-5 and tau*KPC_OVER_KMS_GYR<=age+1e-7
    assert minimum<=nominal["B_kms"]<=maximum and abs(maximum-w["lower_kms"])<1e-5
    independent = scalar_return_max(radius,b,mass,age,eta,sine)
    assert w["lower_kms"]-1e-5<=independent<=w["upper_kms"]+1e-5
    return dict(mass_msun=mass, pericenter_kpc=p, apocenter_kpc=a, elapsed_gyr=tau*KPC_OVER_KMS_GYR,
                endpoint_radius_error_kpc=r-radius, endpoint_radial_kms=u, orientation_range_kms=[minimum,maximum],
                independent_optimized_projection_kms=independent)


def historical_geometry():
    host = equatorial_basis_galactic(10.684,41.269)
    tuc = equatorial_basis_galactic(340.456,-64.419)
    m33 = equatorial_basis_galactic(23.462,30.660)
    sun = np.array([-8.29,0.,0.])
    sky_tuc = 887*tuc[0]+sun
    sky_host = 770*host[0]+sun
    sky_m33 = 794*m33[0]+sun
    listed = np.array([470.99,-652.71,-362.36])
    m33_delta_v = np.array([44.34,90.95,125.10])-np.array([34.99,-123.82,-17.02])
    pole = np.cross(sky_m33-sky_host,m33_delta_v)
    pole /= np.linalg.norm(pole)
    def plane_offset(pos):
        dr = pos-sky_host
        return np.degrees(np.arcsin(abs(dr @ pole)/np.linalg.norm(dr)))
    vhost = np.array([-301.,K*770*.049,K*770*(-.038)]) @ host
    predicted = 1000*(tuc[1:] @ vhost)/(K*887)
    assert np.max(abs(sky_tuc-listed[[0,2,1]]))<.2
    assert abs(plane_offset(sky_tuc)-6.6)<.1
    assert np.max(abs(predicted-[20.6,-75.4]))<.03
    return dict(source="https://arxiv.org/html/2207.02229", from_table1_xyz_kpc=sky_tuc.tolist(),
                as_printed_table2_xyz_kpc=listed.tolist(), from_table1_separation_kpc=np.linalg.norm(sky_tuc-sky_host),
                printed_separation_kpc=np.linalg.norm(listed-sky_host), from_table1_plane_offset_deg=plane_offset(sky_tuc),
                printed_plane_offset_deg=plane_offset(listed), comoving_predicted_pm_uasyr=predicted.tolist())


def main():
    def read(name):
        return json.loads((OUT/f"{name}.json").read_text())
    data, bounds, returns = (read(k) for k in ("measurements","bounds","return_envelope"))
    output = dict(six_cartesian=sightline_checks(data,bounds), historical_tables=historical_geometry(),
                  comparison_trajectories={}, conditional_gaussian={})
    target, host = data["galaxies"]["Tucana"], data["M31"]
    for name, case in bounds["scenarios"].items():
        row = target.copy()
        if name in ("long_distance","both_updates"):
            row["D_kpc"] = data["alternative_tucana"]["D_kpc"]
        if name in ("new_spectroscopy","both_updates"):
            row["vlos_kms"] = data["alternative_tucana"]["vlos_kms"]
        checks = {}
        for rho in (-1.,0.,1.):
            integrated = gaussian_projection_quantile(row,host,rho,.05)
            difference = integrated-case["uncertainty"][str(rho)]["B_kms"]["p05"]
            assert abs(difference)<.12
            checks[str(rho)] = dict(p05_kms=integrated, quadrature_minus_sobol_kms=difference)
        output["conditional_gaussian"][name] = checks
        nominal = case["nominal"]
        out = outbound_and_fall(nominal,returns["aperture_kpc"])
        out["returning"] = {}
        for key, window in returns["scenarios"][name].items():
            age = float(key)
            cap = scalar_return_max(nominal["R_kpc"],returns["aperture_kpc"],M_CAP,age,
                                    abs(nominal["eta"]),nominal["sin_angle"])
            enclosure = window["return_cap"]
            if cap is None:
                assert not enclosure["feasible"]
            else:
                assert enclosure["lower_kms"]-1e-5<=cap<=enclosure["upper_kms"]+1e-5
            out["returning"][key] = dict(independent_cap_at_four_trillion_kms=cap,
                mass_endpoint_orbit=verify_witness(nominal,returns["aperture_kpc"],window,age))
        output["comparison_trajectories"][name] = out
    (OUT/"validation.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    print("Checked six Cartesian states, twelve quantiles and twelve timed mass-endpoint orbits.")


if __name__=="__main__":
    main()
