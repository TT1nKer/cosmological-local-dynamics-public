"""Evolve circular-orbit source shells for the two inverse-designed preparations."""
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import roots_legendre

from check_escape_inverse import JG, L, OM, R, ROOT, bump, orbit

K = R**-3
PERIOD = 2*np.pi/OM
BANDS = np.array([.18, .25, .32, .48, .58, .68, .73, .80])
PHASE = 2*np.pi*np.arange(96)/96
DEFICIT = .375


def shell_history(values, x_values, eta, eps, cells, dt, windows):
    """Store the scaled Eulerian mass perturbation for the passages of interest."""
    labels = np.linspace(0, R, cells+1)
    k = K*(1+eta*(1-labels**2/L))
    density_factor = K*(3*(1+eta)-5*eta*labels**2/L)  # M'(a)/a^2
    profile = CubicSpline(x_values, values)
    slope = profile(labels**2, 1) - profile(L, 1)
    rate = -2*OM*slope/density_factor
    h = np.zeros_like(rate)  # r(a,t) = a*[1+epsilon*h(a,t)]
    force = np.zeros_like(rate)
    packets = {}
    minimum_spacing = 1.
    for step in range(max(hi for _, hi in windows)+1):
        displacement = labels*h
        radii = labels+eps*displacement
        spacing = np.min(np.diff(radii))*cells/R
        if spacing <= 0:
            raise ValueError("shell order lost")
        minimum_spacing = min(spacing, minimum_spacing)
        if any(lo <= step <= hi for lo, hi in windows):
            # Invert the ordered shell map. Subtract the equilibrium mass analytically.
            delta = -np.interp(labels, radii, displacement)  # (a(r)-r)/eps
            a = labels + eps*delta
            p3 = a*a + a*labels + labels**2
            p5 = a**4 + a**3*labels + a*a*labels**2 + a*labels**3 + labels**4
            packets[step] = K*delta*((1+eta)*p3-eta*p5/L)
        rate += .5*dt*force
        h += dt*rate
        q = 1+eps*h
        force = h*(q**3+q*q+q+1-k)/q**3
        rate += .5*dt*force
    tables = [np.stack([packets[i] for i in range(lo, hi+1)]) for lo, hi in windows]
    return tables, float(minimum_spacing)


def order_bound(values, x_values, eta, eps, horizon):
    """Evaluate a sufficient continuum order bound, using ordinary floating point."""
    g = CubicSpline(x_values, values)
    left = np.r_[0., x_values[1:-1]]
    right = np.r_[x_values[1:-1], L]
    dx = np.maximum(abs(left-x_values[:-1]), abs(right-x_values[:-1]))
    c3, c2, c1, _ = np.abs(g.c)
    d1 = 3*c3*dx**2+2*c2*dx+c1+abs(g(L,1))
    d2 = 6*c3*dx+2*c2
    den = K*(3-2*eta)
    b = max(2*OM*d1/den)
    ab_prime = max(4*OM*right*(d2/den + d1*5*K*eta/(L*den**2)))
    tube = .0003
    qhi, qlo = 1+tube, 1-tube
    stiffness = (K-(qhi**3+qhi**2+qhi+1))/qhi**3
    excursion = eps*b/np.sqrt(stiffness)
    if excursion >= tube:
        raise ValueError("source energy tube failed")
    curvature = max(abs(12*(k-1)-6*k*q) for k in (K,K*(1+eta))
                    for q in (qlo,qhi))/qlo**5
    rate = curvature*excursion/OM
    jac = 1-excursion - np.exp(rate*horizon)*(eps*ab_prime
          + horizon*2*K*eta*excursion/qlo**3)/OM
    if jac <= 0:
        raise ValueError("continuum ordering bound failed")
    return dict(horizon=horizon, max_scale_excursion=excursion, jacobian_lower_bound=jac,
                max_initial_rate_over_epsilon=b, max_label_rate_derivative_over_epsilon=ab_prime)


def geometry(u, eta):
    p2 = u*L
    phi = -1/R + K*((1+eta)*(p2-L)/2-eta*(p2*p2-L*L)/(4*L))
    def residual(j):
        return orbit(j)[2] - (j/(2*p2) + phi - p2/2)
    j = brentq(residual, 0, JG)
    barrier = orbit(j)[2]
    def transit(h):
        x = p2+h*h
        return 1/np.sqrt(x*(j/(x*p2) - K*(1+eta)+1+K*eta*(x+p2)/(2*L)))
    tau = quad(transit, 0, np.sqrt(L-p2))[0]
    return j, barrier, tau


def follow(table, start, dt_field, dt_orbit, eta, eps, cycle, bands, phases=PHASE, work_edges=None):
    """All tracers move in the Poisson field reconstructed from evolved shell positions."""
    j, barrier, tau = np.array([geometry(u, eta) for u in bands]).T[:, :, None]
    flight = (cycle*PERIOD + phases/OM - tau) - start
    zeros = np.zeros_like(flight)
    vr = -np.sqrt(2*(barrier-eps*DEFICIT+1/R+L/2)-j/L)
    state = np.stack((zeros+R, zeros.copy(), vr+zeros, np.sqrt(j)/R+zeros, zeros.copy()))
    n_radial = table.shape[1]-1
    nstep = int(np.ceil(2.2*np.max(tau)/dt_orbit))
    completed = np.zeros_like(zeros, dtype=bool)
    energy = zeros.copy()
    kick = zeros.copy()

    if work_edges is not None:
        if len(work_edges) < 2 or np.any(np.diff(work_edges) <= 0):
            raise ValueError("work bin edges must increase")
        work_by_bin = np.zeros((*zeros.shape, len(work_edges)-1))
        band_index, clock_index = np.indices(zeros.shape)

    def rhs(t, state, stage_weight):
        x, y, vx, vy, _ = state
        r = np.hypot(x, y)
        rad_coord = np.minimum(r/R, 1.)*n_radial
        ir = np.minimum(rad_coord.astype(int), n_radial-1)
        wr = rad_coord-ir
        time_coord = (flight+t)/dt_field
        it = time_coord.astype(int)
        wt = time_coord-it
        mass0 = table[it, ir]*(1-wr)+table[it, ir+1]*wr
        mass1 = table[it+1, ir]*(1-wr)+table[it+1, ir+1]*wr
        perturb = -((1-wt)*mass0+wt*mass1)/r**3
        # Smoothly extend the static interior force for the fraction of a step
        # past the edge. Its conserved energy there equals the energy at exit.
        force = 1 - K*(1+eta*(1-r*r/L)) + eps*perturb
        power = perturb*(x*vx+y*vy)
        if work_edges is not None:
            # Passive bookkeeping at the four RK stages; boundary bins include
            # the finite-impulse pericentre shift and the last exit substep.
            interval = np.searchsorted(work_edges[1:-1], r)
            work_by_bin[band_index, clock_index, interval] += (~completed)*(dt_orbit/6)*stage_weight*power
        return np.stack((vx, vy, force*x, force*y, power))

    inside = np.zeros_like(zeros, dtype=bool)
    for step in range(nstep):
        t = step*dt_orbit
        k1 = rhs(t, state, 1)
        k2 = rhs(t+dt_orbit/2, state+k1*(dt_orbit/2), 2)
        k3 = rhs(t+dt_orbit/2, state+k2*(dt_orbit/2), 2)
        k4 = rhs(t+dt_orbit, state+k3*dt_orbit, 1)
        state += (~completed)[None, :, :]*(dt_orbit/6)*(k1+2*k2+2*k3+k4)
        now = state[0]**2+state[1]**2 < L
        outgoing = inside & ~now
        if np.any(outgoing):
            x, y, vx, vy, work = state[:, outgoing]
            r2 = x*x+y*y
            if np.any(x*vx+y*vy <= 0):
                raise ValueError("wrong exit branch")
            phi = -1/R + K*((1+eta)*(r2-L)/2-eta*(r2*r2-L*L)/(4*L))
            energy[outgoing] = (vx*vx+vy*vy)/2 + phi-r2/2
            kick[outgoing] = work
        completed |= outgoing
        inside = now
        if np.all(completed):
            break
    if not np.all(completed):
        raise ValueError("comparison requires one completed outward passage per tracer")
    disagreement = (energy>barrier) != (kick>DEFICIT)
    clock = np.exp(-1j*phases)
    harmonic = 2*np.mean(kick*clock, axis=1)
    extra = {}
    if work_edges is not None:
        closure = np.max(abs(work_by_bin.sum(axis=-1)-kick))
        if closure > 1e-10:
            raise ArithmeticError("radial work partition failed to close")
        local = 2*np.mean(work_by_bin*clock[None, :, None], axis=1)
        extra = dict(bin_harmonic_real=local.real.tolist(), bin_harmonic_imag=local.imag.tolist(),
                     bin_closure_error=float(closure))
    return dict(cycle=cycle, **extra, escape_counts=(kick>DEFICIT).sum(axis=1).tolist(),
                locked_kick=kick[:, 0].tolist(), real_first_harmonic=harmonic.real.tolist(),
                imag_first_harmonic=harmonic.imag.tolist(), kicks=kick.tolist(),
                max_scaled_energy_residual=float(np.max(abs((energy-barrier)/eps-(kick-DEFICIT)))),
                energy_classification_disagreements=int(disagreement.sum()))


def linear_prediction(values, x_values, eta, cycle, bands, phases=PHASE):
    """Independent quadrature over initial shell labels and the static transit."""
    g = CubicSpline(x_values, values)
    nodes, weights = roots_legendre(12)
    clock = cycle*PERIOD+phases/OM
    kicks = []
    for u in bands:
        p2 = u*L
        j = geometry(u, eta)[0]
        edges = np.r_[p2, x_values[(x_values > p2) & (x_values < L)], L]
        h_edges = np.sqrt(edges-p2)
        dh = np.diff(h_edges)
        h = (h_edges[:-1,None] + .5*dh[:,None]*(1+nodes)).ravel()
        wh = (.5*dh[:,None]*weights).ravel()
        x = p2+h*h
        intermediate = p2+(.5*h[:,None]*(1+nodes))**2
        transit_integrand = 1/np.sqrt(intermediate*(j/(intermediate*p2)
                            -K*(1+eta)+1+K*eta*(intermediate+p2)/(2*L)))
        tau = .5*h*(transit_integrand @ weights)
        freq = np.sqrt(K*(1+eta*(1-x/L))-4)
        # g' da = dG/dx * 2h dh for G(x)=g(sqrt(x)).
        spectrum = -4*OM*wh*h*(g(x, 1)-g(L, 1))*np.sin(freq*tau)/freq
        kicks.append(spectrum @ np.cos(freq[:,None]*clock))
    return np.array(kicks)


def run_case(pair, eta, eps, cells, dt, dt_orbit, cycles, bands=BANDS, phases=PHASE):
    tau = np.array([geometry(u, eta)[2] for u in bands])
    windows = [(int(np.floor((c*PERIOD-max(tau))/dt))-1,
                int(np.ceil(((c+1)*PERIOD + 2.2*max(tau))/dt))+3) for c in cycles]
    out = []
    for values in pair["profiles"]:
        tables, spacing = shell_history(np.array(values), np.array(pair["radius"])**2,
                                       eta, eps, cells, dt, windows)
        epochs = []
        for table, (lo, _), c in zip(tables, windows, cycles):
            data = follow(table, lo*dt, dt, dt_orbit, eta, eps, c, bands, phases)
            pred = linear_prediction(values, np.array(pair["radius"])**2, eta, c, bands, phases)
            data["predicted_escape_counts"] = (pred > DEFICIT).sum(axis=1).tolist()
            data["max_linear_work_error"] = float(np.max(abs(pred-data["kicks"])))
            if data["energy_classification_disagreements"] or data["max_scaled_energy_residual"] > 1e-6:
                raise ArithmeticError("outgoing mechanical energy and integrated work disagree")
            if data["max_linear_work_error"] > .025:
                raise ArithmeticError("shell dynamics disagree with linear work prediction")
            epochs.append(data)
        bound = order_bound(values, np.array(pair["radius"])**2, eta, eps,
                            max(hi for _,hi in windows)*dt)
        out.append(dict(min_sampled_jacobian=spacing, order_bound=bound, epochs=epochs))
    return dict(eta=eta, epsilon=eps, shells=cells, source_step=dt, tracer_step=dt_orbit,
                bands=bands.tolist(), phases=len(phases), modes=out)


def plot_counts(pair, cases, window_test):
    x = np.array(pair["radius"])**2
    focus = 2
    epoch_grid = np.arange(1, 26)
    fig, axes = plt.subplots(1, 2, figsize=(8.9, 3.4), sharex=True, sharey=True,
                             layout="constrained")
    for ax, case in zip(axes, cases):
        for i, (g, color) in enumerate(zip(pair["profiles"], ["#197377", "#ba4e31"])):
            counts = [int(np.sum(linear_prediction(g, x, case["eta"], cycle,
                          BANDS[focus:focus+1]) > DEFICIT)) for cycle in epoch_grid]
            ax.plot(epoch_grid, counts, color=color, label=f"Preparation {i+1}")
            samples = case["modes"][i]["epochs"]
            ax.scatter([e["cycle"] for e in samples], [e["escape_counts"][focus] for e in samples],
                       facecolor="white", edgecolor=color, zorder=4, s=42)
        if case["eta"] == window_test["eta"]:
            for mode, color in zip(window_test["modes"], ["#197377", "#ba4e31"]):
                ax.scatter([e["cycle"] for e in mode["epochs"]],
                           [e["escape_counts"][0]*96/window_test["phases"] for e in mode["epochs"]],
                           facecolor="white", edgecolor=color, marker="s", s=36, zorder=5, clip_on=False)
        ax.axhline(33, color="0.45", lw=.9, ls="--", label="Uniform model")
        ax.set(title=f"Central density increase {100*case['eta']:g}%", xlabel="Reference cycles since impulse",
               xlim=(.3,25.7), ylim=(0,50))
    axes[0].set_ylabel("Escapes per 96 launches")
    axes[0].legend(loc="lower left", frameon=False, fontsize=8)
    fig.savefig(ROOT/"figures/live_escape_modes.png", dpi=180)
    plt.close(fig)


def main():
    src = ROOT/"results/escape_inverse/checks.json"
    pair = json.loads(src.read_text())["ambiguities"][-1]
    target = [bump(BANDS, .25, .18)+sgn*.75*bump(BANDS, .73, .18) for sgn in (1,-1)]
    cases = []
    for cfg in [(0., 1e-5, 600, .003, .001, [1]),
                (0., 1e-5, 1200, .0015, .0005, [1, 12]),
                (.05, 1e-5, 600, .003, .001, [1, 12]),
                (.05, 1e-5, 1200, .0015, .0005, [1, 12]),
                (.025, 1e-5, 1200, .0015, .0005, [1, 12, 24])]:
        case = run_case(pair, *cfg)
        cases.append(case)
        for n, mode in enumerate(case["modes"]):
            print(cfg[:3], n+1, round(mode["min_sampled_jacobian"], 5), [
                (e["cycle"], e["escape_counts"], round(max(abs(np.array(e["locked_kick"])-target[n])),3),
                 e["energy_classification_disagreements"]) for e in mode["epochs"]], flush=True)
    dest = ROOT/"results/live_escape_modes"
    dest.mkdir(exist_ok=True)
    forecast = json.loads((dest/"forecast.json").read_text())
    observed = cases[-1]
    if not (forecast["eta"] == observed["eta"] and forecast["bands"] == observed["bands"]
            and forecast["phases"] == observed["phases"] and forecast["deficit"] == DEFICIT):
        raise ValueError("forecast and experiment differ")
    differences = []
    for i, mode in enumerate(observed["modes"]):
        for epoch in mode["epochs"]:
            predicted = forecast["predicted_counts"][str(epoch["cycle"])][i]
            differences.extend(np.array(epoch["escape_counts"])-predicted)
    forecast_check = dict(compared=len(differences), exact=int(np.sum(np.array(differences) == 0)),
                          largest_count_difference=int(np.max(np.abs(differences))))
    windows = json.loads((dest/"window_forecast.json").read_text())
    window_test = run_case(pair, windows["eta"], windows["epsilon"], 1200, .0015, .0005,
                           [17,25], np.array([windows["band"]]),
                           2*np.pi*np.arange(windows["phases"])/windows["phases"])
    for mode in window_test["modes"]:
        print("Window test", [(e["cycle"], e["escape_counts"][0], max(e["kicks"][0]))
                              for e in mode["epochs"]])
    (dest/"checks.json").write_text(json.dumps(dict(deficit=DEFICIT, window_test=window_test,
        target_kicks=[a.tolist() for a in target], forecast_check=forecast_check,
        cases=cases),indent=2)+"\n")
    plot_counts(pair, cases[-2:], window_test)
    print("Forecast against live orbits", forecast_check)


if __name__ == "__main__":
    main()
