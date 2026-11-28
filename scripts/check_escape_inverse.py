"""Recover a coherent radial oscillation from simulated first-pass escape counts."""
import io
import json
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.linalg import solve_triangular
from scipy.optimize import brentq
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parents[1]
R = 0.4
L = R**2
W = np.sqrt(R**-3 - 1)
OM = np.sqrt(R**-3 - 4)
SG = brentq(lambda s: s*(s+R)**2 - 1, 0.6, 1)
JG = SG - SG**4


def orbit(j):
    saddle = brentq(lambda s: s - s**4 - j, 4**(-1/3), 1)
    barrier = -0.5/saddle - saddle**2
    f = barrier + 1.5/R
    total = f + np.sqrt(f*f - W*W*j)
    return j/total, total/W**2, barrier


def orbit_at(y):
    j = brentq(lambda j: orbit(j)[0] - y, 0, JG)
    return j, *orbit(j)[1:]


def profile(x):
    u = x/L
    return (1-u)**3*(0.42 + 1.5*np.exp(-((u-0.38)/0.13)**2))


def time_integral(y, z, g, order=200):
    nodes, weights = roots_legendre(order)
    tau = np.arcsin(np.sqrt((L-y)/(z-y)))/W
    t = 0.5*tau*(1 + nodes)
    return OM*tau*np.dot(weights, g(y+(z-y)*np.sin(W*t)**2)*np.cos(OM*t))


def matrix(edges):
    """Product integration for a constant potential in each squared-radius cell."""
    n = len(edges)-1
    op = np.zeros((n, n))
    nodes, weights = roots_legendre(14)
    for i, y in enumerate(edges[:-1]):
        _, z, _ = orbit_at(y)
        # h = sqrt(x-y) removes the Abel singularity exactly.
        bounds = np.sqrt(edges[i:]-y)
        width = np.diff(bounds)
        h = bounds[:-1, None] + 0.5*width[:, None]*(1+nodes)
        angle = np.arcsin(h/np.sqrt(z-y))
        smooth = (OM/W)*np.cos(OM/W*angle)/np.sqrt(z-y-h*h)
        op[i, i:] = width*(smooth @ weights)
    return op


def relative(a, b):
    return float(np.linalg.norm(a-b)/np.linalg.norm(b))


def recover(executable, cells, phases, eps, dt):
    edges = np.linspace(0.04**2, L, cells+1)
    mid = (edges[:-1]+edges[1:])/2
    geometry = [orbit_at(y) for y in edges[:-1]]
    lines = [f"{eps} {dt} {phases}"]
    lines.extend(f"{j:.17g} {b:.17g}" for j, _, b in geometry)
    run = subprocess.run([executable], input="\n".join(lines)+"\n",
                         capture_output=True, check=True, text=True)
    rows = np.loadtxt(io.StringIO(run.stdout))
    # Only a deficit bracket and its two counts are received from the simulator.
    amp = np.sqrt(2)*np.mean(rows[:, :2], axis=1)
    op = matrix(edges)
    recovered = solve_triangular(op, amp)
    exact = np.array([time_integral(y, z, profile)
                      for y, (_, z, _) in zip(edges[:-1], geometry)])
    truth = profile(mid)
    return dict(cells=cells, phases=phases, epsilon=eps, time_step=dt,
                radial_relative_l2=relative(recovered, truth),
                amplitude_relative_l2=relative(amp, exact),
                exact_data_radial_relative_l2=relative(solve_triangular(op, exact), truth),
                true_peak_radius=float(np.sqrt(mid[truth.argmax()])),
                recovered_peak_radius=float(np.sqrt(mid[recovered.argmax()])),
                cell_mid_radius=np.sqrt(mid).tolist(), input_J=[j for j,_,_ in geometry],
                quartile_brackets_and_counts=rows.tolist(), true_profile=truth.tolist(),
                recovered_profile=recovered.tolist())


def bump(u, center, radius):
    t = (u-center)/radius
    result = np.zeros_like(t)
    inside = abs(t) < 1
    result[inside] = np.exp(1-1/(1-t[inside]**2))
    return result


def ambiguity(cells):
    edges = np.linspace(0, L, cells+1)
    u = edges[:-1]/L
    a, b = bump(u, 0.25, 0.18), 0.75*bump(u, 0.73, 0.18)
    mid = (edges[:-1]+edges[1:])/2
    profiles = solve_triangular(matrix(edges), np.column_stack((a+b, a-b))).T
    # Verify off grid using continuous interpolants and a time-domain integral.
    sample = L*(np.arange(151)+0.415)/151
    amplitudes = []
    for g in profiles:
        interpolant = CubicSpline(mid, g)
        amplitudes.append(np.array([time_integral(y, orbit_at(y)[1], interpolant)
                                    for y in sample]))
    p, m = amplitudes
    return dict(cells=cells, profile_distance_up_to_sign=min(
                    relative(profiles[1], profiles[0]), relative(-profiles[1], profiles[0])),
                offgrid_max_abs_modulus_difference=float(max(abs(abs(p)-abs(m)))),
                offgrid_max_signed_difference=float(max(abs(p-m))),
                offgrid_max_error_from_target=float(max(abs(p-bump(sample/L, .25, .18)
                                                            -.75*bump(sample/L, .73, .18)))),
                radius=np.sqrt(mid).tolist(), profiles=profiles.tolist(),
                test_pericentre=np.sqrt(sample).tolist(), amplitudes=[p.tolist(), m.tolist()])


def phase_test(pair, pericentre_fraction_squared):
    """Direct Cartesian dynamics for the two reconstructed, signed potentials."""
    xgrid = np.array(pair["radius"])**2
    y = pericentre_fraction_squared*L
    j, z, barrier = orbit_at(y)
    tau = np.arcsin(np.sqrt((L-y)/(z-y)))/W
    deficit, eps, n = .375, 1e-5, 96
    # The first clock is aligned to static pericentre. Others span the full cycle.
    phase = 2*np.pi*np.arange(n)/n - OM*tau
    speed = np.sqrt(2*(barrier-eps*deficit + 1/R + L/2)-j/L)
    start = np.repeat([[R], [0.], [-speed], [np.sqrt(j)/R], [0.]], n, axis=1)
    tests = []
    for values in pair["profiles"]:
        g = np.asarray(values)
        # Local Hermite slopes preserve the exactly zero outer cells.
        mode = CubicHermiteSpline(xgrid, g, np.gradient(g, xgrid))
        derivative = mode.derivative()

        def rhs(t, state):
            a, b, va, vb, _ = state.reshape(5, n)
            x = a*a + b*b
            radius = np.maximum(np.sqrt(x), R)
            angle = OM*t + phase
            force = 1-radius**-3 - 2*eps*np.sin(angle)*derivative(np.minimum(x, L))
            work = OM*np.cos(angle)*mode(np.minimum(x, L))
            return np.stack((va, vb, force*a, force*b, work)).ravel()

        end = 2.25*tau
        sol = solve_ivp(rhs, (0, end), start.ravel(), method="DOP853", rtol=2e-10,
                        atol=2e-12, max_step=tau/32, t_eval=np.linspace(0, end, 257))
        if not sol.success:
            raise RuntimeError(sol.message)
        a, b, va, vb, work = sol.y.reshape(5, n, -1)
        inside = a*a + b*b < L
        if not np.all((inside[:, :-1] & ~inside[:, 1:]).sum(axis=1) == 1):
            raise RuntimeError("first exit unresolved")
        r = np.hypot(a[:, -1], b[:, -1])
        assert np.all(r > R) and np.all(a[:, -1]*va[:, -1]+b[:, -1]*vb[:, -1] > 0)
        excess = (work[:, -1]-deficit)*eps
        final_energy = (va[:, -1]**2+vb[:, -1]**2)/2 - 1/r - r*r/2
        if not np.array_equal(excess > 0, final_energy > barrier):
            raise RuntimeError("disagreement between energy and integrated work")
        tests.append(dict(escaped=int(sum(excess>0)), locked_phase_escapes=bool(excess[0]>0),
                          locked_outgoing_energy_above_barrier=float(excess[0]),
                          max_energy_work_mismatch=float(max(abs(final_energy-barrier-excess)))))
    return dict(pericentre=np.sqrt(y), J=j, deficit=deficit, epsilon=eps, phases=n, modes=tests)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/"simulate")
        subprocess.run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
                        str(ROOT/"scripts/simulate_escape_counts.cpp"), "-o", exe], check=True)
        runs = [recover(exe, *args) for args in [
            (16, 128, 0.0004, 0.002), (32, 128, 0.0004, 0.002),
            (32, 128, 0.0004, 0.001), (32, 128, 0.0001, 0.001),
            (32, 512, 0.0001, 0.001)]]
    pairs = [ambiguity(k) for k in [64, 128, 256]]
    final, pair = runs[-1], pairs[-1]
    tagged = [phase_test(pair, u) for u in [.25, .73]]
    outcomes = [[m["locked_phase_escapes"] for m in trial["modes"]] for trial in tagged]
    if outcomes != [[True, True], [True, False]]:
        raise RuntimeError("phase discrimination failed")
    if final["radial_relative_l2"] >= .07 or pair["offgrid_max_abs_modulus_difference"] >= .01:
        raise RuntimeError("reconstruction or independent ambiguity check failed")
    res = ROOT/"results/escape_inverse"
    res.mkdir(parents=True, exist_ok=True)
    (res/"checks.json").write_text(json.dumps(dict(grazing_J=JG, grazing_saddle=SG,
        reconstructions=runs, ambiguities=pairs, phase_test=tagged), indent=2)+"\n")
    fig, ax = plt.subplots(1, 3, figsize=(11.3, 3.4), layout="constrained")
    rad = np.linspace(0.04, R, 400)
    ax[0].plot(rad, profile(rad**2), color="black", label="Input profile")
    ax[0].plot(final["cell_mid_radius"], final["recovered_profile"], "o", ms=3,
               color="#147c81", label="From escape counts")
    ax[0].set(xlabel="Radius", ylabel="Potential perturbation", title="Coherent radial profile")
    ax[0].legend(frameon=False, fontsize=8)
    for k, color in enumerate(["#117a80", "#bd512e"]):
        ax[1].plot(pair["radius"], pair["profiles"][k], color=color, label=f"Mode {k+1}")
        ax[2].plot(pair["test_pericentre"], np.abs(pair["amplitudes"][k]), color=color,
                   ls="--" if k else "-", label=f"Mode {k+1}")
    ax[1].set(xlabel="Radius", ylabel="Signed potential perturbation", title="Two distinct interiors")
    ax[2].set(xlabel="Closest approach", ylabel="Absolute work amplitude",
              title="Same leading escape counts")
    for a in ax[1:]:
        a.legend(frameon=False, fontsize=8)
    fig.savefig(ROOT/"figures/escape_inverse.png", dpi=170)
    print(tagged)
    for row in runs:
        print(*(row[k] for k in ["cells","phases","epsilon","time_step","radial_relative_l2",
                                 "amplitude_relative_l2","exact_data_radial_relative_l2",
                                 "true_peak_radius","recovered_peak_radius"]))
    for row in pairs:
        print(*(row[k] for k in ["cells","profile_distance_up_to_sign",
              "offgrid_max_abs_modulus_difference","offgrid_max_error_from_target",
              "offgrid_max_signed_difference"]))


if __name__ == "__main__":
    main()
