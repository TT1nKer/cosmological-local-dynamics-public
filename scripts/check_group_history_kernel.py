"""First-order sensitivity to any matched past scale-factor profile in the radial model.

At fixed terminal radius the initial comoving position adjusts, and the initial
momentum is zero. Let (u,v) be the derivative of (q,P) with respect to this
initial position along the reference orbit. The Wronskian u*dP-v*dq cancels
the homogeneous perturbation. Its two boundary values are 0 and u(T)*dP(T).
The resulting kernel is checked by nonlinear forward shooting.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_bvp, solve_ivp

from fit_observed_group_flow import observations, sky_unit
from group_flow_orbits import B, G, OL, OM, cosmic_time

OUT = Path(__file__).resolve().parents[1] / "results/group_flow/time_kernel.json"
H0 = 70.
MASS = 1.9834e12  # Rounded central excess mass in the primary fit.
MU = G * MASS / H0**2
AMPLITUDE = .003
TI, TS, TE, TF = cosmic_time(np.array([.1, .3, .9, 1.]))


def scale(t):
    return (np.sqrt(OM / OL) * np.sinh(B * t))**(2 / 3)


def profile(t, kind):
    x = np.clip((t - TS) / (TE - TS), 0, 1)
    base = np.sin(np.pi * x)**4
    if kind == "registered":
        return base
    if kind == "sign_changing":
        maximum = 2 * (5 / 6)**2.5 / np.sqrt(6)
        return base * np.sin(2 * np.pi * x) / maximum
    raise ValueError(kind)


def response(r, projection):
    mesh = np.linspace(TI, TF, 110)

    def rhs(t, state):
        q, momentum, u, v = state
        return np.array([momentum / scale(t)**2, -MU / q**2,
                         v / scale(t)**2, 2 * MU * u / q**3])

    def boundary(start, end):
        return np.array([start[1], end[0] - r, start[2] - 1, start[3]])

    guess = np.zeros((4, len(mesh)))
    guess[0] = r + (TF - mesh) * MU**(1 / 3)
    guess[2] = 1
    sol = solve_bvp(rhs, boundary, mesh, guess, tol=2e-9, max_nodes=12000)
    if not sol.success:
        raise RuntimeError(sol.message)
    u_final = sol.y[2, -1]
    t = np.linspace(TS, TE, 4097)
    q, momentum, u, v = sol.sol(t)
    # Perturbing log(a) by h adds (-2P/a², +mu/q²) h to the evolution.
    kernel = H0 * projection * (u * MU / q**2 + 2 * v * momentum / scale(t)**2) / u_final
    abs_integral = AMPLITUDE * simpson(abs(kernel), x=t)
    coarse = AMPLITUDE * simpson(abs(kernel[::2]), x=t[::2])
    pulse = {kind: AMPLITUDE * simpson(kernel * profile(t, kind), x=t)
             for kind in ("registered", "sign_changing")}
    # Record kernel sign changes to distinguish alternating sensitivity from weak amplitude.
    cross = np.flatnonzero(np.signbit(kernel[:-1]) != np.signbit(kernel[1:]))
    zeroes = []
    for i in cross:
        root = t[i] - kernel[i] * (t[i+1] - t[i]) / (kernel[i+1] - kernel[i])
        zeroes.append(float(scale(root)))
    abs_weighted = AMPLITUDE * simpson(abs(kernel) * profile(t, "registered"), x=t)
    return dict(radius_mpc=r, projection=projection, initial_q_mpc=sol.y[0, 0],
                envelope_kms=abs_integral, quadrature_difference_kms=abs(abs_integral-coarse),
                pulse_linear_kms=pulse, registered_abs_weighted_kms=abs_weighted,
                kernel_zeroes_reference_a=zeroes, kernel_samples_kms_per_H0t=kernel[::64].tolist())


def forward_shoot(targets, q_guess, projection, amplitude, kind):
    """Solve all independent trajectories together by forward DOP853 and Newton shooting."""
    q_init = q_guess.copy()
    for _ in range(8):
        state = np.array([q_init, np.zeros_like(q_init), np.ones_like(q_init), np.zeros_like(q_init)])
        for left, right in [(TI, TS), (TS, TE), (TE, TF)]:
            def rhs(t, state):
                q, p, u, v = state.reshape(4, -1)
                ref = scale(t)
                a = ref * np.exp(amplitude * profile(t, kind))
                force = MU * ref / a
                return np.array([p / a**2, -force / q**2, v / a**2, 2 * force * u / q**3]).ravel()
            ivp = solve_ivp(rhs, (left, right), state.flatten(), method="DOP853",
                            rtol=2e-12, atol=2e-13, max_step=.02)
            if not ivp.success:
                raise RuntimeError(ivp.message)
            state = ivp.y[:, -1].reshape(4, -1)
        error = state[0] - targets
        if np.max(abs(error)) < 1e-12:
            return H0 * projection * (targets + state[1])
        q_init -= error / state[2]
    raise RuntimeError("Failed to shoot to the observed distances")


def rms(values):
    return float(np.mean(np.asarray(values)**2)**.5)


def main():
    rows, m31 = observations()
    center = .5 * m31["distance_mpc"] * sky_unit(m31["l_deg"], m31["b_deg"])
    units = sky_unit([row["l_deg"] for row in rows], [row["b_deg"] for row in rows])
    pos = units * np.array([row["distance_mpc"] for row in rows])[:, None] - center
    rs = np.linalg.norm(pos, axis=1)
    projections = np.einsum("ij,ij->i", units, pos) / rs
    results = [dict(name=row["name"], **response(r, proj)) for row, r, proj in zip(rows, rs, projections)]
    q0 = np.array([x["initial_q_mpc"] for x in results])
    baseline = forward_shoot(rs, q0, projections, 0., "registered")
    summary = {}
    for shape in ("registered", "sign_changing"):
        plus = forward_shoot(rs, q0, projections, AMPLITUDE, shape) - baseline
        minus = forward_shoot(rs, q0, projections, -AMPLITUDE, shape) - baseline
        half = AMPLITUDE / 2
        central_half = (forward_shoot(rs, q0, projections, half, shape) -
                        forward_shoot(rs, q0, projections, -half, shape))
        linear = np.array([x["pulse_linear_kms"][shape] for x in results])
        central = (plus-minus) / 2
        fd_error = max(abs(central_half-linear))
        if fd_error > 4e-7:
            raise ValueError(f"{shape} fixed-endpoint linear kernel differs from rescaled finite difference by {fd_error}")
        summary[shape] = dict(linear_rms_kms=rms(linear), nonlinear_plus_rms_kms=rms(plus),
                              max_linear_minus_nonlinear_plus_kms=max(abs(plus-linear)),
                              max_centered_derivative_error_times_amplitude_kms=max(abs(central-linear)),
                              max_half_step_derivative_error_times_amplitude_kms=fd_error)
        for row, hi, lo in zip(results, plus, minus):
            row.setdefault("nonlinear_plus_minus_kms", {})[shape] = [hi, lo]
    envelopes = [x["envelope_kms"] for x in results]
    summary.update(envelope_rms_kms=rms(envelopes), envelope_max_kms=max(envelopes),
                   envelope_min_kms=min(envelopes),
                   max_quadrature_difference_kms=max(x["quadrature_difference_kms"] for x in results),
                   n_kernel_changes_sign=sum(bool(x["kernel_zeroes_reference_a"]) for x in results))
    out = dict(
        scope="Post-protocol first-order envelope at the 32 measured locations for one cold radial central mass model, omitting all neighbors. The envelope allows a different optimal profile per tracer. It bounds every shared profile to first order and is not a rigorous finite-amplitude bound.",
        parameters=dict(mass_msun=MASS, H0=H0, Omega_m=OM, amplitude=AMPLITUDE, support_reference_a=[.3,.9],
                        terminal_radius="present measured distance about MW/M31 midpoint", growth="M(t)=M0*a_ref(t)"),
        kernel="d(v_los)=integral K(t)*dlog(a(t)) dt with t in H0 units. K=H0*(n.rhat)*(u*mu/q^2+2*v*P/a_ref^2)/u(T); u'=v/a_ref^2, v'=2*mu*u/q^3, u(ti)=1,v(ti)=0. P(ti)=0, q(T)=observed radius.",
        recorded_kernel_times_H0t=np.linspace(TS,TE,65).tolist(),
        checks="Radial boundary value collocation and Simpson quadrature checked against independent nonlinear DOP853 Newton shooting at both signs and two amplitudes. The sign-changing pulse is sin^4(pi*x)*sin(2*pi*x), normalized to peak absolute 1. Includes no nuisance refit, distance uncertainty or present observer dipole change.",
        summary=summary, rows=results)
    OUT.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(json.dumps(summary,indent=2))


if __name__ == "__main__":
    main()
