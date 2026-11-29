"""Plot the same applied tide in two hosts and the three escape thresholds."""

import json
from math import cos, pi, tau

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from check_tidal_escape import (
    KEPLER, ISOCHRONE, OUT, ROOT, cartesian_rhs, parabolic_tide, parabolic_time,
)


def orbit_trace(host, area):
    end, width = parabolic_time(2), 0.02
    segments = [
        (0, end, parabolic_tide, 180),
        (end, end + width, lambda t: area / width * (1 - cos(tau * (t - end) / width)), 20),
        (end + width, 4 * tau, lambda t: 0.0, 340),
    ]
    state = [1, 0, 0, 1]
    times, radii = [], []
    for start, stop, tide, samples in segments:
        step = solve_ivp(lambda t, z: cartesian_rhs(z, host, tide(t)), (start, stop), state,
                         method="DOP853", rtol=2e-12, atol=4e-14,
                         t_eval=np.linspace(start, stop, samples))
        if not step.success:
            raise RuntimeError(step.message)
        times.extend(step.t / tau)
        radii.extend(np.hypot(*step.y[:2]))
        state = step.y[:, -1]
    return times, radii


def main():
    data = json.loads((OUT / "verification.json").read_text())
    example = data["cartesian"]["circle"][1]
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left"})
    fig, (tracks, thresholds) = plt.subplots(1, 2, figsize=(10, 3.65),
                                             gridspec_kw={"width_ratios": [1.3, 1]},
                                             layout="constrained")
    for host, name, color in [(KEPLER, "Point mass", "#176478"),
                              (ISOCHRONE, "Isochrone sphere", "#a54117")]:
        t, radii = orbit_trace(host, example["finishing_area"])
        tracks.plot(t, radii, color=color, lw=2.3, label=name)
    end = example["duration"] / tau
    tracks.axvspan(0, end, color="#e6edf0", zorder=-1)
    tracks.text(0.04, 0.84, "Tide on", transform=tracks.transAxes, color="#455860")
    tracks.text(end / 4 + 0.025, 0.84, "Tide off", transform=tracks.transAxes, color="#455860")
    tracks.legend(frameon=False, loc="upper left", ncol=2, fontsize=9, handlelength=1.5)
    tracks.set(xlabel="Time in initial orbital periods", ylabel="Radius / initial radius",
               xlim=(0, 4), ylim=(0, None), title="Same circular orbit, same external tide")

    names = ["Point mass", "Isochrone sphere", "Plummer sphere"]
    vals = [data["thresholds"][name]["mass_integral"] for name in ("kepler", "isochrone", "plummer")]
    thresholds.barh([2, 1, 0], vals, height=0.40, color=["#176478", "#a54117", "#647680"])
    thresholds.axvline(0.8, color="#282b30", ls="--", lw=1.2)
    thresholds.text(0.81, 2.52, "Applied 0.80", fontsize=9)
    for row, val in zip([2, 1, 0], vals):
        thresholds.text(val + 0.025, row, f"{val:.3f}", va="center", fontsize=9)
    thresholds.set(yticks=[2, 1, 0], yticklabels=names, ylim=(-0.55, 2.85), xlim=(0, 1.56),
                   xlabel=r"Minimum integrated tidal strength / $\Omega_0$",
                   title="Escape thresholds")
    fig.savefig(ROOT / "figures" / "kepler_tidal_escape.png", dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    main()
