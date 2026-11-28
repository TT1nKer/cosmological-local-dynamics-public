"""Compare the frozen displacement forecast to independent live-source integrations."""
import argparse
import gzip
from hashlib import sha256
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ellipk

from check_equilibrium_windows import A2, B4, BAND, ETA, L, P, R, ROOT, eccentricity
from check_live_escape_modes import linear_prediction
from predict_escape_response import DEFICIT, PHASES, TMP

DEST = ROOT / "results/escape_response_dynamics"
LIVE = ROOT / "tmp/equilibrium_escape_windows"
ARCHIVE = DEST / "verification.json.gz"
MODEL_RUNS = [f"fine_{s:g}{suffix}" for s in (.01, .025, .03) for suffix in ("", "_locked")]
MODEL_RUNS += ["fine_0.02", "coarse_0"]
LIVE_RUNS = [f"{level}_A_0.025_sheet_scan" for level in ("fine", "radial", "combined", "refined")]
LIVE_RUNS += [f"{level}_control_0.025_sheet_scan" for level in ("fine", "refined")]


def read(path):
    return json.loads(path.read_bytes())


def pack():
    archive = {
        "linear": {key: read(TMP / (key + ".json")) for key in MODEL_RUNS},
        "nonlinear": {key: read(LIVE / (key + ".json")) for key in LIVE_RUNS},
    }
    archive["radial_work"] = read(LIVE / "fine_A_0.025_sheet_scan_bins24.json")
    payload = json.dumps(archive, separators=(",", ":")).encode()
    ARCHIVE.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))


def quiet(rows):
    return [r["cycle"] for r in rows if r["escapes"] == 0]


def values(rows, key):
    return np.array([r[key] for r in rows])


def compare(rows, forecast):
    work = values(rows, "work")
    delta = work - values(forecast, "work")
    counts = values(rows, "escapes")
    classified = work > DEFICIT
    np.testing.assert_array_equal(classified.sum(axis=1), counts)
    np.testing.assert_allclose(work.max(axis=1), values(rows, "peak"), rtol=0, atol=2e-15)
    return dict(quiet=quiet(rows), counts_17_25=counts[[16, 24]].tolist(),
                peak_per_window=work.max(axis=1).tolist(), counts=counts.tolist(),
                rms_work_error=float(np.sqrt(np.mean(delta**2))),
                rms_work_relative=float(np.linalg.norm(delta)/np.linalg.norm(work)),
                max_abs_work_error=float(abs(delta).max()),
                max_peak_error=float(np.max(abs(work.max(axis=1)-values(forecast, "peak")))),
                phase_disagreements=int(np.sum(classified != (values(forecast,"work") > DEFICIT))),
                max_energy_residual=float(max(r["energy_check"] for r in rows)))


def phasors(rows):
    measures = []
    for row in rows:
        work = np.asarray(row["work"])
        phasor = 2*np.mean(work*np.exp(-1j*PHASES))
        local = np.array(row["harmonic_real"]) + 1j*np.array(row["harmonic_imag"])
        np.testing.assert_allclose(local.sum(), phasor, atol=1e-12)
        total = abs(local).sum()
        measures.append(dict(cycle=row["cycle"], sum_of_magnitudes=float(total),
                             net=float(abs(phasor)), surviving_fraction=float(abs(phasor)/total),
                             mean=float(np.mean(work)), residual=row["harmonic_max_residual"]))
    return measures


def free_frequency(sigma, guiding_radii):
    e = eccentricity(sigma)*(1-guiding_radii**2/L)
    x_minus = guiding_radii**2*(1-e)**2
    x_third = 2*A2/B4-2*guiding_radii**2*(1+e*e)
    m = 4*guiding_radii**2*e/(x_third-x_minus)
    return np.pi*np.sqrt(.5*B4*(x_third-x_minus))/ellipk(m)


def make_figure(forecast, observed, mechanism, empirical):
    fig = plt.figure(figsize=(9.4, 6.5), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=[2.55, 1])
    top = fig.add_subplot(grid[0, 0])
    detail = fig.add_subplot(grid[0, 1])
    bottom = fig.add_subplot(grid[1, :])
    t = np.arange(1,29)
    top.plot(t, values(forecast, "peak"), color="#135877", lw=1.9, label="2.5% frozen prediction")
    for level, marker in (("fine", "o"), ("refined", "+")):
        top.plot(t, observed[f"{level}_A_0.025_sheet_scan"]["peak_per_window"], marker, ms=5,
                 mfc="none", alpha=.85, label=f"Nonlinear, {level} grid")
    top.axhline(DEFICIT, color=".32", ls="--", lw=1.1, label="Escape threshold")
    top.set_ylabel("Peak work / impulse")
    top.legend(frameon=False, ncol=2, fontsize=9)
    top.set_xlabel("Reference window")
    labels = ["Prediction", "Fine", "Radial", "Combined", "Refined"]
    peaks = [forecast[14]["peak"]] + [observed[f"{level.lower()}_A_0.025_sheet_scan"]["peak_per_window"][14]
                                      for level in labels[1:]]
    detail.axvline(DEFICIT, color=".32", ls="--", lw=1.1)
    detail.scatter(peaks, np.arange(len(labels)), c=["#135877"]+["#9d4b24"]*4, s=27)
    detail.set_yticks(np.arange(len(labels)), labels, fontsize=9)
    detail.set_ylim(4.6, -.6)
    detail.set_title("Window 15", fontsize=11, loc="left")
    detail.set_xlabel("Peak work / impulse")
    detail.set_xlim(min(peaks)-.0018, max(peaks)+.0018)
    detail.spines[["top","right","left"]].set_visible(False)
    detail.tick_params(axis="y", length=0)
    configurations = (("fine_0.01","1%"), ("extra_0.025","2.5%"), ("fine_0.03","3%"),
                      ("fine_0.025_locked","2.5%, fixed deposition radii"))
    for key, label in configurations:
        bottom.plot(t, values(mechanism[key]["harmonics"], "surviving_fraction"),
                    "--" if key.endswith("locked") else "-", lw=1.8, label=label)
    bottom.plot(t, empirical["surviving_fraction"], "o", ms=3.4, color="#522551",
                mfc="none", label="2.5%, nonlinear radial work")
    bottom.set_ylabel("Net / summed local amplitudes")
    bottom.set_xlabel("Reference window after the impulse")
    bottom.legend(frameon=False, ncol=2, fontsize=9)
    for ax in (top, bottom):
        ax.grid(axis="y", alpha=.22)
        ax.spines[["right", "top"]].set_visible(False)
        ax.set_xlim(1,28)
    fig.savefig(ROOT / "figures/escape_response_dynamics.png", dpi=185)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package", action="store_true")
    if p.parse_args().package:
        pack()
    registration = read(DEST / "forecast.json")
    raw = gzip.decompress((DEST / registration["signed_work_file"]).read_bytes())
    assert sha256(raw).hexdigest() == registration["sha256_uncompressed"]
    forecast = json.loads(raw)["epochs"]
    for row, frozen in zip(forecast, registration["epochs"], strict=True):
        assert all(row[key] == value for key, value in frozen.items())
    with gzip.open(ARCHIVE) as f:
        archive = json.load(f)
    runs = archive["nonlinear"]
    observed = {key: compare(data["epochs"], forecast) for key, data in runs.items()
                if data["mode"] == "A"}
    for run in runs.values():
        assert run["sigma"] == .025 and len(run["epochs"]) == 28
        assert all(len(row["work"]) == len(PHASES) for row in run["epochs"])
    controls = {}
    for level in ("fine", "refined"):
        rows = runs[f"{level}_control_0.025_sheet_scan"]["epochs"]
        controls[level] = dict(max_abs_work=float(abs(values(rows, "work")).max()),
                               max_abs_work_15=float(abs(np.array(rows[14]["work"])).max()))
        assert controls[level]["max_abs_work"] < .1*DEFICIT and quiet(rows) == list(range(1,29))
    mechanism = {}
    for key, data in (archive["linear"] | {"extra_0.025": {"epochs": forecast}}).items():
        rows = data["epochs"]
        minimum = min(rows, key=lambda r:r["peak"])
        mechanism[key] = dict(quiet=quiet(rows), minimum_peak_cycle=minimum["cycle"], harmonics=phasors(rows))
    # Apply the old one-dimensional analytic cold work integral to all 10,752 clocks.
    pair = read(ROOT / "results/escape_inverse/checks.json")["ambiguities"][-1]
    cold = archive["linear"]["coarse_0"]["epochs"]
    expected = np.vstack([linear_prediction(pair["profiles"][0], np.square(pair["radius"]),
                         ETA, row["cycle"], BAND, PHASES)[0] for row in cold])
    cold_error = values(cold, "work")-expected
    assert np.max(abs(cold_error)) < .003
    # Algebraic diagnostic: interchange amplitudes and phases across widths at fixed clock.
    bins = {}
    for key in ("fine_0.01", "fine_0.025", "fine_0.03"):
        rows = archive["linear"][key]["epochs"]
        bins[key] = values(rows, "harmonic_real") + 1j*values(rows, "harmonic_imag")
    hybrids = {}
    for key in ("fine_0.025", "fine_0.03"):
        reference, warm = bins["fine_0.01"], bins[key]
        hybrids[key] = {}
        for name, amplitudes, phases in (("warm_phases", reference, warm), ("warm_amplitudes", warm, reference)):
            net = abs((abs(amplitudes)*np.exp(1j*np.angle(phases))).sum(axis=1))
            hybrids[key][name] = int(np.argmin(net)+1)
    partition = archive["radial_work"]["epochs"]
    np.testing.assert_array_equal(values(partition, "work"),
                                  values(runs["fine_A_0.025_sheet_scan"]["epochs"], "work"))
    local = values(partition, "harmonic_real") + 1j*values(partition, "harmonic_imag")
    empirical_total = 2*np.mean(values(partition, "work")*np.exp(-1j*PHASES), axis=1)
    np.testing.assert_allclose(local.sum(axis=1), empirical_total, atol=1e-12)
    local_sum = abs(local).sum(axis=1)
    empirical = dict(surviving_fraction=(abs(empirical_total)/local_sum).tolist(),
                     sum_of_magnitudes=local_sum.tolist(), net_amplitude=abs(empirical_total).tolist(),
                     max_bin_closure_error=float(values(partition, "bin_closure_error").max()))
    grid = np.linspace(0,R,10001)
    freq_shift = free_frequency(.03, grid) / free_frequency(.01, grid) - 1
    analytic = dict(max_abs_fractional_frequency_shift=float(abs(freq_shift).max()),
                    fractional_shift_at_p=float((free_frequency(.03, P)/free_frequency(.01, P))-1))
    analytic["cold_quadrature_max_error"] = float(abs(cold_error).max())
    analytic["cold_quadrature_rms_error"] = float(np.sqrt(np.mean(cold_error**2)))
    baseline = registration["secondary_variance_interpolation"]
    benchmark = {}
    for key, summary in observed.items():
        counts = np.array(summary["counts"])
        benchmark[key] = {name:float(abs(values(pred, "escapes")-counts).mean())
                          for name, pred in (("dynamics",forecast),("variance_interpolation",baseline))}
    result = dict(nonlinear_radial_work=empirical, observed=observed, unforced_controls=controls, hybrid_minimum_cycles=hybrids, mechanism=mechanism,
                  bare_orbit_check=analytic, mean_absolute_count_error=benchmark)
    (DEST / "checks.json").write_text(json.dumps(result, indent=2) + "\n")
    make_figure(forecast, observed, mechanism, empirical)
    print("Quiet windows and counts at 17/25")
    for key, row in observed.items():
        print(key, row["quiet"], row["counts_17_25"], row["rms_work_error"])
    print("control", controls, "bare orbits", analytic, "counts", benchmark)


if __name__ == "__main__":
    main()
