"""Audit signed predictions, all window boundaries and live radial work for the new kick."""
import argparse
import gzip
import hashlib
import json

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from check_equilibrium_windows import DEFICIT, EPS, P, PHASES, R, ROOT, dm, impulse_at_radius
from freeze_escape_reversal import PRIMARY, WIDTHS, boundaries, write_gz
from reverse_escape_profile import DEST, coefficients_for, fractional_rate
from reverse_escape_tangent import CACHE

LIVE = ROOT/"tmp/equilibrium_escape_windows"


def read(path):
    return json.loads(path.read_bytes())


def signed(rows):
    return np.array([row["work"] for row in rows])


def package():
    runs = {}
    for level, widths in (("fine", WIDTHS), ("combined", WIDTHS), ("refined", PRIMARY)):
        for sigma in widths:
            tag = f"{level}_reversal_{sigma:g}_sheet_scan" + ("_bins24" if level=="fine" else "")
            runs[tag] = read(LIVE/(tag+".json"))
    for sigma in WIDTHS:
        key = f"fine_control_{sigma:g}_sheet_scan"
        runs[key] = read(LIVE/(key+".json"))
    for sigma in PRIMARY:
        key = f"refined_control_{sigma:g}_sheet_scan"
        runs[key] = read(LIVE/(key+".json"))
    key = "combined_coarse_candidate_0.03_sheet_scan"
    runs[key] = read(LIVE/(key+".json"))
    ablations = {f"{s:g}":read(CACHE/f"final_fine_{s:g}_locked.json") for s in (.01,.03)}
    write_gz(DEST/"verification.json.gz", dict(live=runs, locked=ablations))


def partition(rows):
    bins = np.array([r["harmonic_real"] for r in rows])+1j*np.array([r["harmonic_imag"] for r in rows])
    z = 2*np.mean(signed(rows)*np.exp(-1j*PHASES), axis=1)
    np.testing.assert_allclose(bins.sum(axis=1),z,atol=1e-11)
    return dict(net=abs(z).tolist(), local=abs(bins).sum(axis=1).tolist(),
                fraction=(abs(z)/abs(bins).sum(axis=1)).tolist())


def profile_energy():
    r = np.linspace(0,R,16385)
    coeff = coefficients_for("reversal")
    u = r*fractional_rate((r/R)**2,coeff)
    old = r*impulse_at_radius(r,"A")/EPS
    energies = [np.trapezoid(v**2*dm(r),r) for v in (u,old)]
    assert abs(energies[0]/energies[1]-1)<2e-8
    return dict(specific_kinetic_increment=.5*EPS**2*energies[0],
                original_kinetic_increment=.5*EPS**2*energies[1],
                peak_radial_speed=float(abs(u).max()*EPS))


def plot(forecast, observations):
    fig = plt.figure(figsize=(10, 6.5), constrained_layout=True)
    gs = fig.add_gridspec(2,2, width_ratios=[1.15,1])
    curves = fig.add_subplot(gs[:,0])
    profile = fig.add_subplot(gs[0,1])
    timing = fig.add_subplot(gs[1,1])
    cycles = np.arange(1,29)
    colors = ["#273e75","#12796f","#b84e17"]
    for s,color in zip(PRIMARY,colors):
        key = f"{s:g}"
        pred = forecast[key]["peaks"]
        live = observations[f"refined_reversal_{key}_sheet_scan"]["peaks"]
        curves.plot(cycles, pred, color=color, label=f"{100*s:g}%")
        curves.plot(cycles, live, "o", ms=3.4, mfc="none", color=color)
    curves.axhline(DEFICIT, color=".25", ls=":", lw=1.3, label="Escape threshold (0.375)")
    curves.plot([], [], "-",color=".3",label="Frozen forecast")
    curves.plot([], [], "o",mfc="none",ms=4,color=".3",label="Nonlinear")
    curves.legend(frameon=False, fontsize=9)
    curves.set(xlabel="Window after impulse",ylabel="Peak work / impulse",xlim=(.6,28.4))
    r = np.linspace(0,R,801)
    rate = fractional_rate((r/R)**2, coefficients_for("reversal"))
    profile.axhline(0,color=".6", lw=.9)
    profile.plot(r/R, r*rate,color="#723953")
    profile.axvline(P/R, color=".45", ls=":", lw=1, label="Tracer pericentre")
    profile.legend(frameon=False,fontsize=8,loc="upper left")
    profile.set(xlabel="Radius / cluster radius",ylabel="Radial kick / impulse",xlim=(0,1))
    for y,s in enumerate(WIDTHS):
        key=f"{s:g}"
        row = observations[f"combined_reversal_{key}_sheet_scan"]
        pred = forecast[key]
        for offset, data, color, style in ((.10,pred,"#8c8c8c","--"),(-.10,row,"#126962","-")):
            for start,end in data["intervals"]:
                timing.plot([start-.45,end+.45],[y+offset,y+offset],style,color=color,lw=2.3)
    timing.plot([], [], "--", color="#8c8c8c",label="Predicted quiet")
    timing.plot([], [], "-", color="#126962",label="Nonlinear quiet")
    timing.set(yticks=np.arange(len(WIDTHS)), yticklabels=[f"{s*100:g}%" for s in WIDTHS],
               xlabel="Window after impulse",ylabel="Stellar dispersion",xlim=(1,28))
    timing.set_ylim(-.55,len(WIDTHS)-.22)
    timing.legend(frameon=False,fontsize=8,loc="upper left")
    for ax in (curves,profile,timing):
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.15)
    fig.savefig(ROOT/"figures/escape_reversal.png",dpi=185)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", action="store_true")
    if parser.parse_args().package:
        package()
    forecast=read(DEST/"forecast.json")
    raw=gzip.decompress((DEST/"forecast_work.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest()==forecast["sha256_uncompressed_signed"]
    assert hashlib.sha256((DEST/"profile.json").read_bytes()).hexdigest()==forecast["sha256_profile"]
    predicted=json.loads(raw)
    for s, run in predicted.items():
        assert boundaries(run["epochs"])==forecast["primary_forecast"][s]
    # The direct tangent propagation and the design superposition are numerically
    # separate calculations. This checks the sign, normalization and basis order.
    with np.load(DEST/"basis_response.npz") as basis:
        composite = np.einsum("i,istp->stp", coefficients_for("reversal"), basis["high"])
    endpoint_direct = np.array([signed(predicted[key]["epochs"]) for key in ("0.01","0.03")])
    superposition_error = float(np.max(abs(composite-endpoint_direct)))
    assert superposition_error < 1e-8
    data=json.loads(gzip.decompress((DEST/"verification.json.gz").read_bytes()))
    observations,controls={},{}
    for tag,run in data["live"].items():
        rows=run["epochs"]
        w=signed(rows)
        assert w.shape==(28,384) and run["epsilon"]==EPS
        np.testing.assert_array_equal((w>DEFICIT).sum(axis=1),[r["escapes"] for r in rows])
        np.testing.assert_allclose(w.max(axis=1),[r["peak"] for r in rows],atol=1e-14)
        assert max(r["energy_check"] for r in rows)<1e-6
        if run["mode"]=="control":
            controls[tag]=float(abs(w).max())
            assert controls[tag]<DEFICIT*.1
            continue
        result=boundaries(rows)
        if run["mode"]=="reversal":
            s=f"{run['sigma']:g}"
            delta=w-signed(predicted[s]["epochs"])
            result["relative_rms_work_error"]=float(np.linalg.norm(delta)/np.linalg.norm(w))
            result["label_disagreements"]=int(((w>DEFICIT)!=(signed(predicted[s]["epochs"])>DEFICIT)).sum())
            if "harmonic_real" in rows[0]:
                result["radial_partition"]=partition(rows)
        observations[tag]=result
    by_level = {}
    for level, widths in (("fine", WIDTHS), ("combined", WIDTHS), ("refined", PRIMARY)):
        rows = [observations[f"{level}_reversal_{s:g}_sheet_scan" +
                             ("_bins24" if level=="fine" else "")] for s in widths]
        edges = {}
        for name in ("closure", "reopening", "trough"):
            sequence = [row[name] for row in rows]
            complete = all(n is not None for n in sequence)
            edges[name] = dict(windows=sequence,
                               hot_minus_cool=(sequence[-1]-sequence[0]
                                               if None not in (sequence[0],sequence[-1]) else None),
                               strictly_increasing=bool(np.all(np.diff(sequence)>0)) if complete else None)
        by_level[level] = edges
    result=dict(max_direct_superposition_error=superposition_error, observed=observations, width_trends=by_level, max_abs_unforced_work=controls, energy=profile_energy(),
                locked_fine={s:boundaries(d["epochs"]) for s,d in data["locked"].items()})
    (DEST/"checks.json").write_text(json.dumps(result,indent=2)+"\n")
    plot(forecast["primary_forecast"],observations)
    for tag, row in observations.items():
        print(tag,row["intervals"],row["reopening"],row["trough"])


if __name__=="__main__":
    main()
