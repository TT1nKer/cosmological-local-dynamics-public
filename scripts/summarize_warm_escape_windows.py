"""Package and check the warm-source windows. Keep per-phase data losslessly."""
import argparse
import gzip
import json

import matplotlib.pyplot as plt
import numpy as np

from check_warm_escape_windows import DEFICIT, DEST, EPS, RAW, ROOT, suite_cases


def run_key(level, mode, sigma, multiple=1, jeans=False, balanced=False, direct=False):
    name = f"{level}_{mode}_{sigma:.8g}"
    return (name + ("_jeans" if jeans else "") + ("_balanced" if balanced else "")
            + ("_direct" if direct else "") + (f"_eps{multiple:g}" if multiple!=1 else ""))


def counts(run):
    return [e["escapes"] for e in run["epochs"]]


def maxima(run):
    return np.array([e["max_work"] for e in run["epochs"]])


def verify(runs):
    old = json.loads((ROOT/"results/live_escape_modes/checks.json").read_text())["window_test"]
    for mode, original in zip(("A","B"),old["modes"]):
        expected = [x["escape_counts"][0] for x in original["epochs"]]
        if counts(runs[run_key("fine",mode,0)]) != expected:
            raise ValueError("cold window count regression")
    primary = {}
    for s in [0,.0003,.001,.0022,.0024,.003,.01]:
        coarse, fine = (runs[run_key(l,"A",s)] for l in ("coarse","fine"))
        distance = abs(maxima(fine)-DEFICIT)
        change = abs(maxima(fine)-maxima(coarse))
        if (np.any(distance<=change) or not np.array_equal(np.array(counts(coarse))>0,
                                                          np.array(counts(fine))>0)):
            raise ValueError("primary open/closed classification unresolved")
        primary[str(s)] = dict(counts=counts(fine),max_work=maxima(fine).tolist(),
                               change_under_refinement=change.tolist())
    balanced = {}
    for s in [.003,.01]:
        rows = [runs[run_key(l,"A",s,balanced=True,direct=True)] for l in ("coarse","fine","radial")]
        fine = rows[1]
        shifts = np.max([abs(maxima(r)-maxima(fine)) for r in rows],axis=0)
        stable = (all(np.array_equal(np.array(counts(r))>0,np.array(counts(fine))>0)
                      for r in rows) and np.all(abs(maxima(fine)-DEFICIT)>shifts))
        if not stable:
            raise ValueError("balanced preparation not resolved under refinement")
        balanced[str(s)] = dict(counts=counts(fine),max_work=maxima(fine).tolist(),
                                max_refinement_change=shifts.tolist())
    summary = {}
    for key, row in runs.items():
        for e in row["epochs"]:
            w = np.array(e["work"])
            if len(w)!=384 or int(np.sum(w>DEFICIT))!=e["escapes"] or w.max()!=e["max_work"]:
                raise ValueError(f"inconsistent counts for {key}")
        summary[key] = {**row, "epochs":[{k:v for k,v in e.items() if k!="work"}
                                         for e in row["epochs"]]}
    return dict(deficit=DEFICIT, nominal_epsilon=EPS, production_runs=len(runs),
                primary=primary, balanced=balanced, cases=summary)


def plot(runs):
    fig, ax = plt.subplots(1,2,figsize=(9.0,3.6),layout="constrained")
    widths = [0,.0003,.001,.0022,.0024,.003,.01]
    x = 100*np.array(widths)
    for i,(name,color) in enumerate([("Window 17","#156e74"),("Window 25","#b34e33")]):
        y = [counts(runs[run_key("fine","A",s)])[i] for s in widths]
        ax[0].plot(x,y,marker="o",ms=4,color=color,label=name)
    ax[0].set(xlabel="Radial dispersion at pericentre (% of circular speed)",
              ylabel="Escapes per 384 launches",title="Radial spread added to circular orbits")
    ax[0].legend(frameon=False)
    for i,(label,color,offset) in enumerate([("Window 17","#156e74",-.18),("Window 25","#b34e33",.18)]):
        vals = [counts(runs[run_key("fine","A",.003,jeans=j,balanced=b,direct=b)])[i]
                for j,b in [(False,False),(True,False),(False,True)]]
        bars = ax[1].bar(np.arange(3)+offset,vals,.36,color=color,label=label)
        ax[1].bar_label(bars,fontsize=8)
    ax[1].set(xticks=np.arange(3),xticklabels=["Radial\nspread only","Jeans\nmean only","Balanced\nspread"],
              ylim=(0,190),ylabel="Escapes per 384 launches",title="Same 0.30% radial dispersion")
    fig.savefig(ROOT/"figures/warm_escape_windows.png",dpi=175)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package",action="store_true",help="package completed solver runs first")
    args=parser.parse_args()
    archive=DEST/"phase_work.json.gz"
    if args.package:
        runs={run_key(*case):json.loads((RAW/(run_key(*case)+".json")).read_text())
              for case in suite_cases()}
        # Early production outputs predate extra options. Normalize their provenance.
        for case in suite_cases():
            row=runs[run_key(*case)]
            row.update(epsilon=case[3]*EPS,jeans=case[4],balanced=case[5],direct=case[6],
                       streams=row["velocity_nodes"]*(2 if case[5] else 1))
        verify(runs)
        archive.write_bytes(gzip.compress(json.dumps(runs,sort_keys=True,separators=(",",":")).encode(),
                                          mtime=0))
    runs=json.loads(gzip.decompress(archive.read_bytes()))
    summary=verify(runs)
    (DEST/"checks.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n")
    plot(runs)
    print(f"Checked {len(runs)} production runs and {len(runs)*768} first-pass classifications")


if __name__=="__main__":
    main()
