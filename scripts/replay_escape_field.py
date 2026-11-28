"""Resume tracer work from a fully written nonlinear enclosed-mass field."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_equilibrium_windows import BAND, EPS, ETA, LEVELS, PERIOD, PHASES, RAW, follow, geometry


def replay(path):
    stem=path.stem
    level, rest=stem.split("_",1)
    mode, tail=rest.rsplit("_0.",1)
    digits, scan=tail.split("_",1)
    if scan!="sheet_scan":
        raise ValueError("expected a complete 28-window folded-sheet field")
    sigma=float("0."+digits)
    cells,phases,dt,stride,tracer_dt=LEVELS[level]
    frame=dt*stride
    tau=geometry(BAND[0],ETA)[2]
    windows=[(int(np.floor((c*PERIOD-tau)/frame))-1,
              int(np.ceil(((c+1)*PERIOD+2.2*tau)/frame))+3) for c in range(1,29)]
    first=windows[0][0]
    count=windows[-1][1]-first+1
    if path.stat().st_size != count*(cells+1)*8:
        raise ValueError(f"incomplete source field: {path}")
    mass=np.memmap(path,dtype=np.float64,mode="r",shape=(count,cells+1))
    if not np.isfinite(mass).all():
        raise ValueError("nonfinite enclosed mass")
    result=[]
    for c,(lo,hi) in enumerate(windows,1):
        data=follow(mass[lo-first:hi-first+1],lo*frame,frame,tracer_dt,ETA,EPS,c,BAND,PHASES)
        if data["energy_classification_disagreements"] or data["max_scaled_energy_residual"]>1e-6:
            raise ValueError("surface-energy cross-check failed")
        w=data["kicks"][0]
        result.append(dict(cycle=c,escapes=data["escape_counts"][0],peak=max(w),minimum=min(w),
                           energy_check=data["max_scaled_energy_residual"],work=w))
    with path.open("rb") as file:
        checksum=hashlib.file_digest(file,"sha256").hexdigest()
    out=dict(level=level,mode=mode,sigma=sigma,route="sheet",cells=cells,phases=phases,dt=dt,
             epsilon=EPS,waiting_time=0,epochs=result,
             field_replay=dict(sha256=checksum,frames=count,bytes=path.stat().st_size,
                               provenance="Complete original production field. Source stdout diagnostics were not recovered after the interrupted batch."))
    (RAW/(stem+".json")).write_text(json.dumps(out,separators=(",",":"))+"\n")
    print(stem,[r["cycle"] for r in result if not r["escapes"]],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",nargs="+",type=Path)
    for file in p.parse_args().files:
        replay(file)
