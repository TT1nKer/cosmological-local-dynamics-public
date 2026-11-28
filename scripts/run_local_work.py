"""Produce physical localized-work certificates and matched tracer tables."""
from pathlib import Path
import hashlib
import json
import time
from cosmolocal.cold_shells import ShellModel
from cosmolocal.local_work import validate_local_source
from cosmolocal.classical_comparison import certify_classical
from run_warm_shell_enclosure import tracer_grid, write_csv

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/local_work'


def main():
    start=time.perf_counter(); owned=[]; results=[]
    bands=json.loads((OUT/'trial_bands.json').read_text())
    cases=[('coarse_4.2',dict(cells_per_band=16,q_cells=128)),
           ('main_4.2',dict()),
           ('precision_4.2',dict(precision=192)),
           ('fine_4.2',dict(cells_per_band=128,q_cells=1024)),
           ('rejected_4.5',dict(horizon='4.5')),
           ('rejected_4.8',dict(horizon='4.8')),
           ('wider_4.2',dict(radial_width='.0052',angular_width='.00052')),
           ('larger_kick_4.2',dict(model=ShellModel(kick='.0155'))),
           ('matched_2.6',dict(horizon='2.6'))]
    for name,kw in cases:
        clock=time.perf_counter();q=validate_local_source(bands,**kw)
        q['name']=name
        fn=name+'_source.json';(OUT/fn).write_text(json.dumps(q,indent=2)+'\n');owned.append(fn)
        compact={k:v for k,v in q.items() if k not in ('cut_bounds','band_bounds')}
        compact['elapsed_seconds']=time.perf_counter()-clock; results.append(compact)
        print(json.dumps({k:v for k,v in compact.items() if k in ['name','certified_source','reason','inward_margin_lower','outward_margin_lower','work_upper','elapsed_seconds']}),flush=True)
    (OUT/'sources.json').write_text(json.dumps(results,indent=2)+'\n');owned.append('sources.json')
    classifications=[]
    for name,cells in [('main_4.2',1024),('main_4.2',2048),('matched_2.6',2048)]:
        source=json.loads((OUT/(name+'_source.json')).read_text())
        c=certify_classical(*tracer_grid(),source,radial_cells=cells)
        fn=f'{name}_r{cells}_states.csv';write_csv(OUT/fn,c['states']);owned.append(fn)
        row=dict(name=name,radial_cells=cells,certified_count=int(c['certified'].sum()),total=int(c['certified'].size))
        classifications.append(row);print(json.dumps(row),flush=True)
    (OUT/'classifications.json').write_text(json.dumps(classifications,indent=2)+'\n');owned.append('classifications.json')
    paths=['scripts/run_local_work.py','src/cosmolocal/local_work.py','src/cosmolocal/cold_shells.py',
           'src/cosmolocal/classical_comparison.py','scripts/run_warm_shell_enclosure.py']
    receipt=dict(elapsed_seconds=time.perf_counter()-start,
        source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        input_sha256={'trial_bands.json':hashlib.sha256((OUT/'trial_bands.json').read_bytes()).hexdigest()},
        output_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in owned})
    (OUT/'execution_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__': main()
