"""Byte-for-byte repeats of the main source and extended tracer table."""
from pathlib import Path
import hashlib
import json
import tempfile
from cosmolocal.local_work import validate_local_source
from cosmolocal.classical_comparison import certify_classical
from run_warm_shell_enclosure import tracer_grid,write_csv

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/local_work'


def main():
    bands=json.loads((OUT/'trial_bands.json').read_text())
    source=validate_local_source(bands);source['name']='main_4.2'
    a=(json.dumps(source,indent=2)+'\n').encode();fn='main_4.2_source.json'
    checks=[dict(file=fn,byte_identical=a==(OUT/fn).read_bytes(),sha256=hashlib.sha256(a).hexdigest())]
    states=certify_classical(*tracer_grid(),source,radial_cells=2048)['states']
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'states.csv';write_csv(p,states);a=p.read_bytes()
    fn='main_4.2_r2048_states.csv'
    checks.append(dict(file=fn,byte_identical=a==(OUT/fn).read_bytes(),sha256=hashlib.sha256(a).hexdigest()))
    assert all(q['byte_identical'] for q in checks)
    result=dict(comparisons=checks,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'reproduction_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
