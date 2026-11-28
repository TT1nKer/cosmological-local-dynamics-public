"""Assemble four completed, hash-checked numerical jobs."""
from pathlib import Path
import hashlib
import json
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/local_work'


def main():
    runs=[];source={};inputs={};outputs={};seconds=0.
    for solver in ['particle','affine']:
        for level in ['medium','fine']:
            prefix=f'numerical_{solver}_{level}'
            receipt=json.loads((OUT/(prefix+'_receipt.json')).read_text())
            for key,base,target in [('source_sha256',ROOT,source),('input_sha256',OUT,inputs),('output_sha256',OUT,outputs)]:
                for p,d in receipt[key].items():
                    assert hashlib.sha256((base/p).read_bytes()).hexdigest()==d,(prefix,p)
                    assert p not in target or target[p]==d
                    target[p]=d
            runs.extend(json.loads((OUT/(prefix+'_runs.json')).read_text()))
            seconds+=receipt['elapsed_seconds']
    (OUT/'numerical_runs.json').write_text(json.dumps(runs,indent=2)+'\n')
    outputs['numerical_runs.json']=hashlib.sha256((OUT/'numerical_runs.json').read_bytes()).hexdigest()
    source['scripts/assemble_local_controls.py']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    receipt=dict(elapsed_seconds_sum=seconds,source_sha256=source,input_sha256=inputs,output_sha256=outputs,
        note='Four separate completed jobs. The first combined job was terminated with exit 143 after the medium cases; all four were rerun separately.')
    (OUT/'numerical_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('assembled',len(runs),'completed numerical controls')


if __name__=='__main__':main()
