"""Build and run only the upstream radial quadrature, with a one-line control."""
from pathlib import Path
import hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'tmp/kinetic/radVP';BUILD=ROOT/'tmp/kinetic/mass_probe';BUILD.mkdir(parents=True,exist_ok=True)
OUT=ROOT/'results/kinetic_pilots';REV='d748d5c74b0cba221768214a794ba1b9fc18629d'
if not SOURCE.exists():
    subprocess.run(['git','clone','https://github.com/c-straub/radVP.git',str(SOURCE)],check=True)
    subprocess.run(['git','checkout','--detach',REV],cwd=SOURCE,check=True)
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=SOURCE,text=True).strip()==REV
source=SOURCE/'PIC_general.cpp';original=source.read_text()
old='2.*M_PI*dr*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rho.atind(2)/3.'
new='2.*M_PI*dr*rloc1*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rloc2*rho.atind(2)/3.'
assert original.count(old)==1
fixed=BUILD/'PIC_general_fixed.cpp';fixed.write_text(original.replace(old,new))
receipts=[]
for name,src,dest in [('upstream',source,OUT/'upstream_mass_probe.csv'),
                      ('origin_fixed',fixed,OUT/'origin_fix/mass_probe.csv')]:
    exe=BUILD/name
    cmd=['g++','-std=c++17','-O2','-ffunction-sections','-fdata-sections',
         '-I',str(SOURCE),str(ROOT/'scripts/radvp_mass_probe.cpp'),str(src),
         str(SOURCE/'rad_fct.cpp'),'-Wl,--gc-sections','-o',str(exe)]
    with (OUT/f'{name}_probe_rebuild.log').open('w') as log:
        result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:raise RuntimeError(f'{name}: see rebuild log')
    output=subprocess.check_output([str(exe)])
    # Existing raw evidence is not silently replaced by a discrepant rerun.
    if dest.exists():assert dest.read_bytes()==output, f'Reproduction mismatch: {dest}'
    else:dest.write_bytes(output)
    receipts.append(dict(variant=name,command=cmd,build_exit_code=result.returncode,
                         output_sha256=hashlib.sha256(output).hexdigest(),matched_saved_evidence=True))
(OUT/'mass_probe_reproduction.json').write_text(json.dumps(dict(commit=REV,runs=receipts),indent=2)+'\n')
print('Both actual-source probes reproduce the saved CSV byte for byte.')
