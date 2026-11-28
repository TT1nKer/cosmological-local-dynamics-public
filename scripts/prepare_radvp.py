"""Build a transparent adapter to a pinned external research implementation.

The upstream code is downloaded into ignored tmp/, not republished here.
Changes: configured thread count, two explicit constant-tide additions, and
read-only moment observers. The optional origin fix changes one mass-quadrature
initialization line. The density deposition and RK4 algorithm are preserved.
"""
from pathlib import Path
import subprocess,shutil,difflib,json,hashlib,argparse
ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser();parser.add_argument('--origin-fix',action='store_true');args=parser.parse_args()
variant='radvp_originfix' if args.origin_fix else 'radvp_build'
SOURCE=ROOT/'tmp/kinetic/radVP';BUILD=ROOT/'tmp/kinetic'/variant
OUT=ROOT/'results/kinetic_pilots'
if args.origin_fix:OUT=OUT/'origin_fix'
OUT.mkdir(parents=True,exist_ok=True)
REV='d748d5c74b0cba221768214a794ba1b9fc18629d'
if not SOURCE.exists():
    subprocess.run(['git','clone','https://github.com/c-straub/radVP.git',str(SOURCE)],check=True)
    subprocess.run(['git','checkout','--detach',REV],cwd=SOURCE,check=True)
current=subprocess.check_output(['git','rev-parse','HEAD'],cwd=SOURCE,text=True).strip()
if current!=REV:raise RuntimeError(f'External version changed: {current}; expected {REV}')
BUILD.mkdir(parents=True,exist_ok=True)
hashes={};patch=[]
for src in sorted(SOURCE.iterdir()):
    if src.suffix not in ['.cpp','.h']:continue
    original=src.read_text();adapted=original
    if src.name=='vp_barrier.h':
        assert 'number_of_threads_constVP = 200' in adapted
        adapted=adapted.replace('number_of_threads_constVP = 200','number_of_threads_constVP = 1')
    if src.name=='PIC_VP.cpp':
        adapted=adapted.replace('#include "vp_barrier.h"','#include "vp_barrier.h"\nextern double cosmolocal_alpha;\nvoid cosmolocal_observe(double, const std::vector<ParPos>*);')
        old='double Uprimeloc = potprime.atr(rloc);';assert adapted.count(old)==2
        adapted=adapted.replace(old,'double Uprimeloc = potprime.atr(rloc) - cosmolocal_alpha*rloc;')
        old='    outs->write_globout(&pada);';assert adapted.count(old)==1
        adapted=adapted.replace(old,old+'\n    cosmolocal_observe(0., parpos);')
        old='        { //globout\n';assert adapted.count(old)==1
        adapted=adapted.replace(old,old+'            if(rhomtrajoutthisround) cosmolocal_observe(pada->t, parpos);\n')
    if args.origin_fix and src.name=='PIC_general.cpp':
        old='2.*M_PI*dr*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rho.atind(2)/3.'
        new='2.*M_PI*dr*rloc1*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rloc2*rho.atind(2)/3.'
        assert adapted.count(old)==1
        adapted=adapted.replace(old,new)
    (BUILD/src.name).write_text(adapted)
    hashes[src.name]=dict(upstream_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                          adapted_sha256=hashlib.sha256(adapted.encode()).hexdigest())
    if original!=adapted:patch.extend(difflib.unified_diff(original.splitlines(True),adapted.splitlines(True),fromfile='upstream/'+src.name,tofile='adapted/'+src.name))
(OUT/'radvp_adapter.patch').write_text(''.join(patch))
shutil.copy(ROOT/'scripts/radvp_driver.cpp',BUILD/'radvp_driver.cpp')
files=[p.name for p in BUILD.glob('*.cpp') if p.name!='main.cpp']
command=['g++','-std=c++17','-O3','-pthread',*sorted(files),'-o','radvp_cosmolocal']
with (OUT/'radvp_build.log').open('w') as f:
    result=subprocess.run(command,cwd=BUILD,stdout=f,stderr=subprocess.STDOUT)
metadata=dict(repository='https://github.com/c-straub/radVP',commit=REV,command=command,
              compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
              exit_code=result.returncode,thread_count=1,source_hashes=hashes,
              origin_mass_fix=args.origin_fix,
              scope='Author density deposition and RK4; explicit constant-alpha force addition and observer hooks. Origin-mass correction is controlled by origin_mass_fix. Alpha=0 with that flag false recovers the upstream force. Lower particle counts than published experiments; not a reproduction of their claimed precision.')
(OUT/'radvp_provenance.json').write_text(json.dumps(metadata,indent=2)+'\n')
print(json.dumps({k:v for k,v in metadata.items() if k!='source_hashes'}))
raise SystemExit(result.returncode)
