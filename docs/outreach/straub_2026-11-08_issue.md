The first mass node in `Fields::compmass()` is missing a radius factor in each
term. For constant density near `r=0`, it produces an `h^2` mass rather than
the expected `h^3` mass. This report isolates that formula using the actual
C++ routine, without particles, a time integrator or an added force.

Tested revision: `d748d5c74b0cba221768214a794ba1b9fc18629d`.
The current default-branch `PIC_general.cpp` was also checked on 2026-11-08;
its blob matches this revision (`32995af4c53b9dfe581db056a737245aca5e2dcf`).

### Formula and proposed correction

The initialization is at
[PIC_general.cpp:272](https://github.com/c-straub/radVP/blob/d748d5c74b0cba221768214a794ba1b9fc18629d/PIC_general.cpp#L272).
The suggested change is:

```diff
-    mass.setind(1, 2.*M_PI*dr*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rho.atind(2)/3.);
+    mass.setind(1, 2.*M_PI*dr*rloc1*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rloc2*rho.atind(2)/3.);
```

With `rmin=0`, `dr=h`, and `rho_1=rho_2=rho`, the original formula gives

\[
m_1^{\mathrm{original}}=\frac{5\pi}{3}\rho h^2,
\qquad
m(h)=4\pi\int_0^h r^2\rho\,dr=\frac{4\pi}{3}\rho h^3.
\]

The proposed correction gives the latter value to floating-point precision.
For `rho=1`, representative results from the original and corrected routines are:

| h | Original m(h) | Corrected / exact m(h) | Original / exact |
|---:|---:|---:|---:|
| .04 | 8.377580410e-3 | 2.680825731e-4 | 31.25 |
| .02 | 2.094395102e-3 | 3.351032164e-5 | 62.5 |
| .01 | 5.235987756e-4 | 4.188790205e-6 | 125 |
| .005 | 1.308996939e-4 | 5.235987756e-7 | 250 |

### Propagation and the meaning of mesh refinement

Although the changed formula is only the first mass node, subsequent nodes
are cumulative: `addtoprevind` adds the previous mass value
([definition](https://github.com/c-straub/radVP/blob/d748d5c74b0cba221768214a794ba1b9fc18629d/rad_fct.h#L112)).
For the **same prescribed density array**, the difference between original
and corrected mass is therefore the same offset at every node `k>=1`:

\[
\delta m_k=\delta m_1=\frac{\pi\rho h^2}{3}(5-4h),
\qquad
\delta U'_k=\frac{\delta m_1}{r_k^2}.
\]

The explicit expression for `delta m_1` above assumes constant density at
the first two nonzero nodes; the constant-offset recurrence itself holds
for any common density array. It also changes the last mass value.

Two different limits should be distinguished. At a fixed physical radius
away from zero, this force difference is `O(h^2)`. At the first node `r=h`,
it approaches `5*pi*rho/3`, so the maximum force error near the shrinking
origin region does not vanish. For `rho=1`:

| h | Force difference at r=h | Force difference at fixed r=.4 |
|---:|---:|---:|
| .04 | 5.068436148 | 5.068436148e-2 |
| .01 | 5.194099854 | 3.246312409e-3 |
| .0025 | 5.225515780 | 2.041217101e-4 |
| .000625 | 5.233369762 | 1.277678165e-5 |

The growing *relative* first-cell mass error does not mean the absolute
mass error grows: the latter decreases quadratically. A localized force
error may have a small effect on some bulk observables, but its influence
on a particular dynamical run requires a separate convergence check.

### Reproduction and scope

The self-contained script below compiles the original C++ source and a
temporary copy with only the displayed formula changed. It checks **28
paired cases**: seven spacings from `.04` to `.000625`, two density amplitudes
(`1,3`), and two profiles (constant near the origin, or an empty central
region). It verifies the mass-offset and force-difference identities at
**every grid node**, with 25,456 original/corrected node rows in total.
When the first two density values are zero, this particular correction has
no effect; that negative control is included.

This is a static quadrature test. It does not reproduce the published
high-resolution galaxy simulations, evaluate their reported oscillation or
damping results, or establish that those conclusions are either changed or
unaffected. The empty-centre control is not a reproduction of any specific
published `rmin>0` setup. The proposed line also does not by itself prove
positivity or conservation of the entire particle-deposition scheme.

This investigation and reproducer were prepared with an AI coding assistant;
the reported C++ executions and checks were actually run. Review of the
boundary formula and additional configuration-specific tests would be welcome.

Save the script below as `radvp_mass_propagation_reproducer.py`, then run in a
new directory (Python 3.9+, Git, and `g++` with GNU linker on Linux):

```bash
git clone https://github.com/c-straub/radVP.git
git -C radVP checkout --detach d748d5c74b0cba221768214a794ba1b9fc18629d
python3 radvp_mass_propagation_reproducer.py ./radVP > propagation.csv
```

The checkout is left unchanged. The final stderr line should report:

```text
PASS: 28 paired cases; 25456 raw node values; all-node offset and force identities verified.
```

<details>
<summary>Self-contained C++ reproduction driver (Python standard library)</summary>

```python
#!/usr/bin/env python3
"""Check propagation of radVP's first-node mass error using actual C++.

Requires Python 3.9+, Git, g++ and the GNU linker. In a new directory:
  git clone https://github.com/c-straub/radVP.git
  git -C radVP checkout --detach d748d5c74b0cba221768214a794ba1b9fc18629d
  python3 radvp_mass_propagation_reproducer.py ./radVP > propagation.csv

The supplied checkout is read-only. Original and one-line-patched variants
are built in a temporary directory. No particles, dynamics or extra forces.
Optionally pass --raw-output FILE to save every computed mass/force node.
"""
import argparse
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

REV = 'd748d5c74b0cba221768214a794ba1b9fc18629d'
OLD = '2.*M_PI*dr*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rho.atind(2)/3.'
NEW = '2.*M_PI*dr*rloc1*rloc1*rho.atind(1) - .5*M_PI*dr*rloc2*rloc2*rho.atind(2)/3.'
PROBE = r'''
#include <cmath>
#include <iomanip>
#include <iostream>
#include "PIC_general.h"
int main() {
    std::cout << "h,rho,profile,k,r,mass,force\n";
    std::cout << std::setprecision(17);
    for (double h : {.04,.02,.01,.005,.0025,.00125,.000625})
      for (double rho : {1.,3.})
        for (int profile : {0,1}) {
            int n = int(std::lround(1./h))+1;
            Fields f(h,n,0.);
            f.rho.setallzero();
            for (int k=0; k<n; ++k) {
                double r=k*h;
                if(r<.6 && (profile==0 || r>=.12)) f.rho.setind(k,rho);
            }
            f.compmass();
            for (int k=0; k<n; ++k)
                std::cout<<h<<','<<rho<<','<<profile<<','<<k<<','<<k*h<<','
                         <<f.mass.atind(k)<<','<<f.potprime.atind(k)<<'\n';
        }
}
'''


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('source',type=Path)
    parser.add_argument('--raw-output',type=Path)
    args=parser.parse_args()
    source=args.source.resolve(strict=True)
    revision=subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()
    dirty=subprocess.check_output(['git','-C',str(source),'status','--porcelain','--untracked-files=no'],text=True)
    if revision!=REV or dirty.strip(): parser.error('use a clean checkout at '+REV)
    original=(source/'PIC_general.cpp').read_text()
    if original.count(OLD)!=1: raise RuntimeError('expected exactly one origin expression')
    data={}; raw=[]
    with tempfile.TemporaryDirectory(prefix='radvp-propagation-') as temp:
        build=Path(temp); probe=build/'probe.cpp'; probe.write_text(PROBE)
        fixed=build/'PIC_general_fixed.cpp'; fixed.write_text(original.replace(OLD,NEW))
        for variant,cpp in [('original',source/'PIC_general.cpp'),('corrected',fixed)]:
            exe=build/variant
            subprocess.run(['g++','-std=c++17','-O2','-ffunction-sections','-fdata-sections',
                '-I',str(source),str(probe),str(cpp),str(source/'rad_fct.cpp'),
                '-Wl,--gc-sections','-o',str(exe)],check=True,stdout=sys.stderr)
            rows=list(csv.DictReader(io.StringIO(subprocess.check_output([str(exe)],text=True))))
            data[variant]={(float(r['h']),float(r['rho']),int(r['profile']),int(r['k'])):r for r in rows}
            raw.extend(dict(variant=variant,**r) for r in rows)
    if args.raw_output:
        with args.raw_output.open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(raw[0]),lineterminator='\n');w.writeheader();w.writerows(raw)
    summaries=[]
    for h,rho,profile in sorted({k[:3] for k in data['original']},reverse=True):
        predicted=math.pi*rho*h*h*(5-4*h)/3 if profile==0 else 0.
        differences=[]; force_errors=[]
        keys=sorted(k for k in data['original'] if k[:3]==(h,rho,profile))
        for key in keys:
            a,b=data['original'][key],data['corrected'][key]
            delta=float(a['mass'])-float(b['mass'])
            expected=predicted if key[3]>0 else 0.
            differences.append(abs(delta-expected))
            radius=float(a['r'])
            force=float(a['force'])-float(b['force'])
            force_errors.append(abs(force-(expected/radius**2 if radius else 0.)))
        if max(differences)>2e-12*rho or max(force_errors)>2e-10*rho:
            raise AssertionError('propagation identity failed')
        first=(h,rho,profile,1); outer=(h,rho,profile,int(round(.4/h)))
        a,b=data['original'][first],data['corrected'][first]
        aa,bb=data['original'][outer],data['corrected'][outer]
        if profile==0:
            exact=4*math.pi*rho*h**3/3
            if not math.isclose(float(b['mass']),exact,rel_tol=2e-14):
                raise AssertionError('corrected first cell is not exact for constant density')
        summaries.append(dict(h=h,rho=rho,profile='constant_core' if profile==0 else 'hollow_control',
            nodes=len(keys),predicted_mass_offset=predicted,first_mass_original=float(a['mass']),
            first_mass_corrected=float(b['mass']),first_force_difference=float(a['force'])-float(b['force']),
            fixed_radius=float(aa['r']),fixed_radius_force_difference=float(aa['force'])-float(bb['force']),
            maximum_mass_identity_residual=max(differences),maximum_force_identity_residual=max(force_errors)))
    w=csv.DictWriter(sys.stdout,fieldnames=list(summaries[0]),lineterminator='\n');w.writeheader();w.writerows(summaries)
    print(f'PASS: {len(summaries)} paired cases; {len(raw)} raw node values; all-node offset and force identities verified.',file=sys.stderr)


if __name__=='__main__': main()
```

</details>
