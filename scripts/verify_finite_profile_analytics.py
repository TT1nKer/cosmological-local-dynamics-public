"""Exact rational all-future scale barriers for the Kurth benchmark."""
from fractions import Fraction as F
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
r=F(2,5);target=F(12,25);C=r-r**4;a=F(3,10);b=F(3,5)
V=lambda x:C/(2*x*x)-1/x-x*x/2
U2=2*(V(target)-V(r));alpha0=1-F(63,274)
initial={'constant_lambda':V(target),'lcdm':V(target)+(1-alpha0)*r*r/2}
rows={}
for name,E in initial.items():
    left=V(a)-E;right=V(b)-E
    assert a<r<b and U2>0 and C>0 and left>0 and right>0
    rows[name]=dict(initial_scale_energy=str(E),left_margin=str(left),right_margin=str(right),
                    minimum_margin=float(min(left,right)),strictly_positive=True)
out=dict(arithmetic='Exact Python Fraction arithmetic; no rounded ODE endpoint is used.',
         initial_scale=str(r),C=str(C),initial_scale_rate_squared=str(U2),
         lower_boundary=str(a),upper_boundary=str(b),lcdm_alpha_initial=str(alpha0),
         checks=rows,
         proof='For alpha prime >= 0 and alpha <= 1, E_alpha prime = -alpha prime R^2/2 <= 0. At either boundary E_alpha >= V_cap > E_initial. A first exit is impossible. Kurth support then gives |q| < R < 3/5 for all future time.',
         scope='Exact rational benchmark parameters and the known Kurth family only; not a general halo stability theorem.')
p=ROOT/'results/finite_profiles/analytic_barriers.json';p.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
