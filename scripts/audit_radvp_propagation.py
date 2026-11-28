"""Check every saved node against the recurrence and summarize grid scaling."""
from pathlib import Path
import csv
import hashlib
import json
import math
import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'output/outreach/straub_2026-11-08'


def main():
    h,rho=sp.symbols('h rho',positive=True)
    wrong=2*sp.pi*h*h*rho-sp.pi*h*2*h*rho/6
    fixed=2*sp.pi*h*h*h*rho-sp.pi*h*4*h*h*rho/6
    delta=sp.simplify(wrong-fixed)
    assert sp.simplify(fixed-4*sp.pi*rho*h**3/3)==0
    assert sp.limit(delta/h**2,h,0)==5*sp.pi*rho/3
    with (OUT/'propagation_nodes.csv').open() as f: raw=list(csv.DictReader(f))
    groups={}
    for row in raw:
        key=(float(row['h']),float(row['rho']),int(row['profile']))
        groups.setdefault(key,{}).setdefault(row['variant'],{})[int(row['k'])]=row
    checks=0; samples=[]
    for (spacing,density,profile),g in groups.items():
        expected=float(delta.subs({h:spacing,rho:density})) if profile==0 else 0.
        assert set(g)=={'original','corrected'}
        assert set(g['original'])==set(g['corrected']);checks+=2
        mass_res=force_res=0.; l2sum=0.; force0=force_fixed=None
        for k,a in g['original'].items():
            b=g['corrected'][k]; radius=float(a['r'])
            dm=float(a['mass'])-float(b['mass'])
            df=float(a['force'])-float(b['force'])
            pred=expected if k else 0.
            mass_res=max(mass_res,abs(dm-pred))
            force_res=max(force_res,abs(df-(pred/radius**2 if k else 0.)))
            l2sum+=4*math.pi*spacing*radius**2*df*df
            if k==1: force0=df
            if abs(radius-.4)<1e-13: force_fixed=df
        assert mass_res<2e-12*density and force_res<2e-10*density;checks+=2
        if profile==1:
            assert all(a['mass']==g['corrected'][k]['mass'] and a['force']==g['corrected'][k]['force']
                       for k,a in g['original'].items());checks+=1
        samples.append(dict(h=spacing,rho=density,profile=profile,predicted_mass_offset=expected,
            first_force_difference=force0,fixed_radius_force_difference=force_fixed,
            discrete_volume_weighted_force_l2=math.sqrt(l2sum),
            maximum_mass_identity_residual=mass_res,maximum_force_identity_residual=force_res))
    core=sorted((r for r in samples if r['rho']==1 and r['profile']==0),key=lambda r:r['h'],reverse=True)
    for a,b in zip(core,core[1:]):
        b['fixed_force_halving_order']=math.log2(a['fixed_radius_force_difference']/b['fixed_radius_force_difference'])
        b['weighted_force_halving_order']=math.log2(a['discrete_volume_weighted_force_l2']/b['discrete_volume_weighted_force_l2'])
    assert core[-1]['fixed_force_halving_order']>1.99;checks+=1
    assert 1.49<core[-1]['weighted_force_halving_order']<1.51;checks+=1
    receipt=dict(passed_checks=checks,paired_cases=len(groups),raw_node_rows=len(raw),
        symbolic_mass_offset=str(delta),constant_density_rho_one=core,
        max_mass_identity_residual=max(r['maximum_mass_identity_residual'] for r in samples),
        max_force_identity_residual=max(r['maximum_force_identity_residual'] for r in samples),
        interpretation='Static prescribed-density comparison of original versus one-line-corrected quadrature. No particle trajectories or published simulation conclusions are validated.',
        input_sha256={p:hashlib.sha256((OUT/p).read_bytes()).hexdigest() for p in
            ('radvp_mass_propagation_reproducer.py','propagation_nodes.csv','propagation_summary.csv')},
        audit_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (OUT/'propagation_audit.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__': main()
