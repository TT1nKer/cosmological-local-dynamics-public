"""Audit the actual C++ probe against independent analytic identities."""
from pathlib import Path
import json
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/kinetic_pilots'
h,rho=sp.symbols('h rho',positive=True)
upstream=2*sp.pi*h*h*rho-sp.pi*h*(2*h)*rho/6
corrected=2*sp.pi*h*h*h*rho-sp.pi*h*(2*h)**2*rho/6
exact=4*sp.pi*rho*h**3/3
assert sp.simplify(corrected-exact)==0
assert sp.simplify(upstream/exact-5/(4*h))==0
baseline=np.genfromtxt(OUT/'upstream_mass_probe.csv',delimiter=',',names=True)
fixed=np.genfromtxt(OUT/'origin_fix/mass_probe.csv',delimiter=',',names=True)
ratios=baseline['computed_inner_mass']/baseline['exact_inner_mass']
assert np.max(abs(ratios-5/(4*baseline['dr'])))<1e-10
fixed_error=np.max(abs(fixed['computed_inner_mass']/fixed['exact_inner_mass']-1))
assert fixed_error<1e-14
offset=baseline['computed_inner_mass']-baseline['exact_inner_mass']
assert np.max(abs(baseline['total_mass']-baseline['expected_grid_sum']-offset))<1e-12
assert np.max(abs(fixed['total_mass']-fixed['expected_grid_sum']))<1e-12
result=dict(upstream_commit='d748d5c74b0cba221768214a794ba1b9fc18629d',
            function='Fields::compmass',file='PIC_general.cpp',
            tested_density_profiles=8,dr=baseline['dr'].tolist(),ratios=ratios.tolist(),
            symbolic_upstream_mass=str(sp.simplify(upstream)),symbolic_expected_mass=str(exact),
            symbolic_ratio=str(sp.simplify(upstream/exact)),
            corrected_max_relative_mass_error=float(fixed_error),
            full_grid_mass_offset_identity_passed=True,
            scope='Direct execution of upstream C++ on prescribed grid densities, independently checked with exact symbolic identities. This proves a local quadrature inconsistency, not invalidity of all published simulations.')
(OUT/'origin_mass_audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
