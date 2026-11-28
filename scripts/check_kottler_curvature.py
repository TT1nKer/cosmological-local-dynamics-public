"""Derive horizon-regular tidal curvature directly from the metric with SymPy.

Signature -+++, R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb + ... .
Outgoing Eddington-Finkelstein coordinates avoid dividing by the lapse f.
"""
from pathlib import Path
import json,time
from itertools import product
import sympy as s

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/kottler';OUT.mkdir(parents=True,exist_ok=True)


def derive():
    start=time.perf_counter()
    u,r,theta,phi=s.symbols('u r theta phi',real=True)
    M,H=s.symbols('M H',positive=True);E,v=s.symbols('E v',real=True)
    coords=[u,r,theta,phi];f=1-2*M/r-H*H*r*r
    g=s.Matrix([[-f,-1,0,0],[-1,0,0,0],[0,0,r*r,0],[0,0,0,r*r*s.sin(theta)**2]])
    inv=g.inv();Gamma={};R={}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                value=s.simplify(sum(inv[a,d]*(s.diff(g[d,c],coords[b])+s.diff(g[d,b],coords[c])-s.diff(g[b,c],coords[d]))/2 for d in range(4)))
                if value!=0:Gamma[a,b,c]=value
    G=lambda a,b,c:Gamma.get((a,b,c),s.S.Zero)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    value=s.simplify(s.diff(G(a,d,b),coords[c])-s.diff(G(a,c,b),coords[d])+
                        sum(G(a,c,k)*G(k,d,b)-G(a,d,k)*G(k,c,b) for k in range(4)))
                    if value!=0:R[a,b,c,d]=value
    lower={}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    value=s.simplify(sum(g[a,k]*R.get((k,b,c,d),0) for k in range(4)))
                    if value!=0:lower[a,b,c,d]=value
    Ricci=s.Matrix(4,4,lambda a,b:s.simplify(sum(R.get((k,a,k,b),0) for k in range(4))))
    assert (Ricci-3*H*H*g).applyfunc(s.simplify)==s.zeros(4)
    raised=lower
    for axis in range(4):
        transformed={}
        for index in product(range(4),repeat=4):
            value=0
            for k in range(4):
                old=list(index);old[axis]=k
                value+=inv[index[axis],k]*raised.get(tuple(old),0)
            value=s.simplify(value)
            if value!=0:transformed[index]=value
        raised=transformed
    kretschmann=s.simplify(sum(value*raised.get(index,0) for index,value in lower.items()))
    assert s.simplify(kretschmann-24*H**4-48*M*M/r**6)==0
    U=s.Matrix([1/(E+v),v,0,0]);N=s.Matrix([-1/(E+v),E,0,0])
    basis=[U,N,s.Matrix([0,0,1/r,0]),s.Matrix([0,0,0,1/(r*s.sin(theta))])]
    def on_shell_zero(expr):
        numerator=s.factor(s.together(expr).as_numer_denom()[0])
        return s.simplify(s.rem(numerator,E*E-v*v-f,E))==0
    for a in range(4):
        for b in range(4):
            assert on_shell_zero((basis[a].T*g*basis[b])[0]-(-1 if a==b==0 else int(a==b)))
    for vector in basis:
        for a in range(4):
            derivative=s.diff(vector[a],r)*v-s.diff(vector[a],v)*s.diff(f,r)/2
            connection=sum(G(a,b,c)*U[b]*vector[c] for b in range(4) for c in range(4))
            assert on_shell_zero(derivative+connection)
    target=s.diag(H*H+2*M/r**3,H*H-M/r**3,H*H-M/r**3)
    for i in range(3):
        for j in range(3):
            actual=-sum(value*basis[i+1][a]*U[b]*basis[j+1][c]*U[d]
                        for (a,b,c,d),value in lower.items())
            assert on_shell_zero(actual-target[i,j])
    result=dict(signature='-+++',coordinates='outgoing Eddington-Finkelstein',
        metric='ds^2=-f du^2-2 du dr+r^2 dOmega^2; f=1-2M/r-H^2*r^2',
        tetrad_orthonormal=True,tetrad_parallel_transport=True,radial_geodesic_verified=True,
        tidal_matrix=[str(target[i,i]) for i in range(3)],
        external_weyl_norm='2*M/r^3',weyl_trace=0,
        ricci_tensor='3*H^2*g',kretschmann=str(kretschmann),
        horizon_regularity='No 1/f denominator in the outgoing geodesic/tetrad; E+v>0',
        seconds=time.perf_counter()-start)
    (OUT/'symbolic_curvature.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':print(json.dumps(derive(),indent=2))
