import numpy as np
import pytest
pytest.importorskip('flint')
from flint import arb,ctx
from cosmolocal.warm_volterra import positive_dot_upper,validate_volterra_source,_difference_H
from cosmolocal.current_reconstruction import affine_sheet_current


def test_positive_history_sum_against_arb():
    rng=np.random.default_rng(314)
    old=ctx.prec;ctx.prec=256
    try:
        for n in (0,1,17,1024):
            a=10.**rng.uniform(-150,150,(3,n));b=10.**rng.uniform(-150,150,(3,n))
            out=positive_dot_upper(a,b)
            for i in range(3):
                exact=sum((arb(float(x))*arb(float(y)) for x,y in zip(a[i],b[i])),arb(0))
                assert arb(float(out[i]))>=exact
        assert positive_dot_upper(np.array([[1e-200]]),np.array([[1e-200]]))[0,] > 0
    finally:
        ctx.prec=old


def test_history_sum_rejects_signed_inputs():
    with pytest.raises(ValueError):positive_dot_upper(np.array([[-1.]]),np.array([[1.]]))


def test_factored_force_difference():
    r,j,m,L=map(arb,('.4','.28','.75','8'))
    for xx in ('-.04','.003','.08'):
        x=arb(xx)
        H=lambda y:-3*j/y**4+2*m/y**3-L/y**2
        assert _difference_H(r,x,j,m,L).overlaps(H(r+x)-H(r))


def test_short_volterra_and_rejection():
    q=validate_volterra_source(horizon='.25',s_cells=16,time_cells=64)
    assert q['certified_source'] and q['work_upper']>0
    assert q['min_supersolution_margin']>0
    assert np.all(np.diff(q['radius_error_by_time_cell'])>=0)
    bad=validate_volterra_source(horizon='1.5',s_cells=16,time_cells=128)
    assert not bad['certified_source'] and 'work_upper' not in bad
    with pytest.raises(ValueError):validate_volterra_source(radial_width='0')


def test_counterflow_cancels_before_positive_part():
    r=np.array([[1.,1.],[2.,2.],[3.,3.]])
    v=np.array([[1.,-1.],[2.,-2.],[1.,-1.]])
    dm=np.ones((2,2))*.25
    q=affine_sheet_current(r,v,dm)
    assert q['net_positive']<1e-14 and q['gross_positive']>.1
    assert abs(q['signed'])<1e-14


def test_affine_flux_sign_crossing_and_fold():
    from scipy.integrate import quad
    r=np.array([[1.],[2.],[1.5]])
    v=np.array([[-1.],[1.],[-.5]])
    dm=np.array([[.3],[.2]])
    q=affine_sheet_current(r,v,dm)
    def currents(x):
        out=[]
        for k in range(2):
            lo,hi=sorted((r[k,0],r[k+1,0]))
            if lo<x<hi:
                vel=v[k,0]+(v[k+1,0]-v[k,0])*(x-r[k,0])/(r[k+1,0]-r[k,0])
                out.append(dm[k,0]/(hi-lo)*vel)
        return sum(out),sum(max(y,0) for y in out)
    for field,index in [('net_positive',0),('gross_positive',1)]:
        ref=quad(lambda x:max(currents(x)[index],0)/x**2,1,2,points=[1.5,1.75],epsabs=1e-11)[0]
        assert q[field]==pytest.approx(ref,abs=1e-9)
    with pytest.raises(ValueError):affine_sheet_current(np.ones((2,1)),np.zeros((2,1)),np.ones((1,1)))
