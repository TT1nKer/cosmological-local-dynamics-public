import json
from pathlib import Path
import numpy as np
import pytest
from scipy.integrate import quad
from cosmolocal.local_work import validate_local_source

ROOT=Path(__file__).resolve().parents[1]


def test_centering_preserves_the_angular_linear_term():
    import sympy as s
    C,x,z,r=s.symbols('C x z r',positive=True)
    delta=z/(r*r*C)
    assert s.expand(C*x*x/2-z*x/r**2-(C*(x-delta)**2/2-C*delta**2/2))==0


def test_clipped_inverse_radius_current_identity_across_the_cut():
    cut=.41; end=4.2
    r=lambda t:.4+.03*np.sin(3*t)
    v=lambda t:.09*np.cos(3*t)
    roots=[0.,end]
    for k in range(-1,5):
        for z in [np.arcsin(1/3)+2*np.pi*k,np.pi-np.arcsin(1/3)+2*np.pi*k]:
            if 0<z/3<end:roots.append(z/3)
        for z in [np.pi/2+k*np.pi]:
            if 0<z/3<end:roots.append(z/3)
    roots=sorted(roots)
    integrate=lambda f:sum(quad(f,a,b,epsabs=1e-12)[0] for a,b in zip(roots[:-1],roots[1:]))
    pos=integrate(lambda t:max(v(t),0)/r(t)**2*(r(t)>cut))
    neg=integrate(lambda t:max(-v(t),0)/r(t)**2*(r(t)>cut))
    change=min(1/cut,1/r(0))-min(1/cut,1/r(end))
    assert pos-neg==pytest.approx(change,abs=2e-12)


@pytest.mark.parametrize('A,w',[(-2.,.3),(-.1,.3),(.1,.3),(2.,.3)])
def test_uniform_hinge_average(A,w):
    expected=A if A>=w else 0. if A<=-w else (A+w)**2/(4*w)
    value=quad(lambda z:max(A+z,0)/(2*w),-w,w,points=[-A] if abs(A)<w else None)[0]
    assert value==pytest.approx(expected,abs=1e-14)


def test_localized_dual_bounds_allow_arbitrary_radius_angular_correlation():
    rng=np.random.default_rng(9344)
    # Paired uniform midpoint shifts have exactly zero mean and a second
    # moment below the uniform continuum value used in the upper bound.
    z=(np.arange(1000)+.5)/1000*2-1
    for r,cut in [(.35,.388),(.4,.388),(.3878,.388),(.388,.388)]:
        C=.8; delta=.0005/(r*r*C);gamma=20000.;lam=100.
        R=rng.uniform(.25,.76,len(z));x=1-r/R;shift=delta*z
        cost=np.mean(C*(x-shift)**2)
        p=r**-4; xmin=1-r/cut;k=(6-4*xmin+xmin*xmin)*p;h=gamma*C-k
        if r>=cut:
            H=p+4*p*p/h+gamma*C*k*delta*delta/(3*h)
        elif xmin>delta:
            xv=(gamma*C*delta-2*p)/h
            xx=max(xmin,xv)
            H=max(0,p-4*p*xx+k*xx*xx-gamma*C*(xx-delta)**2)
        else:H=cut**-4
        assert np.mean((R>=cut)/R**4)<=gamma*cost+H
        A=1/(4*lam*C*r*r)-xmin/r;w=delta/r
        hinge=A if A>=w else 0 if A<=-w else (A+w)**2/(4*w)
        F=min(xmin,0)/r+hinge
        change=np.mean(min(1/cut,1/r)-np.minimum(1/cut,1/R))
        assert change<=lam*cost+F


def test_fixed_width_localized_source_closes_and_global_ablation_fails():
    pytest.importorskip('flint')
    bands=json.loads((ROOT/'results/local_work/trial_bands.json').read_text())
    q=validate_local_source(bands)
    assert q['certified_source'] and q['horizon']=='4.2'
    assert q['radial_width']=='.005' and q['angular_width']=='.0005'
    assert q['outward_margin_lower']>6e-4
    assert q['work_upper']>min(b['outward_initial_gap_lower'] for b in q['band_bounds'])
    assert q['support_lower']>.2 and q['support_upper']<.8


def test_failed_localized_source_cannot_be_used_by_tracers():
    pytest.importorskip('flint')
    from cosmolocal.classical_comparison import certify_classical
    bands=json.loads((ROOT/'results/local_work/trial_bands.json').read_text())
    q=validate_local_source(bands,horizon='4.8',cells_per_band=8,q_cells=64)
    assert not q['certified_source'] and 'work_upper' not in q
    with pytest.raises(ValueError):certify_classical(.4,.1,.2,q)


def test_malformed_label_cover_or_cut_is_rejected():
    pytest.importorskip('flint')
    good=dict(label_lower='0',label_upper='1',inner='.25',outer='.75')
    for bad in [good|{'label_lower':'.1'},good|{'label_upper':'.9'},good|{'inner':'.4'}]:
        with pytest.raises(ValueError):validate_local_source([bad],cells_per_band=1,q_cells=1)


def test_unusable_dual_multipliers_fail_closed():
    pytest.importorskip('flint')
    bands=[dict(label_lower='0',label_upper='1',inner='.25',outer='.75')]
    q=validate_local_source(bands,cells_per_band=8,q_cells=8,gammas=('1',))
    assert not q['certified_source'] and 'work_upper' not in q
    assert q['reason']=='no_concave_dual_multiplier'
