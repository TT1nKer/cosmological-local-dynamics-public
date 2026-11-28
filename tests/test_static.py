import numpy as np
import pytest
from cosmolocal.static import StaticPlummer,joint_static_value
from cosmolocal.model import extrema


def test_classical_point_mass_limit_and_fold():
    p=StaticPlummer(scale=1e-6)
    assert p.fold_radius==pytest.approx(4**(-1/3),rel=1e-10)
    for j in [.01,.2,.45]:
        assert p.outer_barrier(j)==pytest.approx(extrema(j)[1],rel=1e-10)
    assert p.outer_barrier(p.circular_j(p.fold_radius)*1.001) is None


def test_same_invariants_do_not_identify_the_connected_component():
    p=StaticPlummer();j=.2;b=p.outer_barrier(j)
    E=p.effective(b,j)-.05
    roots=p.turning_radii_polynomial(E,j)
    assert len(roots)==3
    states=[]
    for r in [(roots[0]+roots[1])/2,roots[2]*1.1]:
        states.append(np.array([r,0,0,np.sqrt(2*(E-p.effective(r,j))),np.sqrt(j)/r,0]))
    inner,outer=map(p.classify,states)
    assert inner['bound'] and not outer['bound']
    assert inner['energy']==pytest.approx(outer['energy'])
    assert inner['j']==pytest.approx(outer['j'])
    assert outer['barrier_gap']>0 and not outer['inner_component']


def test_cartesian_joint_barrier_is_the_classical_effective_potential_gap():
    rng=np.random.default_rng(7001);p=StaticPlummer(mass=1.03,alpha=.77)
    for _ in range(100):
        q=rng.normal(size=3);q*=rng.uniform(.1,.8)/np.linalg.norm(q)
        y=np.r_[q,rng.normal(size=3)];b=rng.uniform(.9,1.3)
        c=p.classify(y)
        assert joint_static_value(y,b,p)==pytest.approx(c['energy']-p.effective(b,c['j']),abs=5e-14)
