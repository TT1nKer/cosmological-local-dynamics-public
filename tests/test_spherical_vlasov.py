import numpy as np
import pytest
from scipy.integrate import quad
from cosmolocal.spherical_vlasov import RadialMassMesh,ranked_enclosed_mass,kurth_radial_sample,evolve_spherical
from cosmolocal.model import ConstantTide


def test_radial_cell_mass_force_and_energy():
    # A uniform sphere on exactly four cells has known force and energy.
    dr=.1;edges=np.arange(5)*dr;M=1.3
    cells=M*np.diff(edges**3)/edges[-1]**3
    mesh=RadialMassMesh(dr,cells)
    r=np.linspace(0,1,101)
    assert np.max(abs(mesh.enclosed(r)-M*np.minimum((r/.4)**3,1)))<1e-14
    assert mesh.gravitational_energy()==pytest.approx(-3*M*M/(5*.4),abs=1e-13)
    rng=np.random.default_rng(7);rad=rng.uniform(0,.7,901);w=rng.random(901);w/=w.sum()
    mesh=RadialMassMesh.deposit(rad,w,.013)
    assert mesh.cells.sum()==pytest.approx(1,abs=5e-16)
    assert np.all(np.diff(mesh.enclosed(np.linspace(0,1,5001)))>=-1e-15)
    # Independently integrate the field energy, including its exterior tail.
    limit=len(mesh.cells)*mesh.dr
    energy=-.5*quad(lambda x:(mesh.enclosed(x)/x)**2,0,limit,points=np.arange(1,len(mesh.cells))*mesh.dr,epsabs=1e-12,limit=400)[0]-.5/limit
    assert mesh.gravitational_energy()==pytest.approx(energy,abs=1e-11)


def test_ranked_shells_handle_coincidence_and_pair_energy():
    r=np.array([.4,.2,.4,.9]);w=np.array([.1,.2,.3,.4]);m=ranked_enclosed_mass(r,w)
    assert np.max(abs(m-np.array([.4,.1,.4,.8])))<1e-15
    W=-np.sum(w*m/r)
    pair=-sum(w[i]*w[j]/max(r[i],r[j]) for i in range(4) for j in range(i))-.5*np.sum(w*w/r)
    assert W==pytest.approx(pair)


def test_sobol_reduced_kurth_distribution_and_canonical_kick():
    q,v,w=kurth_radial_sample(15,R0=1,U0=0,C=1)
    assert w@np.sum(q*q,axis=1)==pytest.approx(.6,abs=1e-5)
    assert w@np.sum(v*v,axis=1)==pytest.approx(.6,abs=5e-5)
    S=np.sum(q*q+v*v,axis=1);L=q[:,0]*v[:,1]
    assert np.max(S-L*L)<1
    qk,vk,wk=kurth_radial_sample(15,R0=1,U0=0,C=1,kick=.1)
    assert np.array_equal(qk,q) and np.array_equal(wk,w)
    assert np.array_equal(vk[:,1],v[:,1])
    assert abs(w@np.sum(q*(vk-v),axis=1))<1e-6


def test_self_gravity_update_mass_and_angular_momentum():
    q,v,w=kurth_radial_sample(11,R0=1,U0=.2,C=1)
    run=evolve_spherical(q,v,w,horizon=.3,dt=.002,bg=ConstantTide(0),dr=.02)
    assert run['summary']['mass']==1
    assert run['summary']['max_angular_momentum_error']<2e-14
    assert run['summary']['max_energy_work_error']<2e-4
