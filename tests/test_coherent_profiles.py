import numpy as np
import pytest
from scipy.integrate import solve_ivp,quad
from cosmolocal.coherent_profiles import normalized_amplitude,radial_residual_supremum
from cosmolocal.spherical_vlasov import RadialMassMesh


def test_mesh_potential_independent_shell_integral():
    mesh=RadialMassMesh(.1,np.array([.2,.4,.1,.3]))
    for r in [0,.03,.1,.26,.4,1.]:
        # Integrate the shell-theorem force from r to the known external tail.
        if r<.4:
            val=-quad(lambda u:mesh.enclosed(u)/u**2,r,.4,points=[x for x in [.1,.2,.3] if r<x<.4],epsabs=1e-12)[0]-1/.4
        else:val=-1/r
        assert mesh.potential(r)==pytest.approx(val,abs=2e-12)


def test_residual_supremum_includes_all_cell_and_annulus_endpoints():
    mesh=RadialMassMesh(.031,np.arange(1,17,dtype=float)/136)
    R=.47;C=.3744;aa=np.array([.05,.17,.333,.7,.97])
    exact=radial_residual_supremum(mesh,R,C,aa)
    for a,bound in zip(aa,exact):
        r=np.linspace(a*R,R,50001)
        measured=np.max(abs(mesh.enclosed(r)/r**3-1/R**3))*R*R/np.sqrt(C)
        assert measured<=bound+1e-12
        assert measured==pytest.approx(bound,rel=1e-4)


def test_logarithmic_amplitude_bound_under_known_central_residual():
    rng=np.random.default_rng(42);q=rng.normal(size=(20,2))*.1;v=rng.normal(size=(20,2))*.2
    R=.4;C=.3744;omega=np.sqrt(C)/R**2;T=8
    A0,L0=normalized_amplitude(q,v,R,0,C)
    # Exact constant additional force coefficient; solve independently in physical coordinates.
    delta=.3
    z0=np.r_[q.ravel(),v.ravel()]
    sol=solve_ivp(lambda t,z:np.r_[z[40:],(-omega**2+delta)*z[:40]],(0,T),z0,
                  method='DOP853',rtol=2e-12,atol=2e-14,dense_output=True,max_step=.02)
    for t in np.linspace(0,T,91):
        z=sol.sol(t);A,L=normalized_amplitude(z[:40].reshape(20,2),z[40:].reshape(20,2),R,0,C)
        assert np.max(abs(L-L0))<1e-11
        assert np.all(A<=A0*np.exp(.5*abs(delta)*R*R/np.sqrt(C)*t)+1e-11)
