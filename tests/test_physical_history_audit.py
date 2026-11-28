"""Check time derivatives, observed-redshift inversion and regular growing orbits."""
from pathlib import Path
import sys

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_expansion_history import A1, A2, Background, choose_control
from audit_escape_initial_state import ComovingField, early_bound, load_states
from fit_expansion_geometry import light_cone
from screen_growing_and18 import advance, clock
from validate_common_past_edge import PhysicalModel


@pytest.mark.parametrize('rolling,delta',[(0.,-.003),(0.,.003),(.02,.00045)])
def test_dark_energy_conservation_in_actual_scale(rolling,delta):
    bg=Background(rolling=rolling)
    A=np.linspace(.33,.87,43)
    a,h,hd,x,y=bg.quantities(A,delta)
    step=5e-7
    plus,minus=(bg.quantities(A+d,delta) for d in (step,-step))
    d_da=np.log(plus[0]/minus[0])
    np.testing.assert_allclose((plus[3]-minus[3])/d_da,-3*y,atol=2e-8)
    np.testing.assert_allclose((plus[1]-minus[1])/d_da*h,hd,atol=2e-8)
    np.testing.assert_allclose(h*h-bg.omega/a**3,x,atol=2e-14)
    np.testing.assert_allclose(bg.quantities(np.array([A1,A2]),delta)[3],bg.reference(np.array([A1,A2]))[2])


def test_nonphantom_control_has_an_active_amplitude_limit():
    bg=Background(rolling=.02)
    limit,control=choose_control(bg)
    grid=np.linspace(A1,A2,5001)
    assert .0004<control<.0005
    for sign in (-1,1):
        _,_,_,x,y=bg.quantities(grid,sign*control)
        assert min(x)>0 and min(y)>0
    assert min(np.min(bg.quantities(grid,sign*limit*1.01)[4]) for sign in (-1,1))<0


def test_fixed_redshift_light_cone_agrees_with_time_domain_integration():
    bg=Background()
    delta=.003
    zs=np.array([.23,.51,.93,1.48,2.33])
    h,chi=light_cone(bg,delta,zs)
    # Evolve the actual redshift and radial conformal distance backward in proper time.
    def rhs(t,y):
        A=(np.sqrt(.3/.7)*np.sinh(1.5*np.sqrt(.7)*t))**(2/3)
        H=bg.quantities(A,delta)[1]
        return [-H*(1+y[0]),-(1+y[0])]
    def event(z):
        def hit(t,y):
            return y[0]-z
        return hit
    sol=solve_ivp(rhs,(bg.clock(1.),bg.clock(.28)),[0.,0.],events=[event(z) for z in zs],
                  rtol=5e-12,atol=5e-14,method='DOP853',max_step=.012)
    np.testing.assert_allclose([v[0,1] for v in sol.y_events],chi,atol=2e-10)
    bg0=Background()
    legacy=np.array([quad(lambda z:1/np.sqrt(.3*(1+z)**3+.7),0,z)[0] for z in zs])
    np.testing.assert_allclose(light_cone(bg0,0.,zs)[1],legacy,atol=3e-12)
    assert h[1]!=pytest.approx(bg0.reference(1/(1+zs[1]))[0])


def test_bound_excludes_both_archived_growing_modes_before_a02():
    env,cases=load_states()
    for resolved,mass,case in cases:
        field=ComovingField(PhysicalModel(mass,env['center'],resolved))
        rec=early_bound(Background(),field,np.array(case['common_q_mpc']),np.array(case['common_P_mpc']))
        rows=rec['cutoffs']
        assert rows[3]['cutoff_a']==.02 and rows[3]['H0_P0_norm_interval_kms'][0]>1.
        assert rows[-1]['H0_P0_norm_interval_kms'][0]>(30 if resolved else 50)
        assert rec['refinement_max_H0_P_difference_kms']<2e-6


def test_regular_launch_in_constant_force_has_an_exact_first_integral():
    # In matter+Lambda with a growing excess mass, P(t)=F*t exactly for constant F.
    force = np.array([.05,-.03,.07])
    class Constant:
        def force(self,q):
            return np.broadcast_to(force,q.shape)
    bg=Background()
    start=.001
    q0=np.array([[.3,.5,.8]])
    q,p=advance(Constant(),q0,clock(bg,0.,start,500),start)
    np.testing.assert_allclose(p[0],force*bg.clock(1.),rtol=3e-9)
    shift=quad(lambda a:bg.clock(a)/(a**3*bg.reference(a)[0]),0.,1.)[0]
    np.testing.assert_allclose(q[0],q0[0]+force*shift,atol=1e-9)


def test_rolling_clock_handles_batched_nodes_in_scale_factor():
    bg=Background(rolling=.02)
    a=np.array([[.25,.30,.4],[.71,.87,1.]])
    t=bg.clock(a)
    expected=np.array([quad(lambda u:1/(u*bg.reference(u)[0]),0.,v)[0] for v in a.flat]).reshape(a.shape)
    np.testing.assert_allclose(t,expected,rtol=5e-13)
    for term in bg.shape(a):
        assert term.shape==a.shape
    assert bg.shape(a)[0][1,2]==0.


def test_refitting_the_observer_excludes_the_target_velocity():
    from check_growing_astrometry import observer_check
    from read_escape_edge_astrometry import equatorial_basis_galactic
    basis=np.stack([equatorial_basis_galactic(a,d) for a,d in ((0,5),(90,-30),(210,60),(120,0),(305,-70))])
    offset=np.array([12.,-25.,7.])
    residuals=-basis[:,1:,:]@offset
    residuals[-1]+=[45.,18.]
    rows=[dict(observation_cov_muasyr_squared=np.diag([10.,15.]),D_mpc=1.2,
               models={'fixed':dict(residual_kms=r.tolist())}) for r in residuals]
    observer_check(rows,basis)
    held=rows[-1]['models']['fixed']['exploratory_observer_leave_one_out']
    np.testing.assert_allclose(held['observer_delta_galactic_kms'],offset,atol=1e-12)
    np.testing.assert_allclose(held['residual_kms'],[45.,18.],atol=1e-12)
