import numpy as np
import pytest
pytest.importorskip('flint')
from cosmolocal.robust import Budget,certify
from cosmolocal.validated import check_candidate
from cosmolocal.tides import initial_state


def test_ball_arithmetic_proves_a_positive_force_bound():
    y=initial_state(.3,.02,.24);K=np.zeros((3,3));B=Budget(1,1,1)
    c=certify(y,.05,K,B,route='amplitude',full_angular=True,
               forcing_bound=lambda b:(6-b)/(9*(3-b)**2),outer_radii=[.8])
    check=check_candidate(y,.05,K,B,c,companion=dict(mass=1,distance_lower=3))
    assert c['certified'] and check['positive']


def test_ball_arithmetic_declines_failed_geometry_and_negative_gap():
    K=np.zeros((3,3));B=Budget(1,1,1);y=np.array([.3,0,0,0,100.,0])
    c=dict(inner_radius=0,outer_radius=.3,route='amplitude')
    assert not check_candidate(y,.05,K,B,c)['positive']
    c['outer_radius']=.8
    assert not check_candidate(y,.05,K,B,c)['positive']


def test_ball_checker_rejects_an_unmodelled_off_diagonal_nominal_tide():
    K=np.zeros((3,3));K[0,1]=K[1,0]=.01
    with pytest.raises(ValueError):
        check_candidate(initial_state(),.05,K,Budget(1,1,1),
                        dict(inner_radius=0,outer_radius=.8,route='variation'))


def test_ball_checker_does_not_silently_drop_a_custom_force_envelope():
    y=initial_state(.3,.02,.24);K=np.zeros((3,3));B=Budget(1,1,1)
    c=certify(y,.05,K,B,route='amplitude',full_angular=True,
              forcing_bound=lambda b:.02+0*b,outer_radii=[.8])
    with pytest.raises(ValueError):check_candidate(y,.05,K,B,c)
