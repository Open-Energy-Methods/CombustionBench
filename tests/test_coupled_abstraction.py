import numpy as np
import pytest
from combustion_bench.coupled_abstraction import *

def test_cube_roster_and_intervention():
    assert len(CUBE)==27 and len(MULTI)==20
    assert len({key(h,v) for h in STEPS for v in MULTI})==40
    r={k:[i] for i,k in enumerate(FAMILIES)}
    v=multipliers(4,r,.1,(-1,0,1))
    np.testing.assert_array_equal(v,np.exp([-.1,0,.1,0]))
    assert d16_stage(.05,(0,-1,0))=="CH4+OH__minus_05"
    with pytest.raises(ValueError):d16_stage(.05,(1,-1,0))

def test_anchored_and_mixed_exact_polynomial():
    for h in STEPS:
        vals={v:2+3*h*v[0]-4*h*v[1]+h*v[2]+2*h*h*v[0]*v[1]-3*h*h*v[1]*v[2]+5*h**3*np.prod(v)+.2*(h*v[0])**2 for v in CUBE}
        for v in CUBE:
            a,p,t,n,c=anchored(vals,v)
            assert abs(float(c))<1e-13
            assert np.isclose(p,2*h*h*v[0]*v[1]-3*h*h*v[1]*v[2])
            assert np.isclose(t,5*h**3*np.prod(v))
        assert np.isclose(mixed(vals,(0,1),h,1),2)
        assert np.isclose(mixed(vals,(1,2),h,1),-3)
        assert np.isclose(mixed(vals,(0,1,2),h,1),5)

def test_resolution_scales_noise_by_interaction_order():
    assert resolution([1.,2.],[1.01,2.01],[1.03,2.03],1e-8,3)["resolved"]
    assert not resolution([1.,2.],[1.01,2.01],[1.03,2.03],1e-3,3)["resolved"]
    assert not resolution([0.],[0.],[0.],0.,2)["resolved"]

def test_checkpoint_uses_raw_mass_fractions():
    raw=dict(z=np.array([0.,1.]),species=np.array(["A","B"]),Y=np.array([[.4,.5],[.6,.5]]),velocity=np.array([1.,2.]),T=np.array([400.,800.]))
    cp=checkpoint(raw);np.testing.assert_array_equal(cp["fields"]["A"],raw["Y"][0]);np.testing.assert_array_equal(cp["fields"]["velocity"],raw["velocity"])
