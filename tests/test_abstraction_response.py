import numpy as np
import pytest
from combustion_bench.abstraction_response import *

def test_multiplier_and_stages():
    assert len(STATES)==19 and len(set(STATES))==19
    r={k:[i] for i,k in enumerate(FAMILIES)}
    for stage in STATES:
        ids,h=stage_info(stage,r); v=multiplier(4,ids,h)
        assert np.all(v[[i for i in range(4) if i not in ids]]==1.)
        assert np.all(v[ids]==np.exp(h))
    with pytest.raises(ValueError):multiplier(4,[0,0],.05)

def test_response_resolution_and_cancellation():
    h=.05
    assert np.allclose(central(np.exp(h)*np.array([2.,-3.]),np.exp(-h)*np.array([2.,-3.]),h,1.),[2.0008334375,-3.0012501563])
    assert response_diagnosis([1.,2.],[1.01,2.01],[1.03,2.03],1e-6)["resolved"]
    assert not response_diagnosis([1.,2.],[1.01,2.01],[2.,4.],1e-6)["resolved"]
    assert not response_diagnosis([0.],[0.],[0.],0.)["resolved"]
    assert not response_diagnosis([.01],[.01],[.01],.001)["resolved"]

def test_target_roster_real_cantera():
    import cantera as ct
    gas=ct.Solution("gri30.yaml")
    rows=family_roster(gas)[-1]
    assert target_roster(rows)=={"CH4+H":[52],"CH4+OH":[97],"CH4+O":[10]}
    for ids in target_roster(rows).values():assert all(gas.reaction(i).reversible for i in ids)

def test_native_checkpoint_real_cantera():
    import cantera as ct
    gas=ct.Solution("gri30.yaml");gas.TPX=600,ct.one_atm,{"CH4":.1,"O2":.2,"AR":.7}
    z=np.array([0.,.001,.002]);T=np.array([600.,700.,800.]);x=np.tile(gas.X[:,None],(1,3))
    case=dict(z_m=z,T_K=T,pressure_Pa=ct.one_atm,mdot_kg_m2_s=.2)
    raw=dict(z=z,T=T,X=x,species=np.array(gas.species_names))
    cp,correction=native_checkpoint(gas,raw,case)
    assert correction<1e-14 and np.array_equal(cp["grid"],z)
    assert np.allclose(np.array([cp["fields"][s] for s in gas.species_names]).sum(axis=0),1.)
    assert cp["fields"]["velocity"][2]>cp["fields"]["velocity"][0]
