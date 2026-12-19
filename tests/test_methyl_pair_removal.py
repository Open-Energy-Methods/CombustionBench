import numpy as np
import pytest
from combustion_bench.methyl_pair_removal import *

def test_factorial_schedule_complete_and_topologically_sorted():
    seen={key(v):v for v in INHERITED}
    assert len(CUBE)==25 and len(new_plan())==38 and len(control_plan())==16
    for stage,v,start in new_plan():
        assert start in seen and stage not in seen
        seen[stage]=v
    assert {key(v) for v in CUBE}<=set(seen)
    assert all(f"restore__{key(c)}__{key(BASE)}" in seen for c in CORNERS)
    assert factors((1,1))[0]==np.exp(-.1) and factors((END,END)).tolist()==[0.,0.]

def test_vector_exact_zero_and_nontarget_unity():
    by={TARGETS[0]:[1,3],TARGETS[1]:[4]}
    np.testing.assert_array_equal(vector(6,by,(END,2)),[1.,0.,1.,0.,.5,1.])
    np.testing.assert_array_equal(vector(6,by,BASE),np.ones(6))
    with pytest.raises(ValueError):vector(6,{TARGETS[0]:[],TARGETS[1]:[4]},BASE)
    with pytest.raises(ValueError):vector(6,{TARGETS[0]:[4],TARGETS[1]:[4]},BASE)

def test_additive_interaction_and_resolution():
    vals={v:2+3*FACTORS[v[0]]-5*FACTORS[v[1]]+7*(FACTORS[v[0]]-1)*(FACTORS[v[1]]-1) for v in CUBE}
    for v in CUBE:
        pred,term=additive(vals,v)
        assert np.isclose(term,7*(FACTORS[v[0]]-1)*(FACTORS[v[1]]-1))
        assert np.isclose(pred+term,vals[v])
    assert finite_resolution(.2,.201,1e-8,1.)["resolved"]
    assert not finite_resolution(.1,.2,1e-8,1.)["resolved"]
    assert not finite_resolution(0.,0.,0.,1.)["resolved"]

def test_real_cantera_disabled_both_directions():
    import cantera as ct
    gas=ct.Solution("gri30.yaml");gas.TPX=1450.,5*ct.one_atm,{"CH3":.001,"O2":.15,"CH4":.05,"C2H6":.01,"AR":.789}
    rows=family_roster(gas)[-1];by=partition(rows);X=np.tile(gas.X[:,None],(1,2))
    s=dict(grid_m=np.array([0.,.001]),T_K=np.array([1450.,1450.]),X=X)
    f,r,tot,corr=rates(gas,s,gas.P,rows,by,(END,END))
    idx=[j for j,q in enumerate(rows) if q["reaction_index"] in by[TARGETS[0]]+by[TARGETS[1]]]
    assert np.all(f[idx]==0.) and np.all(r[idx]==0.) and all(gas.multiplier(i)==1. for i in range(gas.n_reactions))
    assert closure_error(*directional_rates(f,r,[q["reactant_CH3"] for q in rows],[q["product_CH3"] for q in rows]),tot)<RATE_CLOSURE_LIMIT
    assert corr<1e-12
