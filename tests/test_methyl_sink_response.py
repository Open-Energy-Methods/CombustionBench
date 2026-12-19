import json
import numpy as np
import pytest
from combustion_bench.methyl_sink_response import *

def row(i,a,b):
    return dict(reaction_index=i,signature=json.dumps(sorted([sorted(a.items()),sorted(b.items())])),reactant_CH3=a.get("CH3",0.),product_CH3=b.get("CH3",0.))
def test_excludes_abstraction_and_is_orientation_neutral():
    for a,b,w in [
        ({"CH4":1.,"O":1.},{"CH3":1.,"OH":1.},"CH4+O"),
        ({"CH3":1.,"OH":1.},{"CH2":1.,"H2O":1.},"CH3+OH"),
        ({"CH3":1.,"O2":1.},{"CH3O2":1.},"CH3+O2"),
        ({"CH3":1.,"H":1.},{"CH4":1.},"CH3+H_assoc"),
        ({"CH3":2.},{"C2H6":1.},"2CH3_assoc_C2H6"),
        ({"CH3":2.},{"CH4":1.,"CH2":1.},"2CH3_other"),
        ({"CH3":1.,"OH":1.},{"CH3":1.,"O":1.,"H":1.},"CH3_stoichiometric_spectator"),
        ({"CH3":1.,"HCO":1.},{"CH4":1.,"CO":1.},"other_net_CH3")]:
        assert family(row(0,a,b))==family(row(0,b,a))==w

def test_registered_real_gri30_partition():
    import cantera as ct
    gas=ct.Solution("gri30.yaml");rows=family_roster(gas)[-1];by=partition(rows)
    assert len(stages(by))==43
    assert {k:len(by[k]) for k in TARGETS}==dict(zip(TARGETS,[2,6,2,2,1,1,3]))
    assert len(set(sum(by.values(),[])))==len(rows)
    assert not set(sum([by[k] for k in TARGETS],[]))&set(sum([by[k] for k in PARTITION[7:10]],[]))
    for stage in stages(by):
        ids,h=stage_info(stage,by);v=multiplier(gas.n_reactions,ids,h)
        assert np.all(v[ids]==np.exp(h)) and np.all(v[[i for i in range(len(v)) if i not in ids]]==1)
    by["2CH3_assoc_C2H6"]=[]
    assert not any(s.startswith("2CH3_assoc_C2H6") for s in stages(by))
    with pytest.raises(ValueError):stage_info("2CH3_assoc_C2H6__plus_05",by)

def test_signed_budget_and_two_methyl_stoichiometry():
    rows=[row(0,{"CH3":2.},{"C2H6":1.}),row(1,{"O":1.,"CH3":1.},{"CH2O":1.,"H":1.})]
    raw=dict(z=np.array([0.,1.]),forward=np.array([[3.,3.],[-1.,-1.]]),reverse=np.array([[1.,1.],[2.,2.]]))
    a=budget_array(raw,rows,0.,1.)
    np.testing.assert_array_equal(a,[[2.,6.,-4.,8.],[2.,-1.,3.,3.]])
    assert np.isclose(a[:,2].sum(),-1.)

def test_response_resolution_unchanged():
    assert not response_diagnosis(0.,0.,0.,0.)["resolved"]
    assert response_diagnosis(.2,.2,.201,1e-8)["resolved"]
    assert not response_diagnosis(.2,.2,.3,1e-8)["resolved"]

def test_all_rates_real_cantera_closes():
    import cantera as ct
    gas=ct.Solution("gri30.yaml");gas.TPX=1400.,5*ct.one_atm,{"CH3":.001,"O2":.15,"CH4":.05,"H2":.05,"AR":.749}
    rows=family_roster(gas)[-1];by=partition(rows);X=np.tile(gas.X[:,None],(1,2))
    s=dict(grid_m=np.array([0.,.001]),T_K=np.array([1400.,1400.]),X=X)
    f,r,tot,corr=all_rates(gas,s,gas.P,rows,by["CH3+O2"],.1)
    a=[q["reactant_CH3"] for q in rows];b=[q["product_CH3"] for q in rows]
    assert closure_error(*directional_rates(f,r,a,b),tot)<RATE_CLOSURE_LIMIT
    assert corr<1e-12 and all(gas.multiplier(i)==1. for i in range(gas.n_reactions))
