import numpy as np
import cantera as ct
import pytest
from combustion_bench.mechanism_compare import primary_for
from combustion_bench.nitrogen_budget import pool_matrix,inventory,reaction_structure,net_signature,NAMED,psr_budget,parcel_budget,mix_budget,ensure_closure,grid_for,POOLS,FAMILIES

@pytest.fixture(scope="module")
def states():return primary_for("gri30.yaml",30.,.55,5.,return_stages=True)

def test_pool_partition():
    g=ct.Solution("gri30.yaml");a=pool_matrix(g)
    assert a[0,g.species_index("N2")]==2
    assert a[3,g.species_index("N2O")]==2
    assert a[4,g.species_index("HCN")]==1
    np.testing.assert_array_equal(a[:5].sum(axis=0),a[6])
    np.testing.assert_array_equal(a[1]+a[2],a[5])

def test_signature_reversal_and_spectator():
    a=net_signature({"NO":1,"O":1,"N2":1},{"NO2":1,"N2":1})
    b=net_signature({"NO2":1},{"NO":1,"O":1})
    assert a==b and a in NAMED["NO_O_association"]

def test_reaction_families():
    g=ct.Solution("gri30.yaml");a,nu,labels,_=reaction_structure(g)
    assert set(labels)<=set(FAMILIES)
    assert sum(labels=="extended_Zeldovich")==3
    assert sum(labels=="NO_HO2_exchange")>=1
    assert np.max(abs(nu[6]))<1e-10
    for label in ("NO_HO2_exchange","NO_O_association","NO2_O_exchange","NO2_H_exchange","other_NO_NO2_exchange"):
        assert np.all(nu[5,labels==label]==0)

def test_psr_closure(states):
    _,info,fresh,psr=states
    r=psr_budget(fresh,psr,info["actual_psr_ms"],mass_residual=info["psr_mass_residual"],flow_residual=info["psr_flow_residual"]);ensure_closure(r)
    assert all(x["mass_residual"]==info["psr_mass_residual"] and x["flow_residual"]==info["psr_flow_residual"] for x in r["closure"])
    assert len(r["closure"])==len(POOLS)
    assert len(r["families"])==len(POOLS)*len(FAMILIES)

def test_mix_inventory(states):
    primary,*_=states;mixed,rows=mix_budget(primary,.5)
    assert len(rows)==7
    assert max(x["absolute_residual"] for x in rows)<1e-8
    assert inventory(mixed,1.5)[5]==pytest.approx(inventory(primary,1.)[5],abs=1e-12)
    assert inventory(mixed,1.5)[6]>inventory(primary,1.)[6]

def test_parcel_budget(states):
    primary,*_=states;mixed,_=mix_budget(primary,.25)
    r,end=parcel_budget(mixed,1.25,1e5,(1.,5.),"quench",n=1600)
    ensure_closure(r)
    assert len(r["closure"])==14 and end.T<mixed.T
    for c in r["closure"]:
        rr=[v for v in r["families"] if v["pool"]==c["pool"] and v["time_ms"]==c["time_ms"]]
        assert sum(v["net_mol_N_per_kg_primary"] for v in rr)==pytest.approx(c["integrated_net"],abs=1e-10)

def test_grid():
    t=grid_for((1.,5.,20.),100)
    assert t[0]==0 and t[-1]==.02 and .001 in t and .005 in t and np.all(np.diff(t)>0)
    with pytest.raises(ValueError):grid_for((5.,1.),100)

def test_default_api_preserved():
    a=primary_for("gri30.yaml",0.,.55,5.)
    assert len(a)==2
