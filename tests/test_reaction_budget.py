import numpy as np
import cantera as ct
import pytest
from combustion_bench.quench import primary_state,frozen_mix
from combustion_bench.reaction_budget import TARGETS,stoich_matrix,inventory,rate_components,sample_grid,trace,require_closure

@pytest.fixture(scope="module")
def primary():return primary_state(0.,.55,5.)

def test_grid():
    t=sample_grid(100)
    assert t[0]==0 and t[-1]==.02 and np.all(np.diff(t)>0)
    for x in (.001,.005,.02):assert x in t
    with pytest.raises(ValueError):sample_grid(10)

def test_stoich_sum(primary):
    nu=stoich_matrix(primary)
    assert nu.shape==(5,primary.n_reactions)
    np.testing.assert_array_equal(nu[4],nu[1]+nu[2])

def test_instantaneous_rates(primary):
    nu=stoich_matrix(primary);net,p,d=rate_components(primary,1.,nu)
    assert np.all(p>=0) and np.all(d>=0)
    np.testing.assert_allclose(net,p-d,rtol=1e-7,atol=1e-8)
    expected=1000*primary.net_production_rates[primary.species_index("CO")]/primary.density
    assert net[0].sum()==pytest.approx(expected,abs=1e-8)

def test_inventory_units(primary):
    x=inventory(primary,1.)
    assert x[0]==pytest.approx(1000*primary["CO"].Y[0]/primary.molecular_weights[primary.species_index("CO")])
    assert x[-1]==pytest.approx(x[1]+x[2])
    mixed,_=frozen_mix(primary,.5)
    np.testing.assert_allclose(inventory(mixed,1.5),x,rtol=1e-7,atol=1e-10)

@pytest.fixture(scope="module")
def result(primary):return trace(primary,.25,1e5,n=1600)

def test_integrated_closure(result):
    assert len(result["closure"])==15
    require_closure(result)
    assert {r["species"] for r in result["closure"]}==set(TARGETS)

def test_reaction_sum(result):
    for c in result["closure"]:
        rows=[r for r in result["paths"] if r["species"]==c["species"] and r["time_ms"]==c["time_ms"]]
        assert sum(r["net_mol_per_kg_primary"] for r in rows)==pytest.approx(c["integrated_net"],abs=1e-12)
        for r in rows:
            assert r["net_mol_per_kg_primary"]==pytest.approx(r["gross_production_mol_per_kg_primary"]-r["gross_destruction_mol_per_kg_primary"],abs=1e-10)

def test_trace_checkpoints(result):
    assert [r["time_ms"] for r in result["snapshots"]]==pytest.approx([0,1,5,20])
    assert result["snapshots"][-1]["T_K"]<result["snapshots"][0]["T_K"]

def test_no_mutation(primary):
    old=primary.T; y=primary.Y.copy()
    trace(primary,.25,0.,n=200)
    assert primary.T==old
    np.testing.assert_array_equal(primary.Y,y)

def test_fail_closed():
    with pytest.raises(RuntimeError):require_closure({"closure":[{"closure_pass":False}]})
