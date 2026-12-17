import cantera as ct
import numpy as np
import pytest
from combustion_bench.quench import primary_state,study_case,frozen_mix
from combustion_bench.rate_sensitivity import GROUPS,FIELDS,groups,apply,simulate,sensitivity

@pytest.fixture(scope="module")
def primary():return primary_state(30.,.55,5.)

def test_groups():
    g=ct.Solution("gri30.yaml");m=groups(g)
    assert set(m)==set(GROUPS) and m["CO_OH"]==[98] and len(m["extended_Zeldovich"])==3
    assert sum(map(len,m.values()))==len(set(j for v in m.values() for j in v))

def test_multiplier_both_directions(primary):
    g,_=frozen_mix(primary,.25);j=groups(g)["CO_OH"][0]
    f=g.forward_rates_of_progress.copy();r=g.reverse_rates_of_progress.copy()
    apply(g,[j],1.25)
    assert g.multiplier(j)==1.25
    np.testing.assert_allclose(g.forward_rates_of_progress[j],1.25*f[j],rtol=1e-8)
    np.testing.assert_allclose(g.reverse_rates_of_progress[j],1.25*r[j],rtol=1e-8)

def test_invalid_multiplier(primary):
    g,_=frozen_mix(primary,.25)
    with pytest.raises(ValueError):apply(g,[0],0.)
    with pytest.raises(ValueError):apply(g,[0,0],1.25)

def test_baseline(primary):
    a=simulate(primary,.25,1e5);b=study_case(primary,.25,1e5,n_per_interval=320)
    for x,y in zip(a,b,strict=True):
        for k in FIELDS[:5]:assert x[k]==pytest.approx(y["exit_"+k],rel=1e-3,abs=.001 if k=="T_K" else 1e-9)

def test_perturbation_and_isolation(primary):
    t=primary.T;y=primary.Y.copy()
    a=simulate(primary,.25,5e5,"CO_OH",.8)
    b=simulate(primary,.25,5e5,"CO_OH",1.25)
    assert abs(a[-1]["CO_mol_per_kg_primary"]-b[-1]["CO_mol_per_kg_primary"])>1e-12
    assert primary.T==t and np.array_equal(primary.Y,y)
    assert all(primary.multiplier(j)==1 for j in range(primary.n_reactions))
    assert max(x["N_atom_residual"] for x in a+b)<1e-7

def test_log_secant():
    a=sensitivity(.8**2,1.,1.25**2,.8,1.25)
    assert a["log_output_secant"]==pytest.approx(2.)
    assert np.isnan(sensitivity(-1.,0.,1.,.5,2.)["baseline_normalized_secant"])
    with pytest.raises(ValueError):sensitivity(1.,1.,1.,.7,1.25)

def test_unit_factor_identity(primary):
    a=simulate(primary,.25,1e5);b=simulate(primary,.25,1e5,"CO_OH",1.)
    for x,y in zip(a,b,strict=True):
        for k in FIELDS:assert x[k]==pytest.approx(y[k],abs=1e-10,rel=1e-7)
