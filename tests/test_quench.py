import numpy as np
import pytest
from combustion_bench.quench import frozen_mix,pollutant_metrics,cool_parcel,primary_state,study_case

@pytest.fixture(scope="module")
def primary():
    return primary_state(0.,.55,5.)

def test_zero_air_identity(primary):
    g,_=frozen_mix(primary,0.)
    assert g.T==pytest.approx(primary.T,abs=1e-6)
    np.testing.assert_allclose(g.Y,primary.Y,atol=1e-12)

def test_mixing_inventory(primary):
    g,c=frozen_mix(primary,.5)
    assert c["mixed_mass_per_primary_kg"]==1.5
    assert max(c["mix_element_residual"],c["mix_enthalpy_residual_scaled"],c["mix_species_residual"])<1e-7
    a,b=pollutant_metrics(primary,1.),pollutant_metrics(g,1.5)
    for sp in ("CO","NO","NO2","NOx"):
        assert a[sp+"_mol_per_kg_primary"]==pytest.approx(b[sp+"_mol_per_kg_primary"],rel=1e-8,abs=1e-12)
    assert b["CO_ppmvd"]<a["CO_ppmvd"] and g.T<primary.T

@pytest.mark.parametrize("ratio",[-.1,float("nan")])
def test_bad_ratio(primary,ratio):
    with pytest.raises(ValueError):frozen_mix(primary,ratio)

def test_adiabatic_closure(primary):
    g,_=frozen_mix(primary,.25)
    row=cool_parcel(g,0.,(1.,5.))[-1]
    assert row[2]["heat_removed_J_per_kg_mixed"]==pytest.approx(0.,abs=1e-8)
    assert row[2]["energy_residual_scaled"]<1e-7

def test_cooling_balance(primary):
    g,_=frozen_mix(primary,.25)
    _,end,c=cool_parcel(g,5e5,(1.,5.))[-1]
    assert end.T<g.T and c["heat_removed_J_per_kg_mixed"]>0
    assert c["energy_residual_scaled"]<5e-4
    assert max(c["element_residual"],c["mass_residual"],c["pressure_residual"])<1e-6

def test_no_mutation(primary):
    t=primary.T;y=primary.Y.copy()
    study_case(primary,.25,1e5,(1.,))
    assert primary.T==t
    np.testing.assert_array_equal(primary.Y,y)

def test_sample_validation(primary):
    with pytest.raises(ValueError):cool_parcel(primary,0.,(5.,1.))
    with pytest.raises(ValueError):cool_parcel(primary,-1.)

def test_nox_sum(primary):
    v=pollutant_metrics(primary,1.)
    assert v["NOx_mol_per_kg_primary"]==pytest.approx(v["NO_mol_per_kg_primary"]+v["NO2_mol_per_kg_primary"])
    assert v["NOx_ppmvd"]==pytest.approx(v["NO_ppmvd"]+v["NO2_ppmvd"])

def test_sampling_refinement(primary):
    g,_=frozen_mix(primary,.25)
    _,a,x=cool_parcel(g,5e5,(5.,),n_per_interval=160)[0]
    _,b,y=cool_parcel(g,5e5,(5.,),n_per_interval=320)[0]
    assert a.T==pytest.approx(b.T,rel=1e-6)
    assert abs(x["heat_removed_J_per_kg_mixed"]-y["heat_removed_J_per_kg_mixed"])<500.
