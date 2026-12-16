import numpy as np
import pytest
from combustion_bench.residence_audit import mass_flow_for_time,psr_audit,audit_network_point,extinction_bracket
from combustion_bench.reactor_network import network_point
def test_flow_basis():
    assert mass_flow_for_time(8.,.0003,.0001,.002,"nominal_inlet")==pytest.approx(.4)
    assert mass_flow_for_time(8.,.0003,.0001,.002,"actual_inventory")==pytest.approx(.15)
@pytest.mark.parametrize("basis",["bad"])
def test_invalid_basis(basis):
    with pytest.raises(ValueError):mass_flow_for_time(8.,.0003,.0001,.002,basis)
def test_invalid_time():
    with pytest.raises(ValueError):mass_flow_for_time(8.,.0003,.0001,0.,"nominal_inlet")
def test_actual_mass_definition():
    _,a=psr_audit(30.,.55,2.,"nominal_inlet")
    _,b=psr_audit(30.,.55,2.,"actual_inventory")
    assert a["actual_inventory_ms"]==pytest.approx(1000*a["final_mass_kg"]/a["mdot_in_kg_s"])
    assert a["actual_inventory_ms"]<2.
    assert b["actual_inventory_ms"]==pytest.approx(2.,rel=1e-5)
    assert a["actual_to_nominal"]==pytest.approx(a["initial_hot_density_kg_m3"]/a["inlet_density_kg_m3"],rel=1e-5)
def test_legacy_reproduction():
    a=audit_network_point(0.,.55,2.,"nominal_inlet")
    b=network_point(0.,.55)
    for k in ("T_psr_K","T_exit_K","no_exit_ppmvd15","co_exit_ppmvd15"):
        assert a[k]==pytest.approx(b[k],rel=1e-6,abs=1e-7)
def test_closure_and_extinction_bracket():
    a=extinction_bracket(0.,2.,"actual_inventory")
    assert a["bracket_width"]<=.001 and a["T_cold_K"]<1000<=a["T_hot_K"]
    assert a["actual_ms_hot"]==pytest.approx(2.,rel=1e-5)
