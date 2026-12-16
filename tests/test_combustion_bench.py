import math
import cantera as ct
import pytest
from combustion_bench import thermotwin_screening as tt
from combustion_bench.compare import reference_point_check,tad_shift_vs_h2
from combustion_bench.flame_speed import laminar_flame_speed
from combustion_bench.mixtures import fuel_composition,make_unburnt,o2_dry_pct,ppmvd_at_ref_o2
from combustion_bench.reactor_network import lean_blowout_phi,network_point
def test_fuel_composition():
    for h in (0,10,30,100):assert math.isclose(sum(fuel_composition(h).values()),1.)
    assert fuel_composition(0)=={"CH4":1.} and fuel_composition(100)=={"H2":1.}
@pytest.mark.parametrize("bad",(-1.,100.5))
def test_invalid_fuel(bad):
    with pytest.raises(ValueError):fuel_composition(bad)
def test_o2_correction():
    g=ct.Solution("gri30.yaml")
    g.TPX=1500.,101325.,{"O2":.15,"CO":1e-4,"N2":.8499}
    assert ppmvd_at_ref_o2(g,"CO")==pytest.approx(100.)
    g.TPX=1500.,101325.,{"O2":.10,"CO":1e-4,"N2":.8999}
    assert ppmvd_at_ref_o2(g,"CO")==pytest.approx(100.*5.9/10.9)
def test_dry_basis():
    g=ct.Solution("gri30.yaml");g.TPX=1500.,101325.,{"O2":.1,"H2O":.1,"N2":.8}
    assert o2_dry_pct(g)==pytest.approx(100*.1/.9)
def test_enthalpy():
    g=make_unburnt(20.,.5,700.,20e5);h=g.enthalpy_mass;g.equilibrate("HP")
    assert g.enthalpy_mass==pytest.approx(h,rel=1e-6)
def test_reference_temperature():
    g=make_unburnt(0.,1.,300.,101325.);g.equilibrate("HP")
    assert 2200.<g.T<2250.
def test_temperature_trend():
    t=[]
    for h,p in [(0,.4),(0,.5),(0,.6),(30,.5)]:
        g=make_unburnt(h,p,700.,20e5);g.equilibrate("HP");t.append(g.T)
    assert t[0]<t[1]<t[2] and t[3]>t[1]
def test_reference_flame_speed():
    assert .33<laminar_flame_speed(0.,1.,300.,1.)<.43
def test_hydrogen_flame_speed():
    assert laminar_flame_speed(30.,.6,700.,1.)>laminar_flame_speed(0.,.6,700.,1.)
def test_network_trends():
    lo=network_point(0.,.45);hi=network_point(0.,.55)
    assert hi["no_exit_ppmvd15"]>lo["no_exit_ppmvd15"]>0
    assert hi["co_exit_ppmvd15"]>lo["co_exit_ppmvd15"]>0
    assert hi["T_exit_K"]>lo["T_exit_K"] and not hi["extinguished"]
def test_residence_time():
    assert network_point(0.,.55,tau_pfr_s=.020)["no_exit_ppmvd15"]>network_point(0.,.55,tau_pfr_s=.005)["no_exit_ppmvd15"]
def test_extinction():
    assert network_point(0.,.38)["extinguished"]
    assert not network_point(30.,.45)["extinguished"]
    assert lean_blowout_phi(30.,.002)<lean_blowout_phi(0.,.002)
def test_screening():
    assert tt.flame_temperature_model(0.,680.,1400.,3.2)==pytest.approx(2145.)
    assert tt.flame_temperature_model(.3,680.,1400.,3.2)==pytest.approx(2182.5)
    assert tt.flame_temperature_model(0.,680.,1400.,20.)==1750.
    assert tt.nox_ppm_model(0.,2100.)==pytest.approx(23.*1.2)
def test_shift():
    d=tad_shift_vs_h2()
    assert (d.cantera_dT_K>5).all() and (d.cantera_dT_K<d.thermotwin_dT_K).all()
def test_reference_inconsistency():
    r=reference_point_check()
    assert r["cantera_Tad_at_phi_ref_K"]<1500. and .65<r["phi_where_cantera_matches_module_T"]<.78
