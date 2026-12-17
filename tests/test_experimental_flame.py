import numpy as np
import pytest
from openpyxl import Workbook
from combustion_bench.experimental_flame import verify_source,read_gu_workbook,errors,solve_case,ATM_PA

def mock_source(tmp_path,*,fuel="CH4",unit_speed=36.8,duplicate=False):
    p=tmp_path/"test.xlsx";w=Workbook();s=w.active;s.title="gu00"
    s.append(["Type","ID","Fuel1","Phi","Fuel2","X_fuel2","Fuel3","X_fuel3","Ox","Dil","Temp","Pres","Model","Exp_val","Exp_unc","Comment"])
    row=["fls","ghlw00_a06",fuel,1.,"N2",0.,"N2",0.,2.,"Air",301.,1.,"source model",unit_speed,1.,"X. J. Gu, M. Z. Haq"]
    s.append(row)
    if duplicate:s.append(row)
    w.save(p);return p

def test_unit_conversion(tmp_path):
    r=read_gu_workbook(mock_source(tmp_path),verify=False)[0]
    assert r["pressure_Pa"]==101325. and r["measured_speed_m_s"]==pytest.approx(.368)
    assert r["source_row"]==2 and r["source_exp_unc_raw"]==1

def test_reject_changed_bytes():
    with pytest.raises(ValueError,match="integrity"):verify_source(b"wrong")

def test_reject_wrong_fuel(tmp_path):
    with pytest.raises(ValueError,match="fuel"):read_gu_workbook(mock_source(tmp_path,fuel="H2"),verify=False)

def test_reject_wrong_speed(tmp_path):
    with pytest.raises(ValueError,match="units/range"):read_gu_workbook(mock_source(tmp_path,unit_speed=.368),verify=False)

def test_duplicate_ids(tmp_path):
    with pytest.raises(ValueError,match="duplicate"):read_gu_workbook(mock_source(tmp_path,duplicate=True),verify=False)

def test_error_metrics():
    d=errors([.2,.4],[.3,.3])
    assert d["n"]==2 and d["rmse_m_s"]==pytest.approx(.1) and d["bias_m_s"]==pytest.approx(0.) and d["mape_pct"]==pytest.approx(37.5)
    with pytest.raises(ValueError):errors([0.],[.2])

def test_numerical_refinement_smoke():
    # Numerical consistency only; no experimental acceptance threshold.
    d=solve_case(dict(phi=1.,T_unburned_K=300.,pressure_Pa=ATM_PA))
    assert d["grid_gate"] and .25<d["fine_speed_m_s"]<.55 and d["fine_mass_flux_relative_residual"]<1e-4
